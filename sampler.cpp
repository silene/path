#include <algorithm>
#include <bit>
#include <cassert>

#include "sampler.hpp"

namespace Sampler {

using vec = Vector::vec;

discrete::discrete(int nb, float const *d)
  : probas(d, d + nb) {
  sum = 0.;
  for (float f: probas) sum += f;
  if (!sum) return;
  float is = 1. / sum;
  for (float &f: probas) f *= is;
  std::vector<std::pair<int, float>> under, over;
  aliases.resize(nb);
  for (int i = 0; i != nb; ++i) {
    float f = probas[i] * nb;
    if (f < 1.f) under.emplace_back(i, f);
    else over.emplace_back(i, f);
  }
  while (!under.empty()) {
    std::pair<int, float> uv = under.back();
    under.pop_back();
    if (over.empty()) {
      // should not happen, except for rounding errors
      aliases[uv.first] = std::make_pair(1.f, -1);
      continue;
    }
    std::pair<int, float> ov = over.back();
    over.pop_back();
    aliases[uv.first] = std::make_pair(uv.second, ov.first);
    ov.second -= 1.f - uv.second;
    if (ov.second < 1.f) under.push_back(ov);
    else over.push_back(ov);
  }
  for (auto ov: over) {
    aliases[ov.first] = std::make_pair(1.f, -1);
  }
}

biased<int> discrete::sample(double urv, double *uro) const {
  assert(sum);
  double ir = urv * probas.size();
  int i = std::min<int>(ir, probas.size() - 1);
  if (uro) *uro = ir - i;
  if (ir - i >= aliases[i].first) i = aliases[i].second;
  return { i, probas[i] };
}

discrete2D::discrete2D(int w, int h, float const *d) {
  std::vector<float> r;
  rows.reserve(h);
  r.reserve(h);
  for (int i = 0; i < h; ++i) {
    rows.emplace_back(w, d + i * w);
    r.push_back(rows.back().sum);
  }
  data = discrete(h, &r[0]);
}

double discrete2D::pdf(int x, int y) const {
    return data.pdf(y) * rows[y].pdf(x);
}

biased<std::pair<int,int>> discrete2D::sample(double urv) const {
  double uu;
  auto [y, py] = data.sample(urv, &uu);
  auto [x, px] = rows[y].sample(uu);
  return { { x, y }, px * py };
}

#if 0
discrete_uniform::discrete_uniform(int n)
  : index(0), nb(n) {
  values.reserve(nb);
  for (int i = 0; i < nb; ++i) values.push_back(i);
  std::shuffle(values.begin(), values.end(), *rng);
}

int discrete_uniform::sample() {
  int v = values[index];
  if (++index == nb) {
    index = 0;
    std::shuffle(values.begin(), values.end(), *rng);
  }
  return v;
}
#endif

/*
triangle O - (1,Y) - (1,Y+dY) with Y = y/x
gets mapped to
triangle O - (cos t, sin t) - (cos (t + dt), sin (t + dt)) for some t

equality of relative areas -> dY/8 = dt/2pi
t = pi/4 Y = pi/4 y/x
*/

point2 disk_uniform(point2 const &urv) {
  double x = 2. * urv[0] - 1., y = 2. * urv[1] - 1.;
  if (x == 0 && y == 0) return { 0., 0. };
  double r, t;
  if (std::abs(y) > std::abs(x)) {
    r = y;
    t = 2. - x / y;
  } else {
    r = x;
    t = y / x;
  }
  t *= M_PI * 0.25;
  return { r * cos(t), r * sin(t) };
}

biased<vec> sphere_uniform::sample(point2 const &urv) const {
  double z = 2. * urv[0] - 1.;
  double r = sqrt(1. - z * z);
  double t = 2. * M_PI * urv[1];
  vec v { r * cos(t), r * sin(t), z };
  return { v, 0.25 * M_1_PI };
}

double sphere_uniform::pdf(vec const &) const {
  return 0.25 * M_1_PI;
}

biased<vec> hemisphere_uniform::sample(point2 const &urv) const {
  vec uu = std::abs(u[0]) < 0.5 ? vec { 1., 0., 0. } : vec { 0., 1., 0. };
  Matrix::mat rot = Matrix::rotation_zy(u, uu);
  double z = urv[0];
  double r = sqrt(1. - z * z);
  double t = 2. * M_PI * urv[1];
  vec v { r * cos(t), r * sin(t), z };
  return { rot * v, 0.5 * M_1_PI };
}

double hemisphere_uniform::pdf(vec const &v) const {
  if ((u | v) <= 0) return 0.;
  return 0.5 * M_1_PI;
}

/*
z = sqrt(1 - (x² + y²)) with x,y ~ disk

P(z >= Z) = P_disk(r <= sqrt(1 - Z²)) = 1 - Z²
A(z >= Z) = int_(cos t >= Z) 2pi sin t dt = 2pi (1 - Z)
p = dP/dA = dP/dZ / dA/dZ = Z/pi
*/

biased<vec> hemisphere_linear::sample(point2 const &urv) const {
  vec uu = std::abs(u[0]) < 0.5 ? vec { 1., 0., 0. } : vec { 0., 1., 0. };
  Matrix::mat rot = Matrix::rotation_zy(u, uu);
  point2 xy = disk_uniform(urv);
  double z = 1. - xy[0]*xy[0] - xy[1]*xy[1];
  z = z > 0. ? sqrt(z) : 0.;
  return { rot * vec { xy[0], xy[1], z }, z * M_1_PI };
}

double hemisphere_linear::pdf(vec const &v) const {
  if ((u | v) <= 0) return 0.;
  return (u | v) * M_1_PI;
}

#if 0
biased<vec> hemisphere_power::sample() const {
  std::uniform_real_distribution dis(-1., 1.);
  for (;;) {
    vec w;
    for (int i = 0; i < 3; ++i) { w[i] = dis(*rng); }
    double l = norm(w);
    if (l > 1 || l < 1e-6) continue;
    w = (1 / l) * w;
    double s = (u | w);
    if (s < 0) { w = -w; s = -s; }
    l = log(s) / (p + 1);
    double ss = exp(l);
    double f = sqrt((1 - ss * ss) / (1 - s * s));
    // return a unit vector r such that r|u = ss = (w|u)^(1/(p+1))
    return { f * w + (ss - f * s) * u, (p + 1) * exp(l * p) * 0.5 * M_1_PI };
  }
}

double hemisphere_power::pdf(vec const &v) const {
  if ((u | v) <= 0) return 0.;
  return (p + 1) * exp(log(u | v) * p) * 0.5 * M_1_PI;
}
#endif

/*
z ~ U(cmax, 1)
r = sqrt(1 - z²)
x, y = r * (cos t, sin t) with t ~ U(0, 2pi)

P(z >= Z) = (1 - Z) / (1 - cmax)
A(z >= Z) = int_(cos t >= Z) 2pi sin t dt = 2pi (1 - Z)
p = dP/dA = dP/dZ / dA/dZ = 1 / (2pi (1 - cmax))
*/
biased<vec> cone_uniform::sample(point2 const &urv) const {
  vec uu = std::abs(u[0]) < 0.5 ? vec { 1., 0., 0. } : vec { 0., 1., 0. };
  Matrix::mat rot = Matrix::rotation_zy(u, uu);
  double z = 1. + urv[0] * (cmax - 1.);
  double r = sqrt(1. - z * z);
  double t = 2. * M_PI * urv[1];
  vec v { r * cos(t), r * sin(t), z };
  return { rot * v, 1. / (2. * M_PI * (1. - cmax)) };
}

double cone_uniform::pdf(vec const &v) const {
  if ((u | v) <= cmax) return 0.;
  return 1 / (2 * M_PI * (1 - cmax));
}

/*
p = N⁻¹ / cosh²((x - m) * f)   for x in [l,u]
P(x) = N⁻¹/f * (tanh((x - m) * f) - tanh((l - m) * f))
P⁻¹(y) = atanh(f*N * y + tanh((l - m) * f)) / f + m
*/
icosh2::icosh2(double m_, double f_, double l_, double u_)
  : m(m_), f(f_), l(l_), u(u_)
{
  il = tanh((l - m) * f);
  ilu = (tanh((u - m) * f) - il) / f;
}

biased<double> icosh2::sample(double urv) const {
  double v = atanh(f * ilu * urv + il);
  double c = cosh(v);
  return { v / f + m, 1 / (c * c * ilu) };
}

constexpr int nb_primes = 1000;

struct prime {
  uint32_t p, m, s;
};

static std::array<prime, nb_primes> get_primes() {
  std::array<prime, nb_primes> res;
  std::array<uint32_t, nb_primes> sieve;
  sieve.fill(0);
  res[0] = { 2, 1, 0 };
  for (int i = 1, n = 1; n < nb_primes; ++i) {
    if (sieve[i / 32] & (1u << (i % 32))) continue;
    uint32_t p = i * 2 + 1;
    uint32_t l = std::bit_width(p - 1);
    uint32_t m = ((uint64_t)((1 << l) - p) << 32) / p + 1;
    res[n++] = { p, m, l - 1 };
    for (int j = 3 * p / 2; j < nb_primes * 32; j += p) {
      sieve[j / 32] |= (1u << (j % 32));
    }
  }
  return res;
}

static std::array<prime, nb_primes> primes = get_primes();

// Fowler, Noll, Vo
static uint32_t hash(uint32_t v) {
  uint32_t r = 0x811c9dc5u;
  for (int i = 0; i < 4; ++i) {
    r = (r ^ (v & 255)) * 0x01000193;
    v = v >> 8;
  }
  return r;
}

halton::halton(int s)
  : step(0)
{
  start = hash(s);
}

double halton::next() {
  prime const &p = primes[step % nb_primes];
  double is = 1. / p.p, f = 1.;
  uint32_t v = start;
  uint32_t res = 0;
  while (f > 0x1.p-20) {
    uint32_t qq = ((uint64_t)v * p.m) >> 32;
    uint32_t q = (qq + ((v - qq) >> 1)) >> p.s;
    // assert(q == v / p.p);
    // res = res * p.p + v % p.p;
    res = (res - q) * p.p + v;
    v = q;
    f *= is;
  }
  ++step;
  return res * f;
}

point2 base::next2() {
  return { next(), next() };
}

void base::skip(int n) {
  for (int i = 0; i < n; ++i) next();
}

uniform::uniform(int seed)
  : rng(seed)
{}

double uniform::next() {
  std::uniform_real_distribution dis(0., 1.);
  return dis(rng);
}

}

#if 0
int main() {
  std::mt19937_64 gen;
  rng = &gen;
  int nb = 100000000;
  double v = 0;
  vec u { 1., 0., 0. };
  Sampler::hemisphere_uniform t(u);
  Sampler::hemisphere_power s(u, 2.1);
  //Sampler::hemisphere_linear s(u);
  for (int i = 0; i < nb; ++i) {
    auto [vv, pp] = t.sample();
    v += s.pdf(vv) / pp;
  }
  std::cout << v / nb << '\n';
}
#endif
