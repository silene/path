#include <cassert>

#include "solid.hpp"

namespace Solid {

/*
(pos + t * dir - c)² = r²
t² dir² + 2t (dir|(pos - c)) + (pos - c)² - r² = 0
note: dir² != 1 due to transformations
*/
double sphere::distance(vec const &pos, vec const &dir) const {
  vec p = pos - center;
  double b = dir | p;
  double c = (p | p) - radius * radius;
  if (b >= 0 && c >= 0) return INFINITY; // no positive root for a > 0
  double a = dir | dir;
  double d = b * b - a * c;
  if (d < 0) return INFINITY;
  d = sqrt(d);
  double t1 = -b + (b > 0 ? -d : d);
  double t2 = c / t1;
  t1 /= a;
  if (t1 < 0 || (t2 >= 0 && t2 < t1)) t1 = t2;
  return t1 < 0 ? INFINITY : t1;
}

bool sphere::complete(contact &co, int) const {
  co.normal = normalize(co.pos - center);
  return true;
}

Box::box sphere::bounds(int, Transform::ptr t) const {
  vec r { radius, radius, radius };
  Box::box b { center - r, center + r };
  if (t) b = t->b_of_relative(b);
  return b;
}

bool sphere::inside(vec const &pos) const {
  vec p = pos - center;
  return (p | p) - radius * radius <= 1e-10;
}

double sphere::light_area() const {
  return M_PI * (radius * radius);
}

biased<Light::ray> sphere::sample(vec const &pos, point2 const &urv) const {
  vec v = center - pos;
  double v2 = v | v;
  double cmax = sqrt(1 - radius * radius / v2);
  v *= 1. / sqrt(v2);
  Sampler::cone_uniform s(v, cmax);
  auto [dir,p] = s.sample(urv);
  return { { dir, distance(pos, dir) }, p };
}

double sphere::pdf(vec const &pos, vec const &dir) const {
  vec v = center - pos;
  double v2 = v | v;
  double cmax = sqrt(1 - radius * radius / v2);
  v *= 1. / sqrt(v2);
  Sampler::cone_uniform s(v, cmax);
  return s.pdf(dir);
}

/*
(pos + t dir - basis - f * axis)² = r² && f = ((pos + t dir - basis) | axis) / axis² in [0,1]
t² (dir - (dir|axis) / axis² axis)² + 2 t ... + (pos - basis - ((pos - basis) | axis) / axis² axis)² - r² = 0
*/
double cylinder::distance(vec const &pos, vec const &dir) const {
  vec p = pos - basis;
  double ia2 = 1 / (axis | axis);
  vec q = p - (p | axis) * ia2 * axis;
  vec r = dir - (dir | axis) * ia2 * axis;
  double b = (q | r);
  double c = (q | q) - radius * radius;
  if (b >= 0 && c >= 0) return INFINITY; // no positive roots for a > 0
  double a = (r | r);
  double d = b * b - a * c;
  if (d < 0) return INFINITY;
  d = sqrt(d);
  double t1 = -b + (b > 0 ? -d : d);
  double t2 = c / t1;
  t1 /= a;
  if (t1 < 0 || (t2 >= 0 && t2 < t1)) std::swap(t1, t2);
  if (t1 < 0) return INFINITY;
  double f = ((p + t1 * dir) | axis) * ia2;
  if (f >= 0 && f <= 1) return t1;
  if (t2 < 0) return INFINITY;
  f = ((p + t2 * dir) | axis) * ia2;
  if (f >= 0 && f <= 1) return t2;
  return INFINITY;
}

bool cylinder::complete(contact &co, int) const {
  vec p = co.pos - basis;
  double f = (p | axis) / (axis | axis);
  co.normal = normalize(p - f * axis);
  return true;
}

Box::box cylinder::bounds(int, Transform::ptr t) const {
  vec r { radius, radius, radius };
  Box::box b1 = Box::merge(basis - r, basis + r);
  Box::box b2 = Box::merge(basis + axis - r, basis + axis + r);
  if (t) {
    b1 = t->b_of_relative(b1);
    b2 = t->b_of_relative(b2);
  }
  return Box::merge(b1, b2);
}

bool cylinder::inside(vec const &pos) const {
  vec p = pos - basis;
  double f = (p | axis) / (axis | axis);
  if (f < 0 || f > 1) return false;
  p = p - f * axis;
  return (p | p) - radius * radius <= 1e-10;
}

double cylinder::light_area() const {
  return norm(axis) * radius;
}

biased<Light::ray> cylinder::sample(vec const &pos, point2 const &urv) const {
  Matrix::mat rot = Matrix::basis(axis);
  double l = norm(axis), pi2 = 2. * M_PI;
  double c = cos(pi2 * urv[0]), s = sin(pi2 * urv[0]);
  vec dir { radius * c, radius * s, l * urv[1] };
  dir = basis + rot * dir - pos;
  double pdf = 1. / (pi2 * radius * l);
  double d2 = dir | dir, d = sqrt(d2);
  dir *= 1. / d;
  c = (rot * vec { c, s, 0. }) | dir;
  if (c >= 0.) return { {}, 0. };
  return { { dir, d }, - pdf * d2 / c };
}

double cylinder::pdf(vec const &pos, vec const &dir) const {
  double d = distance(pos, dir);
  if (d == INFINITY) return 0.;
  vec p = pos + d * dir - basis;
  double l2 = axis | axis, f = (p | axis) / l2;
  vec n = normalize(p - f * axis);
  double c = n | dir;
  if (c >= 0.) return 0.;
  return - d * d / (2. * M_PI * sqrt(l2) * radius * c);
}

double plane::distance(vec const &pos, vec const &dir, contact &, int) const {
  double d = (pos | normal_) + dist;
  double s = (dir | normal_);
  if (s == 0) return d == 0 ? 0 : INFINITY;
  double r = - d / s;
  return r < 0 ? INFINITY : r;
}

Box::box plane::bounds(int, Transform::ptr t) const {
  vec tn = t ? t->n_of_relative(normal_) : normal_;
  double td = t ? (normal_ | t->p_to_relative({ 0., 0., 0. })) + dist : dist;
  Box::box b = Box::empty;
  double d = Settings::max_depth;
  for (int i = 0; i < 3; ++i) {
    if (tn[i] == 0) continue;
    for (int j = 0; j < 4; ++j) {
      vec v { d, d, d };
      v[i] = 0.;
      if (j & 1) { v[(i + 1) % 3] = -d; }
      if (j & 2) { v[(i + 2) % 3] = -d; }
      v[i] = - ((v | tn) + td) / tn[i];
      if (v[i] < -d) continue;
      if (v[i] > d) continue;
      b = Box::merge(b, v);
    }
  }
  return b;
}

Box::box plane::ibounds(Transform::ptr t) const {
  Box::box b = plane::bounds(0, t);
  double d = Settings::max_depth;
  for (int j = 0; j < 8; ++j) {
    vec v;
    for (int i = 0; i < 3; ++i) v[i] = j & (1 << i) ? d : -d;
    vec w = t ? t->p_to_relative(v) : v;
    if ((w | normal_) + dist > 0) continue;
    b = Box::merge(b, v);
  }
  return b;
}

bool plane::inside(vec const &pos) const {
  return (pos | normal_) + dist <= 1e-10;
}

double simple_plane::distance(vec const &pos, vec const &dir, contact &, int) const {
  if (dir[2] == 0) return pos[2] == 0 ? 0 : INFINITY;
  double r = - pos[2] / dir[2];
  return r < 0. ? INFINITY : r;
}

bool simple_plane::complete(contact &co, int) const {
  co.normal = { 0., 0., 1. };
  co.uv = { co.pos[0], co.pos[1] };
  return true;
}

Box::box simple_plane::bounds(int, Transform::ptr t) const {
  vec tn = t ? vec { t->mto[8], t->mto[9], t->mto[10] } : vec { 0., 0., 1. };
  double td = t ? t->mto[11] : 0.;
  Box::box b = Box::empty;
  double d = Settings::max_depth;
  for (int i = 0; i < 3; ++i) {
    if (tn[i] == 0) continue;
    for (int j = 0; j < 4; ++j) {
      vec v { d, d, d };
      v[i] = 0.;
      if (j & 1) { v[(i + 1) % 3] = -d; }
      if (j & 2) { v[(i + 2) % 3] = -d; }
      v[i] = - ((v | tn) + td) / tn[i];
      if (v[i] < -d) continue;
      if (v[i] > d) continue;
      b = Box::merge(b, v);
    }
  }
  return b;
}

Box::box simple_plane::ibounds(Transform::ptr t) const {
  Box::box b = simple_plane::bounds(0, t);
  double d = Settings::max_depth;
  for (int j = 0; j < 8; ++j) {
    vec v;
    for (int i = 0; i < 3; ++i) v[i] = j & (1 << i) ? d : -d;
    vec w = t ? t->p_to_relative(v) : v;
    if (w[2] > 0) continue;
    b = Box::merge(b, v);
  }
  return b;
}

bool simple_plane::inside(vec const &pos) const {
  return pos[2] <= 1e-10;
}

}
