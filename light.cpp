#include <cassert>

#include "color.hpp"
#include "light.hpp"
#include "sampler.hpp"
#include "solid.hpp"

/*
Lights are normalized so that the following sources produce a similar
direct illumination:

- a directional light with power P,
- a multidirectional light (of tiny solid angle) with power P,
- a spherical light (far away and of tiny solid angle) with power P R²,
- a point light (far away) with power P R².
*/

namespace Light {

point::point(Spectrum::ptr s, vec const &p)
  : base(false, false, true), sp(s), pos(p)
{}

biased<ray> point::sample(vec const &p, vec const &, point2 const &) const {
  vec d = pos - p;
  double dist = norm(d);
  d = (1 / dist) * d;
  return { { d, dist }, Dirac };
}

sampled_spectrum point::get_sp(vec const &p, vec const &, sampled_wl const &wl) const {
  vec d = pos - p;
  double f = 1 / (d | d);
  return Dirac * f * sp->sample({}, wl);
}

spot::spot(Spectrum::ptr s, vec const &p, vec const &d, double a1, double a2)
  : base(false, false, true), sp(s), pos(p), dir(d), angle1(a1), angle2(a2)
{}

biased<ray> spot::sample(vec const &p, vec const &, point2 const &) const {
  vec d = pos - p;
  double dist = norm(d);
  d = (1 / dist) * d;
  return { { d, dist }, Dirac };
}

sampled_spectrum spot::get_sp(vec const &p, vec const &, sampled_wl const &wl) const {
  vec d = pos - p;
  double dist = norm(d);
  d = (1 / dist) * d;
  double g = - (d | dir);
  if (g <= angle2) return sampled_spectrum(0.);
  double f = 1 / (dist * dist);
  if (g <= angle1) f = f * (g - angle2) / (angle1 - angle2);
  return Dirac * f * sp->sample({}, wl);
}

directional::directional(Spectrum::ptr s, vec const &d)
  : base(false, false, true), sp(s), dir(d)
{}

biased<ray> directional::sample(vec const &, vec const &, point2 const &) const {
  return { { dir, INFINITY }, Dirac };
}

sampled_spectrum directional::get_sp(vec const &, vec const &, sampled_wl const &wl) const {
  return Dirac * sp->sample({}, wl);
}

multidirectional::multidirectional(Spectrum::ptr s, vec const &d, double a)
  : base(true, true, true)
  , sp(s), dir(d), cmax(1. - a / (2. * M_PI)), inv_area(1. / a)
{}

biased<ray> multidirectional::sample(vec const &, vec const &, point2 const &urv) const {
  Sampler::cone_uniform s(dir, cmax);
  auto [dir, p] = s.sample(urv);
  return { { dir, INFINITY }, p };
}

double multidirectional::pdf(vec const &, vec const &, vec const &d) const {
  Sampler::cone_uniform s(dir, cmax);
  return s.pdf(d);
}

sampled_spectrum multidirectional::get_sp(vec const &, vec const &d, sampled_wl const &wl) const {
  if ((dir | d) <= cmax) return { 0. };
  return inv_area * sp->sample({}, wl);
}

// sa is purposely set to false, as direct illumination is usually not worth it
uniform:: uniform(Spectrum::ptr s)
  : base(true, true, false), sp(s)
{}

biased<ray> uniform::sample(vec const &, vec const &n, point2 const &urv) const {
  Sampler::hemisphere_linear s(n);
  auto [d, p] = s.sample(urv);
  return { { d, INFINITY }, p };
}

double uniform::pdf(vec const &, vec const &n, vec const &d) const {
  Sampler::hemisphere_linear s(n);
  return s.pdf(d);
}

sampled_spectrum uniform::get_sp(vec const &, vec const &, sampled_wl const &wl) const {
  return sp->sample({}, wl);
}

environment::environment(Image::base const *i, double s, double a)
  : base(true, true, true), img(i), strength(s)
  , area(img->width * img->height * M_1_PI * 0.25)
  , rot(Matrix::rotation({ 0., 1., 0. }, a))
{
  if (Settings::shadows == Settings::None) return;
  std::vector<float> lum;
  lum.reserve(img->width * img->height);
  double sum = 0.;
  for (int y = 0; y < img->height; ++y) {
    for (int x = 0; x < img->width; ++x) {
      double v = img->read(x, y)[1];
      sum += v;
      lum.push_back(v);
    }
  }
  if (Settings::shadows == Settings::Weighted) {
    // When the environment can be reached in two different ways,
    // the density function can ignore the darker parts.
    sum /= img->width * img->height;
    for (float &l: lum) {
      l = std::max(0.f, l - (float)sum);
    }
  }
  samp = Sampler::discrete2D(img->width, img->height, &lum[0]);
}

biased<ray> environment::sample(vec const &, vec const &n, point2 const &urv) const {
  auto [xy, p] = samp.sample(urv[0]);
  double u = (xy.first + 0.5) / img->width, v = (xy.second + 0.5) / img->height;
  vec d = transpose(rot) * Vector::to_sphere(point2 { u, v });
  return { { d, INFINITY }, p * area };
}

double environment::pdf(vec const &, vec const &n, vec const &d) const {
  auto [u, v] = Vector::from_sphere(rot * d);
  int x = std::min<int>(u * img->width, img->width - 1);
  int y = std::min<int>(v * img->height, img->height - 1);
  return samp.pdf(x, y) * area;
}

sampled_spectrum environment::get_sp(vec const &, vec const &dir, sampled_wl const &wl) const {
  auto [u, v] = Vector::from_sphere(rot * dir);
  double x = u * img->width, y = v * img->height;
  int xi = std::floor(x), yi = std::floor(y);
  int xj = xi + 1, yj = yi + 1;
  double xf = x - xi, yf = y - yi;
  vec co[4] = {
    img->read(xi, yi), img->read(xj, yi),
    img->read(xi, yj), img->read(xj, yj)
  };
  vec ci = (1. - xf) * co[0] + xf * co[1];
  vec cj = (1. - xf) * co[2] + xf * co[3];
  vec c = (1. - yf) * ci + yf * cj;
  return strength * fromXYZ(c, wl);
}

spherical::spherical(Spectrum::ptr s, vec const &c, double r)
  : base(true, false, true), sp(s)
  , sph(new Solid::sphere(c, r))
  , strength(M_1_PI / (r * r))
{}

biased<ray> spherical::sample(vec const &pos, vec const &, point2 const &urv) const {
  vec v = sph->center - pos;
  double cmax = sqrt(1 - sph->radius * sph->radius / (v | v));
  v = normalize(v);
  Sampler::cone_uniform s(v, cmax);
  auto [dir,p] = s.sample(urv);
  return { { dir, sph->distance(pos, dir) }, p };
}

double spherical::pdf(vec const &pos, vec const &, vec const &d) const {
  vec v = sph->center - pos;
  double cmax = sqrt(1 - sph->radius * sph->radius / (v | v));
  v = normalize(v);
  Sampler::cone_uniform s(v, cmax);
  return s.pdf(d);
}

sampled_spectrum spherical::get_sp(vec const &pos, vec const &dir, sampled_wl const &wl) const {
  return strength * sp->sample({}, wl);
}

plain:: plain(Spectrum::ptr s)
  : base(true, true, false), sp(s)
{}

biased<ray> plain::sample(vec const &, vec const &n, point2 const &) const {
  assert(false);
}

sampled_spectrum plain::get_sp(vec const &, vec const &, sampled_wl const &wl) const {
  return sp->sample({}, wl);
}

}
