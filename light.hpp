#ifndef LIGHT_HPP
#define LIGHT_HPP

#include "base.hpp"
#include "image.hpp"
#include "solid.hpp"

namespace Light {

struct point: base {
  Spectrum::ptr sp;
  vec pos;

  point(Spectrum::ptr s, vec const &p);
  biased<ray> sample(vec const &p, vec const &, point2 const &) const;
  sampled_spectrum get_sp(vec const &p, vec const &, sampled_wl const &wl) const;
};

struct spot: base {
  Spectrum::ptr sp;
  vec pos, dir;
  double angle1, angle2;

  spot(Spectrum::ptr s, vec const &p, vec const &d, double a1, double a2);
  biased<ray> sample(vec const &p, vec const &, point2 const &) const;
  sampled_spectrum get_sp(vec const &p, vec const &, sampled_wl const &wl) const;
};

struct directional: base {
  Spectrum::ptr sp;
  vec dir;

  directional(Spectrum::ptr s, vec const &d);
  biased<ray> sample(vec const &, vec const &, point2 const &) const;
  sampled_spectrum get_sp(vec const &, vec const &, sampled_wl const &wl) const;
};

struct multidirectional: base {
  Spectrum::ptr sp;
  vec dir;
  double cmax, inv_area;

  multidirectional(Spectrum::ptr s, vec const &d, double a);
  biased<ray> sample(vec const &, vec const &, point2 const &) const;
  double pdf(vec const &, vec const &, vec const &d) const;
  sampled_spectrum get_sp(vec const &, vec const &d, sampled_wl const &wl) const;
};

struct uniform: base {
  Spectrum::ptr sp;

  uniform(Spectrum::ptr s);
  biased<ray> sample(vec const &, vec const &n, point2 const &) const;
  double pdf(vec const &, vec const &n, vec const &d) const;
  sampled_spectrum get_sp(vec const &, vec const &, sampled_wl const &wl) const;
};

struct environment: base {
  Image::base const *img;
  Sampler::discrete2D samp;
  double strength, area;
  Matrix::mat rot;
  environment(Image::base const *i, double s, double a = 0.);
  biased<ray> sample(vec const &, vec const &n, point2 const &) const;
  double pdf(vec const &, vec const &n, vec const &d) const;
  sampled_spectrum get_sp(vec const &, vec const &dir, sampled_wl const &wl) const;
};

struct shaped: base {
  Spectrum::ptr sp;
  Solid::samplable const *sol;
  double strength;

  shaped(Spectrum::ptr sp, Solid::samplable const *so);
  biased<ray> sample(vec const &pos, vec const &, point2 const &) const;
  double pdf(vec const &pos, vec const &, vec const &d) const;
  sampled_spectrum get_sp(vec const &pos, vec const &dir, sampled_wl const &wl) const;
};

struct plain: base {
  Spectrum::ptr sp;

  plain(Spectrum::ptr s);
  biased<ray> sample(vec const &, vec const &n, point2 const &) const;
  sampled_spectrum get_sp(vec const &, vec const &, sampled_wl const &wl) const;
};

}

#endif
