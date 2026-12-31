#ifndef SOLID_HPP
#define SOLID_HPP

#include "base.hpp"
#include "geometry.hpp"
#include "linalg.hpp"

namespace Solid {

namespace {
using Vector::vec;
using Geometry::contact;
}

struct base {
  virtual double distance(vec const &, vec const &, contact &, int) const = 0;
  virtual bool complete(contact &, int) const = 0;
  virtual vec snormal(contact const &co) const { return co.normal; }
  virtual point2 uv(contact const &co) const { return co.uv; }
  virtual int subparts() const { return 1; }
  virtual Box::box bounds(int, Transform::ptr) const = 0;
  virtual Box::box ibounds(Transform::ptr t) const { return bounds(0, t); }
  virtual bool inside(vec const &) const = 0;
  virtual ~base() = default;
};

struct samplable: base {
  virtual double light_area() const = 0;
  virtual biased<Light::ray> sample(vec const &, point2 const &) const = 0;
  virtual double pdf(vec const &, vec const &) const = 0;
};

struct sphere: samplable {
  vec center;
  double radius;
  sphere(vec const &c, double r)
    : center(c), radius(r) {}

  double distance(vec const &pos, vec const &dir, contact &, int) const {
    return distance(pos, dir);
  }

  double distance(vec const &pos, vec const &dir) const;
  bool complete(contact &co, int) const;
  Box::box bounds(int, Transform::ptr t) const;
  bool inside(vec const &pos) const;
  double light_area() const;
  biased<Light::ray> sample(vec const &, point2 const &) const;
  virtual double pdf(vec const &, vec const &) const;
};

struct cylinder: samplable {
  vec basis, axis;
  double radius;
  cylinder(vec const &b, vec const &a, double r)
    : basis(b), axis(a), radius(r) {}

  double distance(vec const &pos, vec const &dir, contact &, int) const {
    return distance(pos, dir);
  }

  double distance(vec const &pos, vec const &dir) const;
  bool complete(contact &co, int) const;
  Box::box bounds(int, Transform::ptr t) const;
  bool inside(vec const &pos) const;
  double light_area() const;
  biased<Light::ray> sample(vec const &, point2 const &) const;
  virtual double pdf(vec const &, vec const &) const;
};

struct plane: base {
  vec normal_;
  double dist;
  plane(vec const &n, double d): normal_(n), dist(d) {}

  double distance(vec const &pos, vec const &dir, contact &, int) const;

  bool complete(contact &co, int) const {
    co.normal = normal_;
    return true;
  }

  Box::box bounds(int, Transform::ptr t) const;
  Box::box ibounds(Transform::ptr t) const;
  bool inside(vec const &pos) const;
};

struct simple_plane: base {
  double distance(vec const &pos, vec const &dir, contact &, int) const;
  bool complete(contact &co, int) const;
  Box::box bounds(int, Transform::ptr t) const;
  Box::box ibounds(Transform::ptr t) const;
  bool inside(vec const &pos) const;
};

using ptr = base const *;

}

#endif
