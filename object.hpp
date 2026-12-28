#ifndef OBJECT_HPP
#define OBJECT_HPP

#include "base.hpp"

namespace Object {

struct simple: base {
  Solid::ptr solid;
  Material::ptr material;
  simple(Solid::ptr s, Material::ptr m)
    : solid(s), material(m) {}
  double distance(vec const &p, vec const &d, Geometry::contact &co, int data) const;
  bool validate(Geometry::contact &co, int data) const
  { return solid->complete(co, data); }
  contact process(Geometry::contact const &, int) const;
  int subparts() const
  { return solid->subparts(); }
  Box::box bounds(int data, Transform::ptr t) const
  { return solid->bounds(data, t); }
  bool inside(vec const &p) const
  { return solid->inside(p); }
};

struct transformed: base {
  base const *ptr;
  Transform::ptr transf;
  transformed(base const *p, Transform::ptr t)
    : ptr(p), transf(t) {}
  double distance(vec const &p, vec const &d, Geometry::contact &co, int data) const;
  bool validate(Geometry::contact &co, int data) const
  { return ptr->validate(co, data); }
  contact process(Geometry::contact const &, int) const;
  int subparts() const
  { return ptr->subparts(); }
  Box::box bounds(int data, Transform::ptr t) const;
  bool inside(vec const &p) const;
};

}

#endif
