#ifndef OBJECT_HPP
#define OBJECT_HPP

#include "base.hpp"
#include "solid.hpp"

namespace Object {

struct simple: base {
  Solid::ptr solid;
  Material::ptr material;
  simple(Solid::ptr s, Material::ptr m)
    : solid(s), material(m) {}
  double distance(vec const &p, vec const &d, Geometry::contact &co, int data) const
  { return solid->distance(p, d, co, data); }
  bool validate(Geometry::contact &co, vec const &, int data) const;
  contact process(Geometry::contact const &, int) const;
  int subparts() const
  { return solid->subparts(); }
  Box::box bounds(int data, Transform::ptr t) const
  { return solid->bounds(data, t); }
  Box::box ibounds(Transform::ptr t) const
  { return solid->ibounds(t); }
  bool inside(vec const &p) const
  { return solid->inside(p); }
};

struct transformed: base {
  base const *ptr;
  Transform::ptr transf;
  transformed(base const *p, Transform::ptr t)
    : ptr(p), transf(t) {}
  double distance(vec const &p, vec const &d, Geometry::contact &co, int data) const;
  bool validate(Geometry::contact &co, vec const &p, int data) const;
  contact process(Geometry::contact const &, int) const;
  int subparts() const
  { return ptr->subparts(); }
  Box::box bounds(int data, Transform::ptr t) const;
  Box::box ibounds(Transform::ptr t) const;
  bool inside(vec const &p) const;
};

struct union_: base {
  ptr obj1, obj2;
  int parts1, parts;

  union_(ptr o1, ptr o2);
  double distance(vec const &pos, vec const &dir, Geometry::contact &co, int p) const;
  bool validate(Geometry::contact &co, vec const &pos, int p) const;
  contact process(Geometry::contact const &, int) const;
  int subparts() const { return parts; }
  Box::box bounds(int p, Transform::ptr t) const;
  Box::box ibounds(Transform::ptr t) const;

  bool inside(vec const &pos) const {
    return obj1->inside(pos) || obj2->inside(pos);
  }
};

struct intersection: base {
  ptr obj1, obj2;
  int parts1, parts;

  intersection(ptr o1, ptr o2);
  double distance(vec const &pos, vec const &dir, Geometry::contact &co, int p) const;
  bool validate(Geometry::contact &co, vec const &pos, int p) const;
  contact process(Geometry::contact const &, int) const;
  int subparts() const { return parts; }
  Box::box bounds(int p, Transform::ptr t) const;
  Box::box ibounds(Transform::ptr t) const;

  bool inside(vec const &pos) const {
    return obj1->inside(pos) && obj2->inside(pos);
  }
};

struct difference: base {
  ptr obj1, obj2;
  int parts1, parts;

  difference(ptr o1, ptr o2);
  double distance(vec const &pos, vec const &dir, Geometry::contact &co, int p) const;
  bool validate(Geometry::contact &co, vec const &pos, int p) const;
  contact process(Geometry::contact const &, int) const;
  int subparts() const { return parts; }
  Box::box bounds(int p, Transform::ptr t) const;
  Box::box ibounds(Transform::ptr t) const;

  bool inside(vec const &pos) const {
    return obj1->inside(pos) && !obj2->inside(pos);
  }
};

}

#endif
