#include <cassert>

#include "object.hpp"

namespace Object {

double simple::distance(vec const &p, vec const &d, Geometry::contact &co, int data) const {
  double dd = solid->distance(p, d, co, data);
  co.pos = p + dd * d;
  return dd;
}

contact simple::process(Geometry::contact const &co, int) const {
  contact res;
  res.normal = co.normal;
  res.snormal = solid->snormal(co);
  res.uv = solid->uv(co);
  res.material = material;
  return res;
}

double transformed::distance(vec const &p, vec const &d, Geometry::contact &co, int data) const {
  vec p2 = transf->p_to_relative(p);
  vec d2 = transf->d_to_relative(d);
  return ptr->distance(p2, d2, co, data);
}

bool transformed::validate(Geometry::contact &co, vec const &p, int data) const {
  vec p2 = transf->p_to_relative(p);
  return ptr->validate(co, p2, data);
}

contact transformed::process(Geometry::contact const &co, int data) const {
  contact res = ptr->process(co, data);
  res.normal = transf->n_of_relative(res.normal);
  res.snormal = transf->n_of_relative(res.snormal);
  return res;
}

Box::box transformed::bounds(int data, Transform::ptr t) const {
  if (!t) return ptr->bounds(data, transf);
  Transform::transform tr = *t * *transf;
  return ptr->bounds(data, &tr);
}

Box::box transformed::ibounds(Transform::ptr t) const {
  if (!t) return ptr->ibounds(transf);
  Transform::transform tr = *t * *transf;
  return ptr->ibounds(&tr);
}

bool transformed::inside(vec const &p) const {
  return ptr->inside(transf->p_to_relative(p));
}

union_::union_(ptr o1, ptr o2)
  : obj1(o1), obj2(o2), parts1(obj1->subparts()),
    parts(parts1 + obj2->subparts())
{}

double union_::distance(vec const &pos, vec const &dir, Geometry::contact &co, int p) const {
  if (p < parts1) return obj1->distance(pos, dir, co, p);
  return obj2->distance(pos, dir, co, p - parts1);
}

bool union_::validate(Geometry::contact &co, vec const &pos, int p) const {
  if (p < parts1)
    return obj1->validate(co, pos, p) && !obj2->inside(pos);
  return obj2->validate(co, pos, p - parts1) && !obj1->inside(pos);
}

contact union_::process(Geometry::contact const &co, int p) const {
  if (p < parts1) return obj1->process(co, p);
  return obj2->process(co, p - parts1);
}

Box::box union_::bounds(int p, Transform::ptr t) const {
  if (p < parts1) return obj1->bounds(p, t);
  return obj2->bounds(p - parts1, t);
}

Box::box union_::ibounds(Transform::ptr t) const {
  return Box::merge(obj1->ibounds(t), obj2->ibounds(t));
}

intersection::intersection(ptr o1, ptr o2)
  : obj1(o1), obj2(o2), parts1(obj1->subparts()),
    parts(parts1 + obj2->subparts())
{}

double intersection::distance(vec const &pos, vec const &dir, Geometry::contact &co, int p) const {
  if (p < parts1) return obj1->distance(pos, dir, co, p);
  return obj2->distance(pos, dir, co, p - parts1);
}

bool intersection::validate(Geometry::contact &co, vec const &pos, int p) const {
  if (p < parts1)
    return obj1->validate(co, pos, p) && obj2->inside(pos);
  return obj2->validate(co, pos, p - parts1) && obj1->inside(pos);
}

contact intersection::process(Geometry::contact const &co, int p) const {
  if (p < parts1) return obj1->process(co, p);
  return obj2->process(co, p - parts1);
}

Box::box intersection::bounds(int p, Transform::ptr t) const {
  if (p < parts1) return Box::intersect(obj1->bounds(p, t), obj2->ibounds(t));
  return Box::intersect(obj2->bounds(p - parts1, t), obj1->ibounds(t));
}

Box::box intersection::ibounds(Transform::ptr t) const {
  return Box::intersect(obj1->ibounds(t), obj2->ibounds(t));
}

difference::difference(ptr o1, ptr o2)
  : obj1(o1), obj2(o2), parts1(obj1->subparts()),
    parts(parts1 + obj2->subparts())
{}

double difference::distance(vec const &pos, vec const &dir, Geometry::contact &co, int p) const {
  if (p < parts1) return obj1->distance(pos, dir, co, p);
  return obj2->distance(pos, dir, co, p - parts1);
}

bool difference::validate(Geometry::contact &co, vec const &pos, int p) const {
  if (p < parts1)
    return obj1->validate(co, pos, p) && !obj2->inside(pos);
  return obj2->validate(co, pos, p - parts1) && obj1->inside(pos);
}

contact difference::process(Geometry::contact const &co, int p) const {
  if (p < parts1) return obj1->process(co, p);
  contact res = obj2->process(co, p - parts1);
  res.normal = - res.normal;
  res.snormal = - res.snormal;
  return res;
}

Box::box difference::bounds(int p, Transform::ptr t) const {
  if (p < parts1) return obj1->bounds(p, t);
  return Box::intersect(obj2->bounds(p - parts1, t), obj1->ibounds(t));
}

Box::box difference::ibounds(Transform::ptr t) const {
  return obj1->ibounds(t);
}

}
