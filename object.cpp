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
  vec p2 = transf->to_relative(p);
  vec d2 = transf->to_relative_d(d);
  double v = ptr->distance(p2, d2, co, data);
  return v * transf->scale;
}

contact transformed::process(Geometry::contact const &co, int data) const {
  contact res = ptr->process(co, data);
  res.normal = transf->of_relative_d(res.normal);
  res.snormal = transf->of_relative_d(res.snormal);
  return res;
}

Box::box transformed::bounds(int data, Transform::ptr t) const {
  assert(t == NULL); // TODO
  return ptr->bounds(data, transf);
}

bool transformed::inside(vec const &p) const {
  return ptr->inside(transf->to_relative(p));
}

}
