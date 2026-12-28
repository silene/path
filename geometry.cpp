#include <algorithm>
#include <vector>

#include "base.hpp"
#include "debug.hpp"
#include "geometry.hpp"

namespace Box {

box merge(vec const &v1, vec const &v2) {
  box b;
  for (int i = 0; i < 3; ++i) { b.p1[i] = std::min<float>(v1[i], v2[i]); }
  for (int i = 0; i < 3; ++i) { b.p2[i] = std::max<float>(v1[i], v2[i]); }
  return b;
}

box merge(box const &b1, vec const &v) {
  box b;
  for (int i = 0; i < 3; ++i) { b.p1[i] = std::min<float>(b1.p1[i], v[i]); }
  for (int i = 0; i < 3; ++i) { b.p2[i] = std::max<float>(b1.p2[i], v[i]); }
  return b;
}

box merge(box const &b1, box const &b2) {
  box b;
  for (int i = 0; i < 3; ++i) { b.p1[i] = std::min<float>(b1.p1[i], b2.p1[i]); }
  for (int i = 0; i < 3; ++i) { b.p2[i] = std::max<float>(b1.p2[i], b2.p2[i]); }
  return b;
}

box intersect(box const &b1, box const &b2) {
  box b;
  for (int i = 0; i < 3; ++i) { b.p1[i] = std::max<float>(b1.p1[i], b2.p1[i]); }
  for (int i = 0; i < 3; ++i) { b.p2[i] = std::min<float>(b1.p2[i], b2.p2[i]); }
  return b;
}

vec center(box const &b) {
  vec v;
  for (int i = 0; i < 3; ++i) { v[i] = 0.5 * (b.p1[i] + b.p2[i]); }
  return v;
}

}


namespace Ball {

void inflate(ball &b, vec const &v) {
  if (b.radius < 0.) {
    b.center = v;
    b.radius = 0.;
    return;
  }
  double d = norm(v - b.center);
  if (d <= b.radius) return;
  b.center = mix(b.center, v, 0.5 - 0.5 * b.radius / d);
  b.radius = 0.5 * (b.radius + d);
}

}

namespace Transform {

box transform::b_of_relative(box const &b) const {
  box r = Box::empty;
  for (int i = 0; i < 8; ++i) {
    vec v;
    for (int j = 0; j < 3; ++j) {
      v[j] = (i & (1 << j)) ? b.p2[j] : b.p1[j];
    }
    r = Box::merge(r, p_of_relative(v));
  }
  return r;
}

transform scale(double s) {
  return { Matrix::scale(1. / s), Matrix::scale(s) };
}

transform scale(vec const &s) {
  return { Matrix::scale({ 1. / s[0], 1. / s[1], 1. / s[2] }), Matrix::scale(s) };
}

transform rotate(vec const &r, double a) {
  return { Matrix::rotate(r, a), Matrix::rotate(r, -a) };
}

transform translate(vec const &v) {
  return { Matrix::translate(-v), Matrix::translate(v) };
}

transform operator*(transform const &t1, transform const &t2) {
  return { t2.mto * t1.mto, t1.mof * t2.mof };
}


transform *iso(vec const &c, double s, vec const &r, double a) {
  return new transform(translate(c) * scale(s) * rotate(r, a));
}

}

point2 toUV(Vector::vec const &p, Vector::vec const &q, Vector::vec const &r) {
  // the barycentric coordinates u, v, 1-u-v are proportional
  // to the areas of the three subtriangles opr, oqr, pqr
  Vector::vec n = cross(p, q);
  double d = (n | n);
  double u = (n | cross(r, q)) / d;
  double v = (n | cross(p, r)) / d;
  return { u, v };
}

namespace Geometry {

using Box::box;

struct subobject {
  int obj, data;
};

static std::vector<subobject> subobjects;

struct boxed_subobject {
  int obj, data;
  box bo;
};

struct split {
  // If axis is negative, [left,right) is the range of subobjects.
  // Otherwise, left, center, and right are the indices of the children.
  int axis;
  int left, center, right;
  box bo;
};

static std::vector<split> splits;

struct bs_cmp {
  int axis;
  bool operator()(boxed_subobject const &b1, boxed_subobject const &b2) const {
    return b1.bo.p2[axis] < b2.bo.p2[axis];
  }
};

struct bs_part {
  double value;
  int axis;
  bool operator()(boxed_subobject const &b) const {
    return b.bo.p1[axis] < value;
  }
};

int split_objs(std::vector<boxed_subobject> &bs, int ib, int ie, int ax, int axm) {
  if (ib == ie) return -1;
  if (ie - ib <= 1) {
    box b = ie > ib ? bs[ib].bo : Box::empty;
    splits.push_back(split { -1, ib, -1, ie, b } );
    return splits.size() - 1;
  }
  std::sort(&bs[ib], &bs[ie], bs_cmp { ax });
  int im = (ib + ie) / 2;
  double v = bs[im - 1].bo.p2[ax];
  int in = std::partition(&bs[im], &bs[ie], bs_part { v, ax }) - &bs[0];
  if (im > ib + 1) {
    im = std::max(ib + 1, (3 * im - in) / 2);
    v = bs[im - 1].bo.p2[ax];
    in = std::partition(&bs[im], &bs[in], bs_part { v, ax }) - &bs[0];
  }
  if (ax != axm && 4 * in >= ib + 3 * ie) {
    if (axm < 0) axm = ax;
    if (++ax == 3) ax = 0;
    return split_objs(bs, ib, ie, ax, axm);
  }
  //if (ax == axm && in == ie) goto no_split;
  int axn = ax;
  if (++axn == 3) axn = 0;
  int il = split_objs(bs, ib, im, axn, -1);
  int ic = split_objs(bs, im, in, axn, -1);
  int ir = split_objs(bs, in, ie, axn, -1);
  box b = Box::empty;
  if (il >= 0) b = merge(b, splits[il].bo);
  if (ic >= 0) b = merge(b, splits[ic].bo);
  if (ir >= 0) b = merge(b, splits[ir].bo);
  splits.push_back(split { ax, il, ic, ir, b });
  return splits.size() - 1;
}

void prepare_bounds() {
  std::vector<boxed_subobject> bs;
  for (Object::ptr const &o: Scene::objects) {
    int on = &o - &Scene::objects[0];
    int n = o->subparts();
    for (int i = 0; i < n; ++i) {
      box b = o->bounds(i, NULL);
      bs.push_back(boxed_subobject { on, i, b });
    }
  }
  split_objs(bs, 0, bs.size(), 0, -1);
  for (auto const &b: bs) {
    subobjects.push_back(subobject { b.obj, b.data });
  }
  //print_splits(splits.size() - 1, 0);
}

#if 0
void print_splits(int si, int d) {
  std::string indent(d, ' ');
  if (si < 0) {
    std::cout << indent << "{},\n";
    return;
  }
  split const &s = splits[si];
  if (s.axis < 0) {
    std::cout << indent << "{ ";
    for (int i = s.left; i < s.right; ++i) std::cout << i << ", ";
    std::cout << "},\n";
    return;
  }
  std::cout << indent << "{ axis = " << s.axis << ",\n";
  print_splits(s.left, d + 2);
  print_splits(s.center, d + 2);
  print_splits(s.right, d + 2);
  std::cout << indent << "},\n";
}
#endif

struct contact_helper {
  vec pos, dir;
  mutable int64_t d_boxes;
  Vector::small spos, invdir;
  full_contact co;
  contact_helper(vec const &p, vec const &d);
  ~contact_helper() { dbg->boxes += d_boxes; }
  bool test_box(box const &b, float dmax) const;
  bool scan_range(int ib, int ie);
  bool scan_split(int sp);
};

contact_helper::contact_helper(vec const &p, vec const &d)
  : pos(p), dir(d), d_boxes(0)
{
  for (int i = 0; i < 3; ++i) {
    invdir[i] = d[i] ? 1. / d[i] : 0.;
    spos[i] = - p[i] / d[i];
  }
}

bool contact_helper::test_box(box const &b, float dmax) const {
  ++d_boxes;
  float v1 = 0, v2 = dmax;
  for (int i = 0; i < 3; ++i) {
    if (!invdir[i]) continue;
#ifdef FP_FAST_FMAF
    float t1 = fmaf(b.p1[i], invdir[i], spos[i]);
    float t2 = fmaf(b.p2[i], invdir[i], spos[i]);
#else
    float t1 = b.p1[i] * invdir[i] + spos[i];
    float t2 = b.p2[i] * invdir[i] + spos[i];
#endif
    if (t2 < t1) std::swap(t1, t2);
    if (t1 > v1) v1 = t1;
    if (t2 < v2) v2 = t2;
    if (v2 < v1) return false;
  }
  return true;
}

bool contact_helper::scan_range(int ib, int ie) {
  bool res = false;
  full_contact &bco = co;
  for (int i = ib; i < ie; ++i) {
    subobject const &o = subobjects[i];
    Object::ptr obj = Scene::objects[o.obj];
    ++dbg->solids;
    contact co;
    double d = 0.;
    for (;;) {
      d += 1e-6;
      double dd = obj->distance(pos + d * dir, dir, co, o.data);
      if (dd <= 1e-10) continue;
      if (dd == INFINITY) { d = INFINITY; break; }
      d += dd;
      if (d >= bco.dist) break;
      if (obj->validate(co, pos + d * dir, o.data)) break;
    }
    if (d >= bco.dist) continue;
    bco.co = co;
    bco.dist = d;
    bco.obj = obj;
    bco.data = o.data;
    res = true;
  }
  return res;
}

bool contact_helper::scan_split(int sp) {
  split const &s = splits[sp];
  if (!test_box(s.bo, co.dist)) return false;
  if (s.axis < 0)
    return scan_range(s.left, s.right);
  int sl = s.left, sc = s.center, sr = s.right;
  if (dir[s.axis] < 0) { std::swap(sl, sr); }
  bool bl = sl >= 0 && scan_split(sl);
  bool bc = sc >= 0 && scan_split(sc);
  if (bl) return true;
  bool br = sr >= 0 && scan_split(sr);
  return bc | br;
}

full_contact find_contact(vec const &p, vec const &d, double dmax) {
  contact_helper helper(p, d);
  helper.co.dist = dmax;
  if (!splits.empty())
    helper.scan_split(splits.size() - 1);
  return helper.co;
}

}
