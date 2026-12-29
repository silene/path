#ifndef GEOMETRY_HPP
#define GEOMETRY_HPP

#include <cmath>

#include "linalg.hpp"

namespace Box {

struct box {
  Vector::small p1, p2;
};

box constexpr empty { { INFINITY, INFINITY, INFINITY }, { -INFINITY, -INFINITY, -INFINITY } };

box constexpr whole { { -INFINITY, -INFINITY, -INFINITY }, { INFINITY, INFINITY, INFINITY } };

using Vector::vec;

box merge(vec const &v1, vec const &v2);
box merge(box const &b1, vec const &v);
box merge(box const &b1, box const &b2);
box intersect(box const &b1, box const &b2);
vec center(box const &b);

}

namespace Ball {

using Vector::vec;

struct ball {
  vec center;
  double radius;
};

ball constexpr empty { vec(), -INFINITY };

void inflate(ball &b, vec const &v);

}

namespace Transform {

namespace {

using Vector::vec;
using Matrix::mat;
using Matrix::mat4;
using Box::box;

}

struct transform {
  mat4 mto, mof;
  vec p_to_relative(vec const &p) const { return mul_p(mto, p); }
  vec p_of_relative(vec const &p) const { return mul_p(mof, p); }
  vec d_to_relative(vec const &d) const { return mul_d(mto, d); }
  vec n_of_relative(vec const &n) const { return normalize(mul_n(mto, n)); }
  box b_of_relative(box const &b) const;
};

transform scale(double);
transform scale(vec const &);
transform rotate(vec const &, double);
transform translate(vec const &);
transform operator*(transform const &, transform const &);

transform *iso(vec const &c, double s, vec const &r, double a);

using ptr = transform const *;

}

point2 toUV(Vector::vec const &p, Vector::vec const &q, Vector::vec const &r);

namespace Object {

struct base;

}

namespace Geometry {

namespace {
using Vector::vec;
}

struct contact {
  vec pos, normal; // in the local basis
  point2 uv; // local to the part
  int data; // the part number
};

struct full_contact {
  contact co;
  double dist = INFINITY;
  Object::base const *obj = NULL;
  int data;
};

full_contact find_contact(vec const &p, vec const &d, double dmax);

void prepare_bounds();

}

#endif
