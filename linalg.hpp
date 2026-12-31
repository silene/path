#ifndef LINALG_HPP
#define LINALG_HPP

#include <array>
#include <cmath>

using point2 = std::array<double, 2>;

namespace Vector {

struct small: std::array<float, 3> {};

struct vec: std::array<double, 3> {
  operator small() const {
    return small { (float)(*this)[0], (float)(*this)[1], (float)(*this)[2] };
  }
};

inline vec &operator+=(vec &u, vec const &v) {
  for (int i = 0; i < 3; ++i) { u[i] += v[i]; }
  return u;
}

inline vec operator+(vec const &u, vec const &v) {
  return { u[0] + v[0], u[1] + v[1], u[2] + v[2] };
}

inline vec operator-(vec const &u, vec const &v) {
  return { u[0] - v[0], u[1] - v[1], u[2] - v[2] };
}

inline vec operator-(vec const &u) {
  return { -u[0], -u[1], -u[2] };
}

inline vec &operator*=(vec &u, double a) {
  for (int i = 0; i < 3; ++i) { u[i] *= a; }
  return u;
}

inline vec operator*(double a, vec const &u) {
  return { a * u[0], a * u[1], a * u[2] };
}

inline double operator|(vec const &u, vec const &v) {
  return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
}

inline double norm(vec const &u) {
  return sqrt(u|u);
}

inline vec normalize(vec const &u) {
  return (1 / norm(u)) * u;
}

inline vec mix(vec const &u, vec const &v, double k) {
  return (1 - k) * u + k * v;
}

inline vec operator*(vec const &u, vec const &v) {
  return { u[0] * v[0], u[1] * v[1], u[2] * v[2] };
}

vec cross(vec const &u, vec const &v);

point2 from_octahedron(vec const &dir);
vec to_octahedron(point2 const &uv);

// Area-preserving mapping
point2 from_hemisphere(vec const &dir);
vec to_hemisphere(point2 const &uv);
point2 from_sphere(vec const &dir);
vec to_sphere(point2 const &uv);
point2 to_disk(point2 const &uv);

}


namespace Matrix {

namespace {

using Vector::vec;

}

struct mat: std::array<double, 9> {};

vec operator*(mat const &m, vec const &v);
mat operator+(mat const &m, mat const &n);
mat operator*(double a, mat const &m);

mat diag(double a, double b, double c);
mat transpose(mat const &m);
mat rotation(vec const &v, double a);
mat rotation_zy(vec const &z, vec const &y);
mat basis(vec const &v);

struct mat4: std::array<double, 16> {};

mat4 operator*(mat4 const &m, mat4 const &n);
vec mul_p(mat4 const &m, vec const &p);
vec mul_d(mat4 const &m, vec const &d);
vec mul_n(mat4 const &m, vec const &d);

mat4 translate(vec const &);
mat4 rotate(vec const &, double a);
mat4 scale(double);
mat4 scale(vec const &);

}

#endif
