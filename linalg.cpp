#include "linalg.hpp"

namespace Vector {

vec cross(vec const &u, vec const &v) {
  vec w;
  w[0] = u[1] * v[2] - u[2] * v[1];
  w[1] = u[2] * v[0] - u[0] * v[2];
  w[2] = u[0] * v[1] - u[1] * v[0];
  return w;
}

point2 from_octahedron(vec const &dir) {
  vec d = (1. / (std::abs(dir[0]) + std::abs(dir[1]) + std::abs(dir[2]))) * dir;
  double u = d[0], v = d[2];
  if (d[1] < 0.) {
    double t = u;
    u = std::copysign(1. - std::abs(v), u);
    v = std::copysign(1. - std::abs(t), v);
  }
  return { (u + 1.) * 0.5, (v + 1.) * 0.5 };
}

vec to_octahedron(point2 const &uv) {
  double x = uv[0] * 2. - 1., z = uv[1] * 2. - 1.;
  double y = 1. - (std::abs(x) + std::abs(z));
  if (y < 0) {
    double t = x;
    x = std::copysign(1. - std::abs(z), x);
    z = std::copysign(1. - std::abs(t), z);
  }
  return normalize({ x, y, z });
}

/*
(clockwise sectors of angle pi/4)
sector 0: r = x pos, t in +0 to +1, final in 0 to 1
sector 1: r = y pos, t in +1 to +2, final in 1 to 2
sector 2: r = y pos, t in +2 to +3, final in 2 to 3
sector 3: r = x neg, t in -1 to -0, final in 3 to 4
sector 4: r = x neg, t in +0 to +1, final in 4 to 5
sector 5: r = y neg, t in +1 to +2, final in 5 to 6
sector 6: r = y neg, t in +2 to +3, final in 6 to 7
sector 7: r = x pos, t in -1 to -0, final in 7 to 8

triangle O - (1,Y) - (1,Y+dY) with Y = y/x
gets mapped to
triangle O - (cos t, sin t) - (cos (t + dt), sin (t + dt)) for some t

equality of relative areas -> dY/8 = dt/2pi
t = pi/4 Y = pi/4 y/x
*/

point2 to_disk(point2 const &uv) {
  double x = 2. * uv[0] - 1., y = 2. * uv[1] - 1.;
  if (x == 0 && y == 0) return { 0., 0. };
  double r, t;
  if (std::abs(y) > std::abs(x)) {
    r = y;
    t = 2. - x / y;
  } else {
    r = x;
    t = y / x;
  }
  if (r == 0.) return { 0., 0. };
  t *= M_PI * 0.25;
  return { r * cos(t), r * sin(t) };
}

/*
A_sph(z >= Z) = int_(cos t >= Z) 2pi sin t dt = 2pi (1 - Z)
A_dsk(r <= R) = pi R²
equal area means A_dsk/pi = A_sph/2pi
so R = sqrt(1 - Z) and Z = 1 - R²
*/

point2 from_hemisphere(vec const &dir) {
  double x = std::abs(dir[0]), z = std::abs(dir[2]);
  bool s = x < z;
  if (s) std::swap(x, z);
  double u = sqrt(1 - std::abs(dir[1]));
  double p = (4. / M_PI) * atan2(z, x);
  double v = u * p;
  if (s) std::swap(u, v);
  u = std::copysign(u, dir[0]);
  v = std::copysign(v, dir[2]);
  return { (u + 1.) * 0.5, (v + 1.) * 0.5 };
}

vec to_hemisphere(point2 const &uv) {
  double u = uv[0] * 2. - 1., v = uv[1] * 2. - 1.;
  double r, t;
  if (std::abs(v) > std::abs(u)) {
    r = v;
    t = 2. - u / v;
  } else {
    r = u;
    t = v / u;
  }
  if (r == 0.) return { 0., 1., 0. };
  t *= M_PI * 0.25;
  double rr = r * sqrt(2. - r*r);
  double x = cos(t) * rr, y = 1. - r*r, z = sin(t) * rr;
  return { x, y, z };
}

/*
For 0 <= u, v <= 1, and u + v <= 1,
r = u + v
p = pi/4 (1 + (v - u)/r)
x = cos p * r sqrt(2 - r²)
y = 1 - r²
z = sin p * r sqrt(2 - r²)
*/

point2 from_sphere(vec const &dir) {
  double x = std::abs(dir[0]), z = std::abs(dir[2]);
  double r = sqrt(1 - std::abs(dir[1]));
  double p = (4. / M_PI) * atan2(z, x);
  double v = 0.5 * r * p, u = r - v;
  u = std::copysign(u, dir[0]);
  v = std::copysign(v, dir[2]);
  if (dir[1] < 0.) {
    double t = u;
    u = std::copysign(1. - std::abs(v), u);
    v = std::copysign(1. - std::abs(t), v);
  }
  return { (u + 1.) * 0.5, (v + 1.) * 0.5 };
}

vec to_sphere(point2 const &uv) {
  double u = uv[0] * 2. - 1., v = uv[1] * 2. - 1.;
  double sr = 1. - (std::abs(u) + std::abs(v));
  double r = 1. - std::abs(sr), p = std::abs(v) - std::abs(u);
  if (r == 0.) return { 0., std::copysign(1., sr), 0. };
  p = 0.25 * M_PI * (1. + p / r);
  double rr = r * sqrt(2. - r*r);
  double x = cos(p) * rr, y = 1. - r*r, z = sin(p) * rr;
  x = std::copysign(x, u);
  y = std::copysign(y, sr);
  z = std::copysign(z, v);
  return { x, y, z };
}

}

namespace Matrix {

vec operator*(mat const &m, vec const &v) {
  return {
    m[0] * v[0] + m[1] * v[1] + m[2] * v[2],
    m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
    m[6] * v[0] + m[7] * v[1] + m[8] * v[2] };
}

mat operator+(mat const &m, mat const &n) {
  mat r;
  for (int i = 0; i < 9; ++i) { r[i] = m[i] + n[i]; }
  return r;
}

mat operator*(double a, mat const &m) {
  mat r;
  for (int i = 0; i < 9; ++i) { r[i] = a * m[i]; }
  return r;
}

mat diag(double a, double b, double c) {
  return { a, 0., 0., 0., b, 0., 0., 0., c };
}

mat transpose(mat const &m) {
  return {
    m[0], m[3], m[6],
    m[1], m[4], m[7],
    m[2], m[5], m[8] };
}

mat rotation(vec const &v, double a) {
  double c = cos(a), s = sin(a), cc = 1 - c;
  mat res = { 0., -v[2], v[1], v[2], 0., -v[0], -v[1], v[0], 0. };
  res = diag(c, c, c) + s * res;
  for (int i = 0; i < 9; ++i) {
    res[i] += cc * v[i / 3] * v[i % 3];
  }
  return res;
}

mat rotation_zy(vec const &z, vec const &y) {
  vec p = normalize(z);
  vec q = normalize(cross(y, p));
  vec r = normalize(cross(p, q));
  return { q[0], r[0], p[0], q[1], r[1], p[1], q[2], r[2], p[2] };
}

// (1 + s x² a) (s + y² a) - s b² = s + y² a + x² a + s x² y² a² - s x² y² a² = s - (x² + y²) / (s + z) = s - (s² - z²) / (s + z) = z
// - s x y² a + s x (s + y² a) = x
// - s x² y a + (1 + s x² a) y = y
mat basis(vec const &v) {
  double s = std::copysign(1., v[2]);
  double a = -1. / (s + v[2]);
  double b = v[0] * v[1] * a;
  return {
    1. + v[0] * v[0] * s * a,  b, v[0],
    s * b, s + v[1] * v[1] * a, v[1],
    -s * v[0], - v[1], v[2] };
}

mat4 operator*(mat4 const &m, mat4 const &n) {
  mat4 r;
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      double v = 0.;
      for (int k = 0; k < 4; ++k) {
        v += m[4 * i + k] * n[4 * k + j];
      }
      r[4 * i + j] = v;
    }
  }
  return r;
}

vec mul_p(mat4 const &m, vec const &v) {
  std::array<double,4> r {
    m[0] * v[0] + m[1] * v[1] + m[2] * v[2] + m[3],
    m[4] * v[0] + m[5] * v[1] + m[6] * v[2] + m[7],
    m[8] * v[0] + m[9] * v[1] + m[10] * v[2] + m[11],
    m[12] * v[0] + m[13] * v[1] + m[14] * v[2] + m[15] };
  if (r[3] == 1.) return { r[0], r[1], r[2] };
  double f = 1. / r[3];
  return { r[0] * f, r[2] * f, r[2] * f };
}

vec mul_d(mat4 const &m, vec const &v) {
  return {
    m[0] * v[0] + m[1] * v[1] + m[2] * v[2],
    m[4] * v[0] + m[5] * v[1] + m[6] * v[2],
    m[8] * v[0] + m[9] * v[1] + m[10] * v[2] };
}

vec mul_n(mat4 const &m, vec const &v) {
  return {
    m[0] * v[0] + m[4] * v[1] + m[8] * v[2],
    m[1] * v[0] + m[5] * v[1] + m[9] * v[2],
    m[2] * v[0] + m[6] * v[1] + m[10] * v[2] };
}

mat4 translate(vec const &p) {
  return {
    1., 0., 0., p[0],
    0., 1., 0., p[1],
    0., 0., 1., p[2],
    0., 0., 0., 1. };
}

mat4 scale(vec const &p) {
  return {
    p[0], 0., 0., 0.,
    0., p[1], 0., 0.,
    0., 0., p[2], 0.,
    0., 0., 0., 1. };
}

mat4 scale(double s) {
  return {
    s, 0., 0., 0.,
    0., s, 0., 0.,
    0., 0., s, 0.,
    0., 0., 0., 1. };
}

mat4 rotate(vec const &r, double a) {
  mat m = rotation(r, a);
  return {
    m[0], m[1], m[2], 0.,
    m[3], m[4], m[5], 0.,
    m[6], m[7], m[8], 0.,
    0., 0., 0., 1. };
}

}
