#include <cassert>
#include <complex>

#include "camera.hpp"
#include "color.hpp"
#include "debug.hpp"
#include "light.hpp"
#include "material.hpp"
#include "mesh.hpp"
#include "object.hpp"
#include "path.hpp"

namespace Settings {

double max_depth = 100;
skind shadows = Weighted;
int min_steps = 4, max_steps = 20;
int min_samples = 30, max_samples = 10000;
double variance = 0.01;
bool regularize = false;

}

static double julia_iter(std::complex<double> const &c, double x, double y) {
  std::complex z { x, y };
  for (int i = 0; i < 10000; ++i) {
    z = z * z + c;
    if (std::abs(z) > 1e20) {
      // When diverging, z_{i+1} ≈ z_i^2, so log2(log(|z_i|)) - i is constant.
      double llk = log2(log(std::abs(z))) - i;
      return -llk;
    }
  }
  return 1.;
}

static double julia_dist(std::complex<double> const &c, double x, double y) {
  std::complex z { x, y };
  double dz = 1.;
  for (int i = 0; i < 10000; ++i) {
    dz = 2. * std::abs(z) * dz;
    z = z * z + c;
    if (std::abs(z) > 1e20) {
      // When diverging, z_{i+1} ≈ z_i^2, so |z_i| / dz_i * log(|z_i|) is constant
      return std::abs(z) / dz * log(std::abs(z));
    }
  }
  return 0.;
}

static int const N = 1000;
static std::complex const jc { -0.8, 0.16 };
static double const jx = 0.85, jy = 0.1, js = 0.5;

static Image::ptr draw_julia() {
  Image::plain *img = new Image::plain(true, Image::CLAMP);
  int d = 1024;
  img->width = d;
  img->height = d;
  img->data.resize(d * d * 3);
  for (int y = 0; y < d; ++y) {
    for (int x = 0; x < d; ++x) {
      double xx = ((x + 0.5) / d - 0.5) * js + jx,
             yy = ((y + 0.5) / d - 0.5) * js + jy;
      double c = 0.0075 * julia_iter(jc, xx, yy);
      //c = std::clamp(c, 0., 1.);
      c = tanh(c);
      int i = (y * d + x) * 3;
      img->data[i + 0] = c;
      img->data[i + 1] = 1. - 0.25 * c;
      img->data[i + 2] = 1. - c;
    }
  }
  return img;
}

namespace Scene {

std::vector<Light::ptr> lights {
  new Light::directional {
    new Spectrum::blackbody { 1.5, 4300 },
    Vector::normalize({ -4., 8., -3. }) },
  new Light::uniform {
    new Spectrum::blackbody { 0.15, 6500 } },
};

std::vector<Object::ptr> objects {
  new Object::transformed {
    new Object::simple {
      new Solid::square_mesh {
        [](double u, double v) {
          double x = (u - 0.5) * js + jx, y = (v - 0.5) * js + jy;
          return 0.15 * tanh(30 * julia_dist(jc, x, y));
        }, N },
      new Material::lambertian { new Spectrum::from_texture(draw_julia()) } },
    new Transform::iso { { 0., 0., 0. }, 4., { 0., 1., 0. }, 0. } },
};

}

namespace Camera {

Camera::ptr camera = new simple {
  vec { 0.9, 6., -5. },
  vec { 0., 0., -0.2 },
  1.
};

}

int main() {
  Solver::prepare();
  integrator worker(400, 400);
  worker.tiled();
  worker.img.save("foo.ppm");
  Debug::dump();
  return 0;
}
