#include "camera.hpp"
#include "color.hpp"
#include "debug.hpp"
#include "light.hpp"
#include "material.hpp"
#include "object.hpp"
#include "path.hpp"
#include "sdf.hpp"
#include "solid.hpp"

namespace Settings {

double max_depth = 100;
skind shadows = Weighted;
int min_steps = 4, max_steps = 20;
int min_samples = 30, max_samples = 10000;
double variance = 0.01;
bool regularize = false;

}

// Werner, Glantschnig, Ambrosch-Draxl, JPCRD 2009
Spectrum::sampled silver_n { {
  { 354.241, 1.4685 },
  { 381.490, 1.2298 },
  { 413.281, 0.6230 },
  { 450.852, 0.1930 },
  { 495.937, 0.1394 },
  { 551.041, 0.1338 },
  { 619.921, 0.1466 },
  { 708.481, 0.1747 },
  { 826.561, 0.2242 } } };

Spectrum::sampled silver_k { {
  { 354.241, 1.4048 },
  { 381.490, 1.3234 },
  { 413.281, 1.3282 },
  { 450.852, 2.0570 },
  { 495.937, 2.6785 },
  { 551.041, 3.2689 },
  { 619.921, 3.9130 },
  { 708.481, 4.6754 },
  { 826.561, 5.6373 } } };

using Vector::vec;

namespace Scene {

std::vector<Light::ptr> lights {
  new Light::spot {
      new Spectrum::blackbody { 250., 6500 },
      { 10., 10., -10. },
      Vector::normalize({ -1., -1., 1. }),
      0.997, 0.99 },
  new Light::directional {
    new Spectrum::blackbody { 0.15, 4300 },
    Vector::normalize({ -0.2, 0.8, -0.3 }) },
};

std::vector<Object::ptr> objects {
  new Object::simple {
    new Solid::plane { { 0., 1., 0. }, 1. },
    new Material::lambertian { new Spectrum::xyY { 0.25, 0.55, 0.4 } } },
  new Object::simple {
    new Solid::plane { Vector::normalize ({ 1., 0., -1. }), 2.5 },
    new Material::lambertian { new Spectrum::uniform { 0.9 } } },
  new Object::simple {
    new Solid::plane { Vector::normalize ({ -1., 0., -1. }), 2.5 },
    new Material::reflective { &silver_n, &silver_k } },
  new Object::simple {
    new Solid::sdf {
      new SDF::smooth_union { 0.25,
        new SDF::sphere { { 2., -0.4, -1.2 }, 0.6 },
        new SDF::sphere { { 2., 0.4, -1.2 }, 0.3 } } },
    new Material::lambertian { new Spectrum::xyY { 0.43, 0.5, 0.9 } } },
  new Object::transformed {
    new Object::simple {
      new Solid::sdf {
        new SDF::difference {
          new SDF::inflated { 0.3,
            new SDF::box { { 0., 0., 0. }, { 0.7, 0.7, 0.7 } } },
          new SDF::union_ {
            new SDF::sphere { { 0., 0., -1.1 }, 0.15 },
            new SDF::sphere { { 0.3, 1.1, 0.3 }, 0.15 },
            new SDF::sphere { { -0.3, 1.1, -0.3 }, 0.15 },
            new SDF::sphere { { 1.1, -0.4, 0.4 }, 0.15 },
            new SDF::sphere { { 1.1, 0., 0. }, 0.15 },
            new SDF::sphere { { 1.1, 0.4, -0.4 }, 0.15 },
            new SDF::sphere { { -0.4, -0.2, 1.1 }, 0.15 },
            new SDF::sphere { { 0., -0.2, 1.1 }, 0.15 },
            new SDF::sphere { { 0.4, -0.2, 1.1 }, 0.15 },
            new SDF::sphere { { -0.4, 0.2, 1.1 }, 0.15 },
            new SDF::sphere { { 0., 0.2, 1.1 }, 0.15 },
            new SDF::sphere { { 0.4, 0.2, 1.1 }, 0.15 }, } }, },
      new Material::lambertian { new Spectrum::xyY { 0.56, 0.38, 0.9 } } },
    new Transform::iso { { 0., 0., 0. }, 1., { 0., 1., 0. }, -1.05 } },
};

}

namespace Camera {

Camera::ptr camera = new simple_lens {
    vec { 1., 4.5, -14. },
    vec { 0.9, 0.1, -0.8 },
    1.,
    0.05 };

}

int main() {
  Solver::prepare();
  integrator worker(400, 400);
  worker.tiled();
  worker.img.save("foo.ppm");
  Debug::dump();
  return 0;
}
