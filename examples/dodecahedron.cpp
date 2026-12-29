#include "camera.hpp"
#include "color.hpp"
#include "debug.hpp"
#include "light.hpp"
#include "material.hpp"
#include "object.hpp"
#include "path.hpp"
#include "solid.hpp"

namespace Settings {

double max_depth = 100;
skind shadows = Weighted;
int min_steps = 4, max_steps = 20;
int min_samples = 30, max_samples = 1000;
double variance = 0.005;
bool regularize = false;

}

/***
 * The environment map is from Bernhard Vogel and was converted
 * by Benedikt Bitterli:
 * https://dativ.at/lightprobes/
 * https://benedikt-bitterli.me/resources/
 */

// Werner, Glantschnig, Ambrosch-Draxl, JPCRD 2009
Spectrum::sampled gold_n { {
  { 354.241, 1.8444 },
  { 381.490, 1.8920 },
  { 413.281, 1.8570 },
  { 450.852, 1.7933 },
  { 495.937, 1.6936 },
  { 551.041, 1.4173 },
  { 619.921, 0.8199 },
  { 708.481, 0.4391 },
  { 826.561, 0.3347 } } };

Spectrum::sampled gold_k { {
  { 354.241, 2.0676 },
  { 381.490, 2.0938 },
  { 413.281, 2.1072 },
  { 450.852, 2.1932 },
  { 495.937, 2.2562 },
  { 551.041, 2.3358 },
  { 619.921, 2.7124 },
  { 708.481, 3.6965 },
  { 826.561, 4.8406 } } };

namespace Scene {

std::vector<Light::ptr> lights {
  new Light::environment { new Image::pfm("objs/envmap.pfm"), 0.4, 3.8 },
};

std::vector<Object::ptr> objects;

}

namespace Camera {

Camera::ptr camera = new simple_lens {
  vec { 2, 1.5, -8. },
  vec { 0., 0., 0. },
  1.,
  0.05 };

}

int main() {
  Material::ptr m = new Material::reflective { &gold_n, &gold_k };
  Object::ptr o1 = NULL, o2 = NULL;
  double gr = 0.5 * (1. + sqrt(5.));
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 4; ++j) {
      Vector::vec v;
      v[i] = 0.;
      v[(i + 1) % 3] = j & 1 ? -1. : 1.;
      v[(i + 2) % 3] = j & 2 ? -gr : gr;
      v = normalize(v);
      Object::ptr oo = new Object::simple {
        new Solid::plane { v, -1. },
        m };
      if (o1) o1 = new Object::intersection { o1, oo };
      else o1 = oo;
      oo = new Object::simple {
        new Solid::sphere { v, 0.4 },
        m };
      if (o2) o2 = new Object::union_ { o2, oo };
      else o2 = oo;
    }
  }
  o1 = new Object::difference {
    new Object::difference { o1, o2 },
    new Object::transformed {
      o1,
      new Transform::transform(Transform::scale(0.9)) } };
  Scene::objects.push_back(o1);
  Solver::prepare();
  integrator worker(400, 400);
  worker.tiled();
  worker.img.save("foo.ppm");
  Debug::dump();
  return 0;
}
