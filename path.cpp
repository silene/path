#include <algorithm>
#include <atomic>
#include <cassert>
#include <functional>
#include <iostream>
#include <random>
#include <syncstream>
#include <thread>
#include <vector>

#include "base.hpp"
#include "color.hpp"
#include "debug.hpp"
#include "geometry.hpp"
#include "image.hpp"
#include "light.hpp"
#include "linalg.hpp"
#include "material.hpp"
#include "path.hpp"
#include "sampler.hpp"

void spawn(std::function<void(int)> const &f, int n) {
  std::atomic<int> idx = n - 1;
  auto worker = [&]() {
    std::mt19937_64 gen;
    Debug::debug d;
    rng = &gen;
    dbg = &d;
    for (;;) {
      int i = idx.fetch_sub(1);
      if (i < 0) break;
      std::osyncstream(std::cout) << ((n - 1 - i) * 100 / n) << "%\r" << std::flush;
      d = { 0, 0, 0, 0, 0 };
      f(i);
      Debug::merge(d);
    }
  };
  int c = std::thread::hardware_concurrency();
  if (c == 0) worker();
  else {
    std::vector<std::thread> threads;
    for (int i = 0; i < c; ++i) { threads.emplace_back(worker); }
    for (auto &t: threads) { t.join(); };
  }
}

using Vector::vec;
using Spectrum::sampled_wl;
using Spectrum::sampled_spectrum;

struct path_point {
  Material::interaction pt;
  vec inc;
  double pdf;
  bool already_illuminated;
};

namespace Light {

struct light_sampler {
  biased<std::pair<Light::ptr, Light::ray>> sample(Material::interaction const &from, point2 const &);
  double pdf(Light::ptr l, Material::interaction const &from, vec const &dir);
};

biased<std::pair<Light::ptr, Light::ray>> light_sampler::sample(Material::interaction const &from, point2 const &urv) {
  int nbl = Scene::lights.size();
  if (nbl == 0) return { { NULL, {} }, 0. };
  double urv0 = urv[0] * nbl;
  int n = std::min<int>(urv0, nbl - 1);
  Light::ptr l = Scene::lights[n];
  auto [r, pdf] = l->sample(from.pos, from.normal, { urv0 - n, urv[1] });
  pdf /= nbl;
  return { { l, r }, pdf };
}

double light_sampler::pdf(Light::ptr l, Material::interaction const &from, vec const &dir) {
  assert(!Scene::lights.empty());
  double p = l->pdf(from.pos, from.normal, dir);
  return p / Scene::lights.size();
}

light_sampler lights;

}

namespace Solver {

std::vector<Light::ptr> surrounding_lights;

void prepare_lights() {
  for (Light::ptr p: Scene::lights) {
    if (p->surrounding) surrounding_lights.push_back(p);
    Light::spherical const *l = dynamic_cast<Light::spherical const *>(p);
    if (!l) continue;
    Scene::objects.push_back({ l->sph, new Material::emissive(l), NULL });
  }
  // Uniform lights are better left out of sampling.
  Scene::lights.erase(
    std::partition(Scene::lights.begin(), Scene::lights.end(),
      [](Light::ptr p) { return p->samplable; }),
    Scene::lights.end());
}

void prepare() {
  prepare_lights();
  Geometry::prepare_bounds();
  //print_splits(Solver::splits.size() - 1, 0);
}

double mis_weight(double x, double y) {
  return x / (x + y);
}

sampled_spectrum handle_light(sampled_wl const &wl, path_point const &pt, Light::ptr l) {
  if (!pt.already_illuminated || !l->samplable)
    return l->get_sp(pt.pt.pos, pt.inc, wl);
  if (Settings::shadows != Settings::Weighted || !l->has_pdf)
    return { 0. };
  sampled_spectrum sp = l->get_sp(pt.pt.pos, pt.inc, wl);
  if (sp.zero()) return sp;
  double l_pdf = Light::lights.pdf(l, pt.pt, pt.inc);
  double w = mis_weight(pt.pdf, l_pdf);
  return w * sp;
}

sampled_spectrum path(vec const &pos, vec const &dir, sampled_wl const &wl) {
  ++dbg->samples;
  sampled_spectrum color(0.), fact(1.);
  bool all_specular = true;
  std::uniform_real_distribution dis(0., 1.);
  path_point prev { { pos }, dir, 0., false };
  for (int step = 0; step < Settings::max_steps; ++step) {
    ++dbg->rays;
    Geometry::full_contact co = Geometry::find_contact(prev.pt.pos, prev.inc, INFINITY);
    if (!co.obj) {
      for (Light::ptr l: surrounding_lights) {
        color += fact * handle_light(wl, prev, l);
      }
      break;
    };
    object const &obj = *co.obj;
    //if (step == 0) { color += sampled_spectrum(1.); break; }
    /*
    double attn = log(dis(*rng)) / -0.01;
    if (attn < co.dist) {
      pos += attn * dir;
      dir = half_random(dir);
      continue;
    }
    */
    path_point curr {
      { prev.pt.pos + co.dist * prev.inc,
        obj.solid->snormal(co.co),
        -prev.inc },
      vec(), 0., false };
    if (obj.transf)
      curr.pt.normal = obj.transf->of_relative_d(curr.pt.normal);
    curr.pt.uv = obj.solid->uv(co.co);
    Material::ptr mat = obj.material;
    if (mat->kind != Material::Transmitive && (curr.pt.out | curr.pt.normal) < 1e-10) break;
    if (mat->kind == Material::Emissive) {
      Material::emissive const *me = dynamic_cast<Material::emissive const *>(mat);
      assert(me);
      color += fact * handle_light(wl, prev, me->light);
      break;
    }
    if (!all_specular && Settings::regularize)
      mat = mat->regularize();
    auto [r, pdf] = mat->sample(curr.pt, wl, { dis(*rng), dis(*rng) });
    if (!pdf) break;
    curr.inc = r.dir;
    curr.pdf = pdf;
    curr.pt.pos += std::copysign(1e-6, (curr.inc | curr.pt.normal)) * curr.pt.normal;
    if (r.specular == Material::Diffuse)
      r.sp *= (curr.inc | curr.pt.normal);
    if (Settings::shadows == Settings::None || r.specular == Material::Specular || !mat->has_bxdf) {
      no_illumination:
      (void)0;
    } else {
      // If the ray is semi-specular, the diffuse component of the
      // material is unrelated to the current ray, so perform a
      // partial illumination now (wrt the bxdf) and a full lighting
      // next (wrt the ray).
      curr.already_illuminated = r.specular != Material::SemiSpecular;
      auto [lr, pdf] = Light::lights.sample(curr.pt, { dis(*rng), dis(*rng) });
      auto &[l, r] = lr;
      if ((r.dir | curr.pt.normal) <= 1e-10 || !pdf)
        goto no_illumination;
      assert(l->samplable);
      sampled_spectrum sp = l->get_sp(curr.pt.pos, r.dir, wl);
      if (sp.zero()) goto no_illumination;
      ++dbg->irays;
      Geometry::full_contact co = Geometry::find_contact(curr.pt.pos, r.dir, r.dist);
      if (co.obj && co.dist < r.dist) {
        Material::ptr mo = co.obj->material;
        if (mo->kind != Material::Emissive) goto no_illumination;
        Material::emissive const *me = dynamic_cast<Material::emissive const *>(mo);
        if (me->light != l) goto no_illumination;
      }
      double w = 1.;
      // In case of "plain" shadowing, any partial illumination is
      // fully processed now and ignored during next iteration.
      // Same thing for lights without a pdf.
      if (Settings::shadows == Settings::Weighted && l->has_pdf) {
        assert(mat->has_pdf);
        w = mis_weight(pdf, mat->pdf(curr.pt, r.dir));
      }
      sampled_spectrum isp = (r.dir | curr.pt.normal) * mat->bxdf(curr.pt, r.dir, wl);
      color += (w / pdf) * fact * sp * isp;
    }
    fact = (1 / pdf) * fact * r.sp;
    prev = curr;
    prev.inc = r.dir;
    all_specular &= r.specular != Material::Diffuse;
    if (mat != obj.material) delete mat;
    if (step < Settings::min_steps) continue;
    double mag = *std::max_element(fact.begin(), fact.end());
    assert(mag >= 0);
    if (mag >= 1) continue;
    if (mag <= dis(*rng)) break;
    fact = (1 / mag) * fact;
  }
  return color;
}

}

struct stats {
  static constexpr int nb = 4;
  std::array<double, nb> buckets;
  std::array<int, nb> sizes;
  int sn;
  stats();
  stats &operator+=(double v);
  double error() const;
};

stats::stats()
  : sn(0)
{
  buckets.fill(0.);
  sizes.fill(0);
}


stats &stats::operator+=(double v) {
  buckets[sn % nb] += v;
  ++sizes[sn % nb];
  ++sn;
  return *this;
}

double stats::error() const {
  if (sizes[nb - 1] == 0) return false;
  double m = 0., v = 0.;
  for (int i = 0; i < nb; ++i) {
    double w = nb * buckets[i] / sn;
    w = exp(1./2.2 * log(w));
    w = w / (1. + w);
    m += w;
    v += w * w;
  }
  m /= nb;
  v = v / nb - m * m;
  // Student's law for nb = 4: In 90% of the cases,
  // t is an upper bound on the absolute error.
  double t = 2.353 * sqrt(v / (nb - 1));
  //std::cerr << sn << ' ' << m << ' ' << v << ' ' << t << '\n';
  return t;
}

integrator::integrator(int w, int h)
  : img(w, h) {}

void integrator::pixel(int x, int y) {
  int cs = sqrt(Settings::min_samples);
  if (cs * cs < Settings::min_samples) ++cs;
  Sampler::discrete_uniform cells(cs * cs);
  stats st;
  std::uniform_real_distribution dis(0., 1.);
  Sampler::icosh2 wls(538, 0.0072, Spectrum::min_wl, Spectrum::max_wl);
  int wh = std::max(img.width, img.height);
  vec color { 0., 0., 0. };
  for (int j = 0; j < Settings::max_samples; ++j) {
    int i = cells.sample(), ix = i / cs, iy = i % cs;
    double dx = (ix + dis(*rng)) / cs;
    double dy = (iy + dis(*rng)) / cs;
    double rx = (x + dx - img.width * 0.5) / wh;
    double ry = - (y + dy - img.height * 0.5) / wh;
    //double t = dis(*rng);
    //sampled_wl wl { (1 - t) * Spectrum::min_wl + t * Spectrum::max_wl };
    std::array<biased<double>, Spectrum::nb_s> wlp;
    double urv = dis(*rng);
    for (int k = 0; k < Spectrum::nb_s; ++k) {
      wlp[k] = wls.sample(urv);
      urv += 1. / Spectrum::nb_s;
      if (urv >= 1.) urv -= 1.;
    }
    sampled_wl wl { wlp };
    auto [camp, camd] = Camera::camera->get(rx, ry, { dis (*rng), dis(*rng) });
    sampled_spectrum s = Solver::path(camp, camd, wl);
    vec c { 0., 0., 0. };
    for (int i = 0; i < Spectrum::nb_s; ++i) {
      c += s[i] / wl.pdf[i] * Color::toXYZ(wl.lambda[i]);
    }
    c *= 1. / (Spectrum::nb_s * Spectrum::sumY);
    color += c;
    st += c[1];
    if (j + 1 < Settings::min_samples) continue;
    if (st.error() <= Settings::variance) break;
  };
  color = (1. / st.sn) * (Color::XYZtoRGB * color);
  img.write(x, y, color);
  //int n = st.sn * (765. / Settings::max_samples);
  //img.write(x, y, n >= 255 ? 255 : n, n >= 510 ? 255 : (n >= 256 ? n - 255 : 0), n >= 765 ? 255 : (n >= 511 ? n - 510 : 0));
}

void integrator::tiled() {
  int w = img.width, h = img.height;
  Debug::pixels += w * h;
  int b = 8;
  int bw = (w + b - 1) / b, bh = (h + b - 1) / b;
  auto block = [=, this](int n) {
    int u = (n % bw) * b, v = (n / bw) * b;
    for (int y = v; y < v + b && y < h; ++y) {
      for (int x = u; x < u + b && x < w; ++x) {
        pixel(x, y);
      }
    }
  };
  spawn(block, bw * bh);
}
