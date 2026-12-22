#include <algorithm>
#include <cassert>
#include <iostream>

#include "color.hpp"
#include "image.hpp"

using vec = Vector::vec;
using mat = Matrix::mat;

Spectrum::full_spectrum blackbody(int temp) {
  Spectrum::blackbody bb(1, temp);
  using namespace Spectrum;
  full_spectrum sp;
  for (int i = 0; i < nb_wl; ++i) {
    double t = (double)i / nb_wl;
    sp[i] = bb.aux((1 - t) * min_wl + t * max_wl) * bb.strength;
  }
  return sp;
}

int main() {
  int const w = 400, s = 15, g = 20;
  Spectrum::full_spectrum white = blackbody(6500);
  Image::buffer img(w, w);
  for (int y = 0; y < w; ++y) {
    for (int x = 0; x <= y; ++x) {
      double yy = w - y;
      double xx = x / yy;
      double zz = (y - x) / yy;
      vec c { xx, 1., zz };
      c = Color::XYZtoRGB * c;
      c = 1. / std::max({ c[0], c[1], c[2] }) * c;
      if (c[0] < 0 || c[1] < 0 || c[2] < 0) continue;
      img.write(x, y, vec { c[0], c[1], c[2] });
    }
  }
  std::array<vec, s> xyz;
  for (int i = 0; i < s; ++i) {
    Spectrum::full_spectrum sp;
    for (int j = 0; j < Spectrum::nb_wl; ++j) {
      int k = j * s / Spectrum::nb_wl;
      sp[j] = (k == i) ? white[j] : 0.;
    }
    xyz[i] = Spectrum::toXYZ(sp);
  }
  std::array<int, g * g> palette;
  std::array<double, g * g> scores;
  palette.fill(0);
  scores.fill(0.);
  for (int i = 1; i < (1 << (2 * s)); ++i) {
    vec c { 0., 0., 0. };
    for (int j = 0; j < s; ++j) {
      c += (3 & (i >> (2 * j))) * xyz[j];
    }
    double cc = g / (c[0] + c[1] + c[2]);
    double xx = c[0] * cc, yy = c[1] * cc;
    int x = xx, y = yy;
    assert(0 <= x && x < g && 0 <= y && y < g);
    double ni = - sqrt((x + 0.5 - xx) * (x + 0.5 - xx) + (y + 0.5 - yy) * (y + 0.5 - yy));
    for (int j = 0; j < s; ++j) {
      int vi = 3 & (i >> (2 * j));
      ni += vi * xyz[j][1];
    }
    if (ni <= scores[y * g + x]) continue;
    palette[y * g + x] = i;
    scores[y * g + x] = ni;
  }
  std::cout << "int palette[" << g << "][" << g << "] = {\n" << std::showbase << std::hex;
  for (int y = g - 1; y >= 0; --y) {
    std::cout << "  { ";
    for (int x = 0; x < g; ++x) {
      int i = palette[y * g + x];
      std::cout << i << ", ";
      if (i == 0) continue;
      Spectrum::full_spectrum sp;
      for (int j = 0; j < Spectrum::nb_wl; ++j) {
        int k = j * s / Spectrum::nb_wl;
        sp[j] = white[j] / 3 * (3 & (i >> (2 * k)));
      }
      vec c = Color::XYZtoRGB * Spectrum::toXYZ(sp);
      c = 1. / std::max({ c[0], c[1], c[2] }) * c;
      for (int yy = 0; yy < 10; ++yy) {
        for (int xx = 0; xx < 10; ++xx) {
          img.write(w/2 + x * 10 + xx, (g - 1 - y) * 10 + yy, c);
        }
      }
    }
    std::cout << "},\n";
  }
  std::cout << "};\n";
  vec wc = { 1., 1., 1. };
  for (int i = 0; i < g * 10; ++i) {
    img.write(w/2, i, wc);
    img.write(w/2 + g / 2 * 10, i, wc);
    img.write(w/2 + g * 10 - 1, i, wc);
    img.write(w/2 + i, 0, wc);
    img.write(w/2 + i, g * 5, wc);
    img.write(w/2 + i, g * 10, wc);
  }
  img.save("palette.ppm");
  return 0;
}
