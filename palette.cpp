#include <algorithm>
#include <cassert>
#include <iostream>

#include "color.hpp"
#include "image.hpp"

using vec = Vector::vec;
using mat = Matrix::mat;

using Spectrum::min_wl, Spectrum::max_wl;

constexpr int nb_wl = max_wl - min_wl;
using full_spectrum = std::array<vec, nb_wl>;

full_spectrum blackbody(int temp) {
  Spectrum::blackbody bb(1, temp);
  full_spectrum sp;
  for (int i = 0; i < nb_wl; ++i) {
    double wl = min_wl + i + 0.5;
    sp[i] = bb.aux(wl) * bb.strength * Color::toXYZ(wl);
  }
  return sp;
}

int main() {
  int const w = 400, s = 15, g = 20;
  full_spectrum white = blackbody(6500);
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
      img.write(x, y, c);
    }
  }
  std::array<vec, s> xyz;
  for (int i = 0; i < s; ++i) {
    vec c { 0., 0., 0. };
    for (int j = 0; j < nb_wl; ++j) {
      int k = j * s / nb_wl;
      if (k == i) c += white[j];
    }
    xyz[i] = (1. / Spectrum::sumY) * c;
  }
  std::array<int, g * g> palette;
  std::array<double, g * g> scores;
  palette.fill(0);
  scores.fill(-INFINITY);
  for (int i = 1; i < (1 << (2 * s)); ++i) {
    vec c { 0., 0., 0. };
    for (int j = 0; j < s; ++j) {
      c += (3 & (i >> (2 * j))) * xyz[j];
    }
    double cc = g / (c[0] + c[1] + c[2]);
    double xx = c[0] * cc, yy = c[1] * cc;
    int x = xx, y = yy;
    assert(0 <= x && x < g && 0 <= y && y < g);
    double ns = 0.;
    for (int j = 0; j < s; ++j) {
      int v = 3 & (i >> (2 * j));
      ns += v * (1. / 3) * xyz[j][1];
    }
    for (int dy = -1; dy <= 1; ++dy) {
      for (int dx = -1; dx <= 1; ++dx) {
        int nx = x + dx, ny = y + dy;
        if (!(0 <= nx && nx < g && 0 <= ny && ny < g)) continue;
        double nd = sqrt((nx + 0.5 - xx) * (nx + 0.5 - xx) + (ny + 0.5 - yy) * (ny + 0.5 - yy));
        int j = ny * g + nx;
        if (ns - nd <= scores[j]) continue;
        palette[j] = i;
        scores[j] = ns - nd;
      }
    }
  }
  std::cout << "int palette[" << g << "][" << g << "] = {\n" << std::showbase << std::hex;
  for (int y = g - 1; y >= 0; --y) {
    std::cout << "  { ";
    for (int x = 0; x < g; ++x) {
      int i = palette[y * g + x];
      std::cout << i << ", ";
      if (i == 0) continue;
      vec c { 0., 0., 0. };
      for (int j = 0; j < nb_wl; ++j) {
        int k = j * s / nb_wl;
        c += ((3 & (i >> (2 * k))) / 3.) * white[j];
      }
      c = Color::XYZtoRGB * c;
      c = 1. / std::max({ c[0], c[1], c[2] }) * c;
      bool bad = scores[y * g + x] <= 0.;
      for (int yy = 0; yy < 10; ++yy) {
        for (int xx = 0; xx < 10; ++xx) {
          double f = bad && ((xx ^ yy) & 1) ? 0. : 1.;
          img.write(w/2 + x * 10 + xx, (g - 1 - y) * 10 + yy, f * c);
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
