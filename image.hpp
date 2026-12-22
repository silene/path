#ifndef IMAGE_HPP
#define IMAGE_HPP

#include <string>
#include <vector>

#include "linalg.hpp"

namespace Image {

enum wrap { CLAMP, WRAP };

struct base {
  int width, height;
  bool inv_y, rgb;
  wrap wrap_mode;
  base(bool y, bool r, wrap w)
    : width(0), height(0), inv_y(y), rgb(r), wrap_mode(w) {}
  Vector::vec read(int x, int y) const;
  virtual Vector::vec do_read(int x, int y) const = 0;
  ~base() = default;
};

struct ppm: base {
  std::string data;
  ppm(char const *name, wrap = CLAMP);
  Vector::vec do_read(int x, int y) const;
};

struct plain: base {
  std::vector<float> data;
  plain(bool y, wrap w)
    : base(y, false, w) {}
  Vector::vec do_read(int x, int y) const;
};

struct pfm: plain {
  pfm(char const *name, wrap = CLAMP);
};

struct buffer {
  int width, height;
  std::vector<float> data;
  buffer(int w, int h)
    : width(w), height(h), data(w * h * 3, 0.f) {}
  void save(char const *) const;
  void write(int x, int y, Vector::vec const &c);
};

using ptr = Image::base const *;

}

#endif
