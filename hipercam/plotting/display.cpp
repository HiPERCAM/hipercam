// Fast conversions for displaying images in plot windows
// (hipercam.plotting.scaling and hipercam.plotting.qt.fastitems).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <stdexcept>
#include <thread>
#include <vector>

namespace py = pybind11;

namespace {

using ImageF = py::array_t<float, py::array::c_style | py::array::forcecast>;
using ImageU8 = py::array_t<std::uint8_t, py::array::c_style>;
using ImageU32 = py::array_t<std::uint32_t, py::array::c_style>;
using LutU32 = py::array_t<std::uint32_t, py::array::c_style | py::array::forcecast>;

// Colour table index of a value: lo -> 0, lo + 255/scale -> 255, clipped.
// Written so that NaN gives 255 (comparisons with NaN are false).
inline std::uint8_t level(float x, float lo, float scale) {
  float v = (x - lo) * scale;
  v = v < 255.0f ? v : 255.0f;
  v = v > 0.0f ? v : 0.0f;
  return static_cast<std::uint8_t>(v);
}

// Calls rows(j0, j1) over [0, nrows), split over threads if there are
// enough pixels (npix) to make that worthwhile. Call without the GIL.
template <typename F>
void run_rows(std::size_t nrows, std::size_t npix, F rows) {
  // about 256k pixels per thread at least: below that, starting threads
  // costs more than it saves
  std::size_t nthreads = std::max<std::size_t>(1, std::thread::hardware_concurrency());
  nthreads = std::min(nthreads, std::max<std::size_t>(1, npix / (1u << 18)));
  nthreads = std::min(nthreads, std::max<std::size_t>(1, nrows));

  if (nthreads == 1) {
    rows(0, nrows);
    return;
  }
  std::vector<std::thread> threads;
  threads.reserve(nthreads);
  const std::size_t chunk = (nrows + nthreads - 1) / nthreads;
  for (std::size_t t = 0; t < nthreads; ++t) {
    const std::size_t j0 = t * chunk;
    const std::size_t j1 = std::min(nrows, j0 + chunk);
    if (j0 >= j1) {
      break;
    }
    threads.emplace_back(rows, j0, j1);
  }
  for (auto &thread : threads) {
    thread.join();
  }
}

void check_strides(std::size_t sy, std::size_t sx) {
  if (sy < 1 || sx < 1) {
    throw std::runtime_error("strides must be >= 1");
  }
}

void check_lut(const LutU32 &lut) {
  if (lut.ndim() != 1 || lut.shape(0) != 256) {
    throw std::runtime_error("lut must have 256 entries");
  }
}

// Checks that 'out' has the shape of every sy-th row and sx-th column of a
// (ny, nx) image.
void check_sampled(std::size_t ny, std::size_t nx, std::size_t sy,
                   std::size_t sx, const ImageU32 &out) {
  if (out.ndim() != 2) {
    throw std::runtime_error("out must be 2-dimensional");
  }
  if (static_cast<std::size_t>(out.shape(0)) != (ny + sy - 1) / sy ||
      static_cast<std::size_t>(out.shape(1)) != (nx + sx - 1) / sx) {
    throw std::runtime_error("out has the wrong shape");
  }
}

// Samples every sy-th row and sx-th column of a float image and converts it
// to ARGB32 pixels through a 256-entry colour table 'lut': lo -> lut[0],
// lo + 255/scale -> lut[255]. 'out' must be a C-contiguous uint32 array of
// shape (ceil(ny/sy), ceil(nx/sx)). Runs without the GIL, split over threads
// for large images.
void to_argb(const ImageF &img, std::size_t sy, std::size_t sx, float lo,
             float scale, const LutU32 &lut, ImageU32 &out) {
  if (img.ndim() != 2) {
    throw std::runtime_error("img must be 2-dimensional");
  }
  check_lut(lut);
  check_strides(sy, sx);
  const std::size_t nx = static_cast<std::size_t>(img.shape(1));
  check_sampled(static_cast<std::size_t>(img.shape(0)), nx, sy, sx, out);

  const float *src = img.data();
  const std::uint32_t *table = lut.data();
  std::uint32_t *dst = out.mutable_data();
  const std::size_t ny_out = static_cast<std::size_t>(out.shape(0));
  const std::size_t nx_out = static_cast<std::size_t>(out.shape(1));

  py::gil_scoped_release release;
  run_rows(ny_out, ny_out * nx_out, [=](std::size_t j0, std::size_t j1) {
    for (std::size_t j = j0; j < j1; ++j) {
      const float *row = src + j * sy * nx;
      std::uint32_t *o = dst + j * nx_out;
      for (std::size_t i = 0; i < nx_out; ++i) {
        o[i] = table[level(row[i * sx], lo, scale)];
      }
    }
  });
}

// Converts a float image to colour table indices (uint8, same shape):
// lo -> 0, lo + 255/scale -> 255, clipped, NaN -> 255. These are exactly
// the entries that to_argb would look up, so levels_to_argb on the result
// gives the same pixels as to_argb on the image, from a quarter of the
// data. Runs without the GIL, split over threads for large images.
ImageU8 to_levels(const ImageF &img, float lo, float scale) {
  if (img.ndim() != 2) {
    throw std::runtime_error("img must be 2-dimensional");
  }
  const std::size_t ny = static_cast<std::size_t>(img.shape(0));
  const std::size_t nx = static_cast<std::size_t>(img.shape(1));
  ImageU8 out(std::vector<py::ssize_t>{static_cast<py::ssize_t>(ny),
                                       static_cast<py::ssize_t>(nx)});

  const float *src = img.data();
  std::uint8_t *dst = out.mutable_data();

  py::gil_scoped_release release;
  run_rows(ny, ny * nx, [=](std::size_t j0, std::size_t j1) {
    const float *s = src + j0 * nx;
    std::uint8_t *o = dst + j0 * nx;
    for (std::size_t k = 0, n = (j1 - j0) * nx; k < n; ++k) {
      o[k] = level(s[k], lo, scale);
    }
  });
  return out;
}

// As to_argb, but for an image of colour table indices from to_levels.
void levels_to_argb(const ImageU8 &img, std::size_t sy, std::size_t sx,
                    const LutU32 &lut, ImageU32 &out) {
  if (img.ndim() != 2) {
    throw std::runtime_error("img must be 2-dimensional");
  }
  check_lut(lut);
  check_strides(sy, sx);
  const std::size_t nx = static_cast<std::size_t>(img.shape(1));
  check_sampled(static_cast<std::size_t>(img.shape(0)), nx, sy, sx, out);

  const std::uint8_t *src = img.data();
  const std::uint32_t *table = lut.data();
  std::uint32_t *dst = out.mutable_data();
  const std::size_t ny_out = static_cast<std::size_t>(out.shape(0));
  const std::size_t nx_out = static_cast<std::size_t>(out.shape(1));

  py::gil_scoped_release release;
  run_rows(ny_out, ny_out * nx_out, [=](std::size_t j0, std::size_t j1) {
    for (std::size_t j = j0; j < j1; ++j) {
      const std::uint8_t *row = src + j * sy * nx;
      std::uint32_t *o = dst + j * nx_out;
      for (std::size_t i = 0; i < nx_out; ++i) {
        o[i] = table[row[i * sx]];
      }
    }
  });
}

} // namespace

PYBIND11_MODULE(_display_cpp, m) {
  m.doc() = "Fast conversions for displaying images (hipercam.plotting)";
  m.def("to_argb", &to_argb, py::arg("img"), py::arg("sy"), py::arg("sx"),
        py::arg("lo"), py::arg("scale"), py::arg("lut"),
        py::arg("out").noconvert());
  m.def("to_levels", &to_levels, py::arg("img"), py::arg("lo"),
        py::arg("scale"));
  m.def("levels_to_argb", &levels_to_argb, py::arg("img").noconvert(),
        py::arg("sy"), py::arg("sx"), py::arg("lut"),
        py::arg("out").noconvert());
}
