// Fast conversions for displaying images in plot windows
// (hipercam.plotting.qt.fastitems).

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
using ImageU32 = py::array_t<std::uint32_t, py::array::c_style>;
using LutU32 = py::array_t<std::uint32_t, py::array::c_style | py::array::forcecast>;

// Converts rows [j0, j1) of the output.
void argb_rows(const float *src, std::size_t src_nx, std::size_t sy,
               std::size_t sx, float lo, float scale, const std::uint32_t *lut,
               std::uint32_t *dst, std::size_t nx, std::size_t j0,
               std::size_t j1) {
  for (std::size_t j = j0; j < j1; ++j) {
    const float *row = src + j * sy * src_nx;
    std::uint32_t *out = dst + j * nx;
    for (std::size_t i = 0; i < nx; ++i) {
      float v = (row[i * sx] - lo) * scale;
      // written so that NaN gives 255 (comparisons with NaN are false)
      v = v < 255.0f ? v : 255.0f;
      v = v > 0.0f ? v : 0.0f;
      out[i] = lut[static_cast<std::uint32_t>(v)];
    }
  }
}

// Samples every sy-th row and sx-th column of a float image and converts it
// to ARGB32 pixels through a 256-entry colour table 'lut': lo -> lut[0],
// lo + 255/scale -> lut[255]. 'out' must be a C-contiguous uint32 array of
// shape (ceil(ny/sy), ceil(nx/sx)). Runs without the GIL, split over threads
// for large images.
void to_argb(const ImageF &img, std::size_t sy, std::size_t sx, float lo,
             float scale, const LutU32 &lut, ImageU32 &out) {
  if (img.ndim() != 2 || out.ndim() != 2) {
    throw std::runtime_error("img and out must be 2-dimensional");
  }
  if (lut.ndim() != 1 || lut.shape(0) != 256) {
    throw std::runtime_error("lut must have 256 entries");
  }
  if (sy < 1 || sx < 1) {
    throw std::runtime_error("strides must be >= 1");
  }
  const std::size_t ny = static_cast<std::size_t>(img.shape(0));
  const std::size_t nx = static_cast<std::size_t>(img.shape(1));
  const std::size_t ny_out = static_cast<std::size_t>(out.shape(0));
  const std::size_t nx_out = static_cast<std::size_t>(out.shape(1));
  if (ny_out != (ny + sy - 1) / sy || nx_out != (nx + sx - 1) / sx) {
    throw std::runtime_error("out has the wrong shape");
  }

  const float *src = img.data();
  const std::uint32_t *table = lut.data();
  std::uint32_t *dst = out.mutable_data();

  py::gil_scoped_release release;

  // about 256k output pixels per thread at least: below that, starting
  // threads costs more than it saves
  const std::size_t npix = ny_out * nx_out;
  std::size_t nthreads = std::max<std::size_t>(1, std::thread::hardware_concurrency());
  nthreads = std::min(nthreads, std::max<std::size_t>(1, npix / (1u << 18)));
  nthreads = std::min(nthreads, std::max<std::size_t>(1, ny_out));

  if (nthreads == 1) {
    argb_rows(src, nx, sy, sx, lo, scale, table, dst, nx_out, 0, ny_out);
    return;
  }
  std::vector<std::thread> threads;
  threads.reserve(nthreads);
  const std::size_t chunk = (ny_out + nthreads - 1) / nthreads;
  for (std::size_t t = 0; t < nthreads; ++t) {
    const std::size_t j0 = t * chunk;
    const std::size_t j1 = std::min(ny_out, j0 + chunk);
    if (j0 >= j1) {
      break;
    }
    threads.emplace_back(argb_rows, src, nx, sy, sx, lo, scale, table, dst, nx_out,
                         j0, j1);
  }
  for (auto &thread : threads) {
    thread.join();
  }
}

} // namespace

PYBIND11_MODULE(_display_cpp, m) {
  m.doc() = "Fast conversions for displaying images (hipercam.plotting)";
  m.def("to_argb", &to_argb, py::arg("img"), py::arg("sy"), py::arg("sx"),
        py::arg("lo"), py::arg("scale"), py::arg("lut"),
        py::arg("out").noconvert());
}
