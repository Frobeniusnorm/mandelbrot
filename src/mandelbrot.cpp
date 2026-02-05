#include "mandelbrot.hpp"
#include "texture.hpp"

static volatile bool terminate_threads = false;

void CpuRenderer::render_func(int thread, CpuRenderer *rend) {
  using namespace std;
  while (true) {
    rend->barrier.arrive_and_wait();
    if (terminate_threads)
      break;
    const int n_threads = rend->threads.size();
    const int width = rend->width;
    const int height = rend->height;
    const int part = 1 + (height - 1) / n_threads;
    const complex<double> start = rend->domain_start;
    const complex<double> size = rend->domain_end - start;
    const size_t max_iter = rend->max_iterations;
    const auto color_palette = rend->color_palette;
    for (int y = thread * part; y < min((thread + 1) * part, height); y++) {
      for (int x = 0; x < width; x++) {
        complex<double> c = rend->domain_start +
                            complex<double>{(x / (double)width) * size.real(),
                                            (y / (double)height) * size.imag()};
        int iteration = 0;
        complex<double> z{0, 0};
        while (iteration < max_iter && norm(z) <= (1 << 6)) {
          z = z * z + c;
          iteration++;
        }
        if (iteration < max_iter) {
          double log_zn = log(z.real() * z.real() + z.imag() * z.imag()) / 2;
          double nu = log(log_zn / log(2)) / log(2);
          double interpolation = (rend->color_palette.size() - 1) *
                                 ((iteration + 1 - nu) / max_iter);
          int ci1 = (int)interpolation;
          int ci2 = (int)ceil(interpolation);
          double inter = interpolation - ci1;
          auto [r1, g1, b1] = rend->color_palette[ci1];
          auto [r2, g2, b2] = rend->color_palette[ci2];
          rend->data[y * width * 3 + x * 3] = r1 + (r2 - r1) * inter;
          rend->data[y * width * 3 + x * 3 + 1] = g1 + (g2 - g1) * inter;
          rend->data[y * width * 3 + x * 3 + 2] = b1 + (b2 - b1) * inter;
        } else {
          rend->data[y * width * 3 + x * 3] = 0;
          rend->data[y * width * 3 + x * 3 + 1] = 0;
          rend->data[y * width * 3 + x * 3 + 2] = 0;
        }
      }
    }
    rend->barrier.arrive_and_wait();
  }
}

void CpuRenderer::render() {
  barrier.arrive_and_wait();
  barrier.arrive_and_wait();
  Texture::reload_binary(tex, data.data(), width, height, 3);
}

CpuRenderer::~CpuRenderer() {
  terminate_threads = true;
  barrier.arrive_and_wait();
  for (std::thread& t : threads) {
    t.join();
  }
}
