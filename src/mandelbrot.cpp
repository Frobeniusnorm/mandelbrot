#include "mandelbrot.hpp"
#include "display.hpp"
#include "texture.hpp"
#include <chrono>
#include <thread>

static volatile bool terminate_threads = false;
static volatile bool just_compute = false;
static volatile std::atomic<int> num_fleeting = 0;
static volatile std::atomic<int> num_calculating = 0;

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
    if (just_compute) {
      for (int y = thread * part; y < min((thread + 1) * part, height); y++) {
        for (int x = 0; x < width; x++) {
          complex<double> c =
              rend->domain_start +
              complex<double>{(x / (double)width) * size.real(),
                              (y / (double)height) * size.imag()};
          int iteration = 0;
          complex<double> z{0, 0};
          while (iteration < max_iter && norm(z) <= (1 << 6)) {
            z = z * z + c;
            iteration++;
          }
          if (iteration >= max_iter) {
            num_fleeting++;
          }
        }
      }
    } else {
      for (int y = thread * part; y < min((thread + 1) * part, height); y++) {
        for (int x = 0; x < width; x++) {
          complex<double> c =
              rend->domain_start +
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
            double interpolation =
                (color_palette.size() - 1) * ((iteration + 1 - nu) / max_iter);
            int ci1 = (int)interpolation;
            int ci2 = (int)ceil(interpolation);
            double inter = interpolation - ci1;
            auto [r1, g1, b1] = color_palette[ci1];
            auto [r2, g2, b2] = color_palette[ci2];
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
    }
    num_calculating--;
    rend->barrier.arrive_and_wait();
  }
}

void CpuRenderer::render() {
  using namespace std::chrono_literals;
  if (needs_rerender || just_compute) {
    num_fleeting = 0;
    num_calculating = threads.size();
    barrier.arrive_and_wait();
    while (num_calculating > 0) {
      std::this_thread::sleep_for(1ms);
      glfwPollEvents();
    }
    barrier.arrive_and_wait();
    if (!just_compute)
      Texture::reload_binary(tex, data.data(), width, height, 3);
    needs_rerender = false;
  }
}

void CpuRenderer::determine_max_iterations() {
  just_compute = true;
  render();
  int last_max = max_iterations;
  int last_fleeting = num_fleeting;
  int search_size = 1000;
  while (search_size > 50) {
    printf("current fleeting: %d", last_fleeting);
    // next search point
    int middle_max = last_max + search_size;
    max_iterations = middle_max;
    render();
    int middle_fleeting = num_fleeting;
    printf(", middle fleeting: %d", middle_fleeting);
    // TODO allow search to left
    // look if its not "really" different (<= 0.2%) -> early exit
    if (middle_fleeting == 0 || middle_fleeting * 1.002 > last_fleeting) {
      printf("\nEarly exit (%d/%d)\n", last_fleeting, middle_fleeting);
      max_iterations = last_max;
      break;
    }
    // next next search point
    int ahead_max = last_max + search_size * 2;
    max_iterations = ahead_max;
    render();
    int ahead_fleeting = num_fleeting;
    printf(", ahead fleeting: %d", ahead_fleeting);
    // compare middle and next next
    // if next next is "better enough" (> 2%) than middle -> continue with next
    // next
    if (ahead_fleeting * 1.02 < middle_fleeting) {
      last_max = ahead_max;
      last_fleeting = ahead_fleeting;
      printf("\nContinue further right\n");
      max_iterations = last_max;
      continue;
    }
    // check if difference in middle - ahead is "large enough" (> 1%) to
    // continue there -> split in half
    if (ahead_fleeting * 1.01 < middle_fleeting) {
      last_max = middle_max;
      last_fleeting = middle_fleeting;
      search_size /= 2;
      printf("\nSearch in right half -> %d\n", search_size);
      max_iterations = last_max;
      continue;
    }
    // otherwise continue on left side
    search_size /= 2;
    printf("\nSearch in left half -> %d\n", search_size);
    max_iterations = last_max;
  }
  just_compute = false;
  needs_rerender = true;
}

CpuRenderer::~CpuRenderer() {
  terminate_threads = true;
  barrier.arrive_and_wait();
  for (std::thread &t : threads) {
    t.join();
  }
}
