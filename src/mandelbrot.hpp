#ifndef MANDELBROT_HPP
#define MANDELBROT_HPP
#include <GL/glew.h>
#include <barrier>
#include <complex>
#include <vector>
struct MandelbrotImpl {
  GLuint tex;
  int width, height;
  // tunable parameters
  int max_iterations = 500;

  MandelbrotImpl(int width, int height, GLuint tex) {
    this->tex = tex;
    this->width = width;
    this->height = height;
  }
  /** Zoom by percent in `[0, 1]`, decreases the window by the percentage given.
   *  E.g., percent=0.9, means that the window becomes 10% smaller. */
  virtual void zoom(double percent) = 0;
  /** Renders the current mandelbrot set to the protected member tex */
  virtual void render() = 0;
};
class CpuRenderer : public MandelbrotImpl {
  std::barrier<> barrier;
  std::vector<std::thread> threads;

public:
  std::vector<unsigned char> data;
  std::complex<double> domain_start{-2.5, -1};
  std::complex<double> domain_end{1, 1};
  std::vector<std::tuple<unsigned char, unsigned char, unsigned char>>
      color_palette{{100, 0, 150}, {0, 80, 200}, {0, 200, 200}, {0, 220, 180}, {200, 200, 50}};
  CpuRenderer(int width, int height, GLuint tex)
      : MandelbrotImpl(width, height, tex),
        barrier(std::thread::hardware_concurrency() + 1),
        data(width * height * 3) {
    for (int i = 0; i < std::thread::hardware_concurrency(); i++) {
      threads.emplace_back(render_func, i, this);
    }
  }
  ~CpuRenderer();
  void zoom(double percent) {
    domain_start *= percent;
    domain_end *= percent;
  }
  void render();
  static void render_func(int i, CpuRenderer *rend);
};
#endif
