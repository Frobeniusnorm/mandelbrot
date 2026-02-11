#ifndef MANDELBROT_HPP
#define MANDELBROT_HPP
#include <GL/glew.h>
#include <atomic>
#include <barrier>
#include <complex>
#include <glm/ext/vector_float2.hpp>
#include <vector>
struct MandelbrotImpl {
  GLuint tex;
  int width, height;
  // tunable parameters
  int max_iterations = 100;
  bool needs_rerender = true;
  MandelbrotImpl(int width, int height, GLuint tex) {
    this->tex = tex;
    this->width = width;
    this->height = height;
  }
  /** Zoom by percent in `[0, 1]`, decreases the window by the percentage given.
   *  E.g., percent=0.9, means that the window becomes 10% smaller. */
  virtual void zoom(double percent, glm::vec2 mouse) = 0;
  virtual void move(glm::vec2 diff) = 0;
  /** Renders the current mandelbrot set to the protected member tex */
  virtual void render() = 0;
  virtual void determine_max_iterations() = 0;
};
class CpuRenderer : public MandelbrotImpl {
  std::barrier<> barrier;
  std::vector<std::thread> threads;

public:
  std::vector<unsigned char> data;
  std::complex<double> domain_start{-2.5, -1};
  std::complex<double> domain_end{1, 1};
  std::vector<std::tuple<unsigned char, unsigned char, unsigned char>>
      color_palette{{100, 0, 150},
                    {0, 80, 200},
                    {0, 200, 200},
                    {0, 220, 180},
                    {200, 200, 50}};
  CpuRenderer(int width, int height, GLuint tex)
      : MandelbrotImpl(width, height, tex),
        barrier(std::thread::hardware_concurrency() + 1),
        data(width * height * 3) {
    printf("using %d threads\n", std::thread::hardware_concurrency());
    for (int i = 0; i < std::thread::hardware_concurrency(); i++) {
      threads.emplace_back(render_func, i, this);
    }
  }
  ~CpuRenderer();
  void zoom(double percent, glm::vec2 mouse) {
    using namespace glm;
    vec2 startvec = vec2(domain_start.real(), domain_start.imag());
    vec2 endvec = vec2(domain_end.real(), domain_end.imag());
    auto domain_size = endvec - startvec;
    auto domain_center = startvec + domain_size * mouse;
    auto new_domain_size = domain_size * vec2(percent);
    auto new_start = domain_center - new_domain_size * mouse;
    auto new_end = domain_center + new_domain_size * (vec2(1.0) - mouse);
    domain_start = {new_start.x, new_start.y};
    domain_end = {new_end.x, new_end.y};
    needs_rerender = true;
  }
  void move(glm::vec2 diff) {
    using namespace glm;
    auto domain_size = vec2(domain_end.real(), domain_end.imag()) -
                       vec2(domain_start.real(), domain_start.imag());
    auto domain_drag = domain_size * diff * vec2(-1, 1);
    domain_start += std::complex(domain_drag.x, domain_drag.y);
    domain_end += std::complex(domain_drag.x, domain_drag.y);
    needs_rerender = true;
  }
  void render();
  void determine_max_iterations();
  static void render_func(int i, CpuRenderer *rend);
};
#endif
