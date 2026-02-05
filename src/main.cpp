/*
 *  Mandelbrot - a mandelbrot zoom application with SyCL
 *  Copyright (C) 2026 David Schwarzbeck

 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.

 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.

 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#include "cmdparser.hpp"
#include "display.hpp"
#include "forms.hpp"
#include "images.hpp"
#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "mandelbrot.hpp"
#include "texture.hpp"
#include <string>
#include <sys/stat.h>
#include <sys/time.h>
#define STB_IMAGE_WRITE_IMPLEMENTATION
static struct timeval timestamp_start, timestamp_stop;

inline bool exists(const std::string &name) {
  struct stat buffer;
  return (stat(name.c_str(), &buffer) == 0);
}
inline void writePixel(unsigned char *data, int h, int w, int y, int x, int r,
                       int g, int b) {
  data[y * w * 3 + x * 3] = r;
  data[y * w * 3 + x * 3 + 1] = g;
  data[y * w * 3 + x * 3 + 2] = b;
}
static void drawRandomStuff(double t, unsigned char *data, int h, int w) {
#pragma omp parallel for
  for (int i = 0; i < h; i++) {
    for (int j = 0; j < w; j++) {
      writePixel(data, h, w, i, j, (int)(((double)i / h) * 256),
                 (int)(((double)j / w) * 256), (int)std::abs(sin(t) * 256));
    }
  }
}

std::string generate_help() {
  using namespace std;
  const char *COLORS[] = {"\u001b[38;5;34m", "\u001b[38;5;35m",
                          "\u001b[38;5;36m", "\u001b[38;5;37m",
                          "\u001b[38;5;38m", "\u001b[38;5;39m"};
  const char *TEXT[] = {"\t>> ", "Man", "del", "brot ", "Zoom", " <<"};
  const string RESET = "\u001b[0m";
  string help = "\u001b[1m";
  for (int i = 0; i < sizeof(TEXT) / sizeof(char *); i++)
    help += string(COLORS[i]) + TEXT[i];
  help += RESET + "\n" + R"(
Mandelbrot - a mandelbrot zoom application with SyCL
Copyright (C) 2026 David Schwarzbeck)";
  return help;
}
using namespace glm;
int main(int argc, char **argv) {
  cli::Parser parser(argc, argv, generate_help());
  parser.run();
  Display::create("Mandelbrot Zoom");
  ImGui::CreateContext();
  // Start the Dear ImGui frame
  // Setup Dear ImGui context
  IMGUI_CHECKVERSION();
  ImGui::CreateContext();
  ImGuiIO &io = ImGui::GetIO();
  io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;
  io.ConfigFlags |= ImGuiConfigFlags_NavEnableGamepad;
  ImGui_ImplGlfw_InitForOpenGL(Display::get_window(), true);
  ImGui_ImplOpenGL3_Init();
  // setup texture
  int w = Display::get_width(), h = Display::get_height();
  unsigned char *data = new unsigned char[w * h * 3];
  drawRandomStuff(0, data, h, w);
  GLuint tex = Texture::load_binary(data, w, h, 3);
  Forms::init();
  {
    ImageRenderer imgrend;
    imgrend.add(Image(tex, vec2(-1, -1), vec2(2, 2)));
    CpuRenderer renderer(w, h, tex);
    double t = 0;
    ImGui::SetNextWindowPos({(float)Display::get_width() - 300, 0});
    ImGui::SetNextWindowSize({300, 800});
    while (!Display::is_close_request()) {
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      renderer.render();
      ImGui_ImplOpenGL3_NewFrame();
      ImGui_ImplGlfw_NewFrame();
      ImGui::NewFrame();
      ImGui::Begin("Foo");
      ImGui::Text("Frame Time: %.1fms", Display::get_frame_time());
      ImGui::End();
      ImGui::Render();
      imgrend.render();
      ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
      Display::update();
      t += Display::get_frame_time() * 0.001;
      renderer.zoom(0.999);
    }
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
  }
  Forms::cleanup();
  Display::destroy();
}
