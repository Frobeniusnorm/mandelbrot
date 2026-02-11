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
#include <GLFW/glfw3.h>
#include <string>
#include <sys/stat.h>
#include <sys/time.h>
#define STB_IMAGE_WRITE_IMPLEMENTATION
static struct timeval timestamp_start, timestamp_stop;

inline bool exists(const std::string &name) {
  struct stat buffer;
  return (stat(name.c_str(), &buffer) == 0);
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
static void showImGUI(MandelbrotImpl &renderer, int &it_min, int &it_max,
                      double &zoom_speed, double &zoom_min, double &zoom_max) {
  ImGui::Begin("Foo");
  ImGui::Text("Frame Time: %.1fms", Display::get_frame_time());
  ImGui::SliderScalar("Iterations", ImGuiDataType_U32, &renderer.max_iterations,
                      &it_min, &it_max);
  ImGui::SliderScalar("Zoom Speed", ImGuiDataType_Double, &zoom_speed,
                      &zoom_min, &zoom_max);
  if (ImGui::Button("Approximate optimal iteration count")) {
    renderer.determine_max_iterations();
  }
  ImGui::End();
}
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
  GLuint tex = Texture::load_binary(data, w, h, 3);
  Forms::init();
  {
    ImageRenderer imgrend;
    imgrend.add(Image(tex, vec2(-1, -1), vec2(2, 2)));
    CpuRenderer renderer(w, h, tex);
    double t = 0;
    ImGui::SetNextWindowPos({(float)Display::get_width() - 300, 0});
    ImGui::SetNextWindowSize({300, 800});
    int it_min = 10;
    int it_max = 10000;
    double zoom_speed = 5;
    double zoom_min = 1;
    double zoom_max = 10;
    bool is_drag = false;
    vec2 drag_start;
    std::function<void(void)> draw_while_calculating = [&] {
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      ImGui_ImplOpenGL3_NewFrame();
      ImGui_ImplGlfw_NewFrame();
      ImGui::NewFrame();
      showImGUI(renderer, it_min, it_max, zoom_speed, zoom_min, zoom_max);
      imgrend.render();
      ImGui::Render();
      ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
      Display::update();
    };
    while (!Display::is_close_request()) {
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
      ImGui_ImplOpenGL3_NewFrame();
      ImGui_ImplGlfw_NewFrame();
      ImGui::NewFrame();
      if (!ImGui::GetIO().WantCaptureMouse) {
        if (Display::is_mouse_down(GLFW_MOUSE_BUTTON_3)) {
          vec2 drag = Display::get_mouse() /
                      vec2(Display::get_width(), Display::get_height());
          if (!is_drag) {
            is_drag = true;
          } else {
            vec2 diff = drag - drag_start;
            renderer.move(diff);
          }
          drag_start = drag;
        } else {
          is_drag = false;
        }
        if (Display::is_mouse_down(GLFW_MOUSE_BUTTON_1)) {
          vec2 mouse = Display::get_mouse() /
                       vec2(Display::get_width(), Display::get_height());
          mouse = vec2(mouse.x, 1 - mouse.y);
          renderer.zoom(1.0 - zoom_speed * 0.001 *
                                  (Display::get_frame_time() / 10),
                        mouse);
        }
        if (Display::is_mouse_down(GLFW_MOUSE_BUTTON_2)) {
          vec2 mouse = Display::get_mouse() /
                       vec2(Display::get_width(), Display::get_height());
          mouse = vec2(mouse.x, 1 - mouse.y);
          renderer.zoom(1.0 + zoom_speed * 0.001 *
                                  (Display::get_frame_time() / 10),
                        mouse);
        }
      } else
        is_drag = false;
      showImGUI(renderer, it_min, it_max, zoom_speed, zoom_min, zoom_max);
      renderer.render();
      imgrend.render();
      ImGui::Render();
      ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
      Display::update();
      t += Display::get_frame_time() * 0.001;
    }
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
  }
  Forms::cleanup();
  Display::destroy();
}
