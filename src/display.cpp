#include "display.hpp"
#include "logger.hpp"
#include <GLFW/glfw3.h>
#include <glm/glm.hpp>

static void error_callback(int error, const char *description) {
  log(ERROR, description);
}
static GLFWwindow *window;
static glm::ivec2 screenSize;
static double last_frame;
static double last_frametime;
static bool resized;

void windowSizeCallback(GLFWwindow *win, int w, int h) {
  if (win == window) {
    screenSize.x = w;
    screenSize.y = h;
    resized = true;
    glViewport(0, 0, w, h);
  }
}

void Display::create(std::string title = "Mandelbrot Zoom") {
  if (!glfwInit())
    log(ERROR, "Could not initialize GLFW!");
  glfwSetErrorCallback(error_callback);
  const GLFWvidmode *mode = glfwGetVideoMode(glfwGetPrimaryMonitor());
  screenSize.x = mode->width;
  screenSize.y = mode->height;
  window = glfwCreateWindow(screenSize.x, screenSize.y, title.c_str(), nullptr,
                            nullptr);
  if (!window)
    log(ERROR, "Could not create window!");
  glfwMakeContextCurrent(window);
  if (glewInit() != GLEW_OK && false) {
    log(ERROR, "GLEW could not be initialized!");
    std::__throw_runtime_error("GLEW init");
  }
  info("OpenGL (GLFW and GLEW) initialized");
  glfwSwapInterval(0);
  glfwSetWindowSizeCallback(window, windowSizeCallback);
  glClearColor(0, 0, 0, 1);
  glViewport(0, 0, screenSize.x, screenSize.y);
  glEnable(GL_DEPTH_TEST);
  glCullFace(GL_BACK);
  glDisable(GL_CULL_FACE);
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  glClearDepth(1);
}
GLFWwindow *Display::get_window() { return window; }
unsigned int Display::get_width() { return screenSize.x; }
unsigned int Display::get_height() { return screenSize.y; }
void Display::update() {
  resized = false;
  glfwSwapBuffers(window);
  glfwPollEvents();
  double curr = glfwGetTime();
  last_frametime = (curr - last_frame) * 1000.0;
  last_frame = curr;
}
double Display::get_frame_time() { return last_frametime; }
bool Display::was_resized() { return resized; }
void Display::set_fullscreen(const bool fs) {
  static int wnd_pos[2] = {0, 0};
  static int wnd_size[2] = {screenSize.x, screenSize.y};
  if (fs) {
    const GLFWvidmode *mode = glfwGetVideoMode(glfwGetPrimaryMonitor());
    glfwGetWindowPos(window, &wnd_pos[0], &wnd_pos[1]);
    glfwGetWindowSize(window, &wnd_size[0], &wnd_size[1]);
    glfwSetWindowMonitor(window, glfwGetPrimaryMonitor(), 0, 0, mode->width,
                         mode->height, 0);
  } else {
    glfwSetWindowMonitor(window, nullptr, wnd_pos[0], wnd_pos[1], wnd_size[0],
                         wnd_size[1], 0);
  }
}
bool Display::is_fullscreen() {
  return glfwGetWindowMonitor(window) != nullptr;
}
static bool mouse_grabbed;
void Display::set_mouse_grabbed(const bool b) {
  mouse_grabbed = b;
  glfwSetInputMode(window, GLFW_CURSOR,
                   b ? GLFW_CURSOR_DISABLED : GLFW_CURSOR_NORMAL);
  if (glfwRawMouseMotionSupported())
    glfwSetInputMode(window, GLFW_RAW_MOUSE_MOTION, b ? GLFW_TRUE : GLFW_FALSE);
}
bool Display::is_mouse_grabbed() { return mouse_grabbed; }

int Display::is_key_down(int key) {
  return glfwGetKey(window, key) == GLFW_PRESS;
}

static bool closeRequest = false;
bool Display::is_close_request() {
  return closeRequest || glfwWindowShouldClose(window);
}

void Display::close() { closeRequest = true; }

void Display::destroy() {
  if (window)
    glfwDestroyWindow(window);
  glfwTerminate();
}
bool Display::is_mouse_down(int key) {
  int state = glfwGetMouseButton(window, key);
  return state == GLFW_PRESS;
}
glm::vec2 Display::get_mouse() {
  double xpos, ypos;
  glfwGetCursorPos(window, &xpos, &ypos);
  return glm::vec2(xpos, ypos) * 2.f - 1.f;
}
