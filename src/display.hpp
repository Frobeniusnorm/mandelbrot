#ifndef DISPLAY_HPP
#define DISPLAY_HPP
#include <GL/glew.h>
#include <GLFW/glfw3.h>
#include <glm/glm.hpp>
#include <string>

namespace Display {
void create(std::string);
void update();
// Time in milliseconds the last frame update needed
double get_frame_time();
unsigned int get_width();
unsigned int get_height();
void set_fullscreen(const bool);
bool is_fullscreen();
bool was_resized();
void set_mouse_grabbed(bool);
bool is_mouse_grabbed();
bool is_mouse_down(int);
// mouse position in opengl screen space
glm::vec2 get_mouse();
int is_key_down(int);
GLFWwindow *get_window();
bool is_close_request();
void close();
void destroy();
}; // namespace Display
#endif
