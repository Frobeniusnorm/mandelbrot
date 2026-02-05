#ifndef IMAGES_HPP
#define IMAGES_HPP

#include "shader.hpp"
#include <GL/glew.h>
#include <glm/glm.hpp>

struct Image {
  glm::vec2 pos;
  glm::vec2 size;
  float zOrder;
  GLuint text;
  Image() = default;
  Image(GLuint text, glm::vec2 pos, glm::vec2 size, float zOrder = 0.0)
      : pos(pos), size(size), zOrder(zOrder), text(text) {}
};
class ImageRenderer {
  ShaderProgram prog;

public:
  std::vector<Image> images;
  ImageRenderer();
  ~ImageRenderer() { prog.clean_up(); }
  ImageRenderer(const ImageRenderer &) = delete;
  ImageRenderer &operator=(const ImageRenderer &) = delete;
  ImageRenderer(ImageRenderer &&foo) = delete;
  ImageRenderer &operator=(ImageRenderer &&foo) = delete;
  void render();
  Image &add(Image img);
};

#endif
