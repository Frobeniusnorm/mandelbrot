#include "images.hpp"
#include "forms.hpp"
#include <string>
static const char *image_vertex = R"(
#version 420 core
in vec2 coord;
uniform vec3 pos;
uniform vec2 size;
out vec2 texCoord;
void main(){
    gl_Position = vec4(pos.xy + coord*size, pos.z, 1.0);
    texCoord = vec2(coord.x, coord.y);
}
)";
static const char *image_fragment = R"(
#version 420 core
in vec2 texCoord;
uniform sampler2D img;
out vec4 color;
void main(){
    color = texture(img, texCoord);
}
)";
ImageRenderer::ImageRenderer()
    : prog(std::string(image_vertex), std::string(image_fragment), {"coord"}) {}

void ImageRenderer::render() {
  prog.start();
  Forms::rectangle->bind();
  for (Image &img : images) {
    prog.load("pos", glm::vec3(img.pos, img.zOrder));
    prog.load("size", img.size);
    prog.load_texture("img", img.text, 0);
    Forms::rectangle->draw();
  }
  Forms::rectangle->unbind();
  prog.stop();
}

Image &ImageRenderer::add(Image img) {
  images.push_back(img);
  return images[images.size() - 1];
}
