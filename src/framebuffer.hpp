#ifndef FRAMEBUFFER_HPP
#define FRAMEBUFFER_HPP
#include <GL/glew.h>
#include <glm/glm.hpp>
#include <vector>

class Framebuffer {
  struct Attachement {
    GLuint id;
    virtual ~Attachement() = default;
    virtual bool is_texture() const = 0;
  };
  struct TextureAttachement : public Attachement {
    bool owned = false;
    GLuint type;
    ~TextureAttachement() = default;
    bool is_texture() const { return true; }
  };
  struct RenderbufferAttachement : public Attachement {
    ~RenderbufferAttachement() = default;
    bool is_texture() const { return false; }
  };
  bool moved = false;
  int width = 0;
  int height = 0;
  GLuint id;
  void move(Framebuffer &foo);
  GLint oldviewp[4]; // to restore the viewport
  GLint oldfbo;
  // attachements
  std::vector<GLenum> targets;
  std::vector<Attachement *> attachements;
  Attachement *depth = nullptr;
  void delete_attachement(Attachement *atch);

public:
  /**
   *  Creates a new framebuffer with the given width and height and no
   * attachements
   */
  Framebuffer(int _width, int _height) : width(_width), height(_height) {
    glGenFramebuffers(1, &id);
  }
  ~Framebuffer();
  Framebuffer(const Framebuffer &) = delete;
  Framebuffer &operator=(const Framebuffer &) = delete;
  Framebuffer(Framebuffer &&foo) { move(foo); };
  Framebuffer &operator=(Framebuffer &&foo) {
    move(foo);
    return *this;
  };
  /**
   *  Binds the framebuffer and its attached buffers
   */
  void bind();
  /**
   *  Restores the state from the beginning of the previous @code{bind()} call
   */
  void unbind() const;
  /**
   *  Adds the given texture to this framebuffer as the depth attachement.
   *  If a previous added / generated attachement has been generated, it will be
   *  deleted. This texture will NOT be automatically resized, since the
   * internal formats are unknown.
   */
  void set_depth_texture(GLuint tex);

  /**
   *  Adds a layer from the given texture array to this framebuffer as the depth
   * attachement. If a previous added / generated attachement has been
   * generated, it will be deleted. This texture will NOT be automatically
   * resized, since the internal formats are unknown.
   */
  void set_depth_texture_from_array(GLuint array_tex, int layer);
  /**
   *  Generates a new texture with the width and height of the framebuffer
   *  and adds it as the depth attachement.
   *  If a previous added / generated attachement has been generated, it will be
   * deleted.
   */
  void generate_depth_texture(GLuint depthComp = GL_DEPTH_COMPONENT16);
  /**
   * Generates a default Render Buffer and adds it to the depth attachement.
   * If a previous added / generated attachement has been generated, it will be
   * deleted.
   */
  void generate_depth_buffer(GLuint depthComp = GL_DEPTH_COMPONENT16);
  /**
   * Adds the given texture to this framebuffer as a new color attachement.
   * This texture will NOT be automatically resized, since the internal formats
   * are unknown.
   */
  void add_color_texture(GLuint tex);
  /**
   * Generates a texture and adds it to this framebuffer as a new color
   * attachement.
   */
  void generate_color_texture(GLint internal = GL_RGB,
                              GLint datatype = GL_FLOAT,
                              GLuint magminfilter = GL_NEAREST,
                              GLuint clamptype = GL_CLAMP_TO_EDGE);
  /**
   *  Resizes this framebuffer and all added textures, that were created by this
   * framebuffer. Consider: Not very fast.
   */
  void resize(unsigned int width, unsigned int height);
  /**
   *  Blits the contents of this Framebuffer to the specified Framebuffer
   */
  void blit(GLuint fbo, unsigned int other_width,
            unsigned int other_height) const;
  /**
   *  Returns -1 if no depth attachement has been added or if the depth
   * attachement is a render buffer, else the OpenGL Texture handle.
   */
  GLint get_depth_texture() const {
    return depth && depth->is_texture() ? depth->id : -1;
  }
  /**
   *  Returns -1 if no color attachement has been added to the n-th slot or if
   * the color attachement is a render buffer, else the OpenGL Texture handle.
   */
  GLint get_color_texture(unsigned int n = 0) const {
    return n < attachements.size() && attachements[n]->is_texture()
               ? attachements[n]->id
               : -1;
  }
  /**
   *  Returns the current size of this framebuffer
   */
  glm::ivec2 get_size() const { return {width, height}; }
};
#endif
