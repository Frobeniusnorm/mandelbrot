#include "framebuffer.hpp"
#include <GL/glew.h>
void Framebuffer::move(Framebuffer &foo) {
  foo.moved = true;
  id = foo.id;
  width = foo.width;
  height = foo.height;
  attachements = foo.attachements;
  targets = foo.targets;
  oldviewp[0] = foo.oldviewp[0];
  oldviewp[1] = foo.oldviewp[1];
  oldviewp[2] = foo.oldviewp[2];
  oldviewp[3] = foo.oldviewp[3];
  oldfbo = foo.oldfbo;
}
void Framebuffer::delete_attachement(Attachement *atch) {
  if (atch->is_texture()) {
    TextureAttachement *ta = (TextureAttachement *)atch;
    if (ta->owned)
      glDeleteTextures(1, &(ta->id));
  } else {
    RenderbufferAttachement *ra = (RenderbufferAttachement *)atch;
    glDeleteRenderbuffers(1, &(ra->id));
  }
  delete atch;
}
Framebuffer::~Framebuffer() {
  if (!moved) {
    glDeleteFramebuffers(1, &id);
    if (depth)
      attachements.push_back(depth);
    for (Attachement *atch : attachements) {
      delete_attachement(atch);
    }
  }
}
void Framebuffer::bind() {
  glGetIntegerv(GL_VIEWPORT, oldviewp);
  glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &oldfbo);
  glViewport(0, 0, width, height);
  glBindFramebuffer(GL_FRAMEBUFFER, id);
  glDrawBuffers(GLsizei(targets.size()), targets.data());
}
void Framebuffer::unbind() const {
  glBindFramebuffer(GL_FRAMEBUFFER, oldfbo);
  glViewport(oldviewp[0], oldviewp[1], oldviewp[2], oldviewp[3]);
}
void Framebuffer::set_depth_texture(GLuint tex) {
  if (depth)
    delete_attachement(depth);
  glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &oldfbo);
  glBindFramebuffer(GL_FRAMEBUFFER, id);
  depth = new TextureAttachement();
  depth->id = tex;
  glFramebufferTexture2D(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D,
                         tex, 0);
  glBindFramebuffer(GL_FRAMEBUFFER, oldfbo);
}
void Framebuffer::set_depth_texture_from_array(GLuint array_tex, int layer) {
  if (depth)
    delete_attachement(depth);
  glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &oldfbo);
  glBindFramebuffer(GL_FRAMEBUFFER, id);
  depth = new TextureAttachement();
  depth->id = array_tex;
  glFramebufferTextureLayer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, array_tex, 0,
                            layer);
  glBindFramebuffer(GL_FRAMEBUFFER, oldfbo);
}
void Framebuffer::generate_depth_texture(GLuint depthComp) {
  if (depth)
    delete_attachement(depth);
  GLuint dt;
  glGenTextures(1, &dt);
  glBindTexture(GL_TEXTURE_2D, dt);
  glTexImage2D(GL_TEXTURE_2D, 0, depthComp, width, height, 0,
               GL_DEPTH_COMPONENT, GL_FLOAT, nullptr);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
  set_depth_texture(dt);
  TextureAttachement *pt = ((TextureAttachement *)depth);
  pt->owned = true;
  pt->type = depthComp;
}

void Framebuffer::generate_depth_buffer(GLuint depthComp) {
  if (depth)
    delete_attachement(depth);
  GLuint rboDepthStencil;
  glGenRenderbuffers(1, &rboDepthStencil);
  glBindRenderbuffer(GL_RENDERBUFFER, rboDepthStencil);
  glRenderbufferStorage(GL_RENDERBUFFER, depthComp, width, height);
  glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT,
                            GL_RENDERBUFFER, rboDepthStencil);
  depth = new RenderbufferAttachement();
  depth->id = rboDepthStencil;
}

void Framebuffer::add_color_texture(GLuint tex) {
  glBindFramebuffer(GL_FRAMEBUFFER, id);
  glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0 + targets.size(),
                         GL_TEXTURE_2D, tex, 0);
  glBindFramebuffer(GL_FRAMEBUFFER, 0);
  TextureAttachement *foo = new TextureAttachement();
  foo->id = tex;
  attachements.push_back(foo);
  targets.push_back(GL_COLOR_ATTACHMENT0 + targets.size());
}
void Framebuffer::generate_color_texture(GLint internal, GLint datatype,
                                         GLuint magminfilter,
                                         GLuint clamptype) {

  GLuint foo;
  glGenTextures(1, &foo);
  glBindTexture(GL_TEXTURE_2D, foo);
  glTexImage2D(GL_TEXTURE_2D, 0, internal, width, height, 0, GL_RGBA, datatype,
               nullptr);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, magminfilter);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, magminfilter);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, clamptype);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, clamptype);
  add_color_texture(foo);
  TextureAttachement *ptr =
      (TextureAttachement *)attachements[attachements.size() - 1];
  ptr->owned = true;
  ptr->type = internal;
}
void Framebuffer::resize(unsigned int width, unsigned int height) {
  this->width = width;
  this->height = height;
  std::vector<Attachement *> atch(attachements.size() + 1);
  for (Attachement *a : attachements) {
    if (a) {
      if (TextureAttachement *dta = dynamic_cast<TextureAttachement *>(a)) {
        if (dta->owned) {
          glBindTexture(GL_TEXTURE_2D, dta->id);
          glTexImage2D(GL_TEXTURE_2D, 0, dta->type, width, height, 0, GL_RGBA,
                       GL_FLOAT, nullptr);
          glBindTexture(GL_TEXTURE_2D, 0);
        }
      }
    }
  }
  if (depth) {
    if (TextureAttachement *dta = dynamic_cast<TextureAttachement *>(depth)) {
      if (dta->owned) {
        glBindTexture(GL_TEXTURE_2D, dta->id);
        glTexImage2D(GL_TEXTURE_2D, 0, dta->type, width, height, 0,
                     GL_DEPTH_COMPONENT, GL_FLOAT, nullptr);
        glBindTexture(GL_TEXTURE_2D, 0);
      }
    }
  }
}
void Framebuffer::blit(GLuint fbo, unsigned int other_width,
                       unsigned int other_height) const {
  glBindFramebuffer(GL_DRAW_FRAMEBUFFER, fbo);
  glBindFramebuffer(GL_READ_FRAMEBUFFER, this->id);
  glBlitFramebuffer(0, 0, width, height, 0, 0, other_width, other_height,
                    GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT |
                        GL_STENCIL_BUFFER_BIT,
                    GL_NEAREST);
  glBindFramebuffer(GL_FRAMEBUFFER, 0);
}
