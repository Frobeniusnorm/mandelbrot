#ifndef FORMS_HPP
#define FORMS_HPP
#include "shader.hpp"
#include "vao.hpp"
/* Provides some essential Forms as VAOs
 * which are initialized and cleaned up with the
 * Display module.
 */
namespace Forms {
extern const float rect_vertices[8];
extern const unsigned int rect_indices[6];
extern const float sphere_vertices[126];
extern const unsigned int sphere_faces[240];
// rectangle defined in [0,1]^2
extern Vao *rectangle;
extern ComputeShader *copy_image;
extern ShaderProgram *blit_image;
// called by the display manager
void init();
void cleanup();
}; // namespace Forms
#endif
