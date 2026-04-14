#include "math.hpp"

mat4 transform3::to_matrix() const {
    mat4 translation_matrix = mat4::identity().translate(position);
    mat4 scale_matrix = mat4::identity().scale(scale);
    mat4 rotation_matrix = mat4::identity().rotate(rotation);

    return translation_matrix * scale_matrix * rotation_matrix;
}
