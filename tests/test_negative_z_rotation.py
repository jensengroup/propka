import math

from propka.vector_algebra import Vector, rotate_vector_around_an_axis


def test_rotation_about_signed_z_axis():
    for direction in (-1.0, 1.0):
        axis = Vector(0, 0, direction)
        result = rotate_vector_around_an_axis(math.pi / 2, axis, Vector(1, 0, 0))
        assert abs(result.x) < 1e-12
        assert math.isclose(result.y, direction)
        assert abs(result.z) < 1e-12
