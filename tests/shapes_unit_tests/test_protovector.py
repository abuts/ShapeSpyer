"""Characterization tests for shapes.stage.protovector.Vec3."""

import math

import pytest

from shapes.stage.protovector import Vec3


def test_vec3_basic_arithmetic_and_norm():
    """Verify element-wise arithmetic, dot product, norm, and unit normalization."""
    v1 = Vec3(3.0, 4.0, 0.0)
    v2 = Vec3(1.0, 2.0, 2.0)

    assert v1.norm() == pytest.approx(5.0)
    assert v1.unit().norm() == pytest.approx(1.0)
    assert (v1 + v2).arr3().tolist() == pytest.approx([4.0, 6.0, 2.0])
    assert (v1 - v2).arr3().tolist() == pytest.approx([2.0, 2.0, -2.0])
    assert v1.dotProd(v2) == pytest.approx(11.0)


def test_vec3_rotation_matrix_preserves_length_for_orthogonal_vectors():
    """Verify getMatrixAligningTo maps orthogonal basis vectors properly."""
    x_axis = Vec3(1.0, 0.0, 0.0)
    y_axis = Vec3(0.0, 1.0, 0.0)
    rot = x_axis.getMatrixAligningTo(y_axis)
    aligned = rot @ x_axis.arr3()

    assert aligned.tolist() == pytest.approx([0.0, 1.0, 0.0])
    assert math.isclose(float(aligned @ aligned), 1.0, rel_tol=1e-12)


def test_vec3_cross_product_and_antiparallel_proper_rotation():
    """Verify vecProd Z-component and proper det=+1 rotation for antiparallel vectors."""
    import numpy as np

    a = Vec3(2.0, 0.0, 0.0)
    b = Vec3(0.0, 1.0, 0.0)
    assert a.vecProd(b).arr3().tolist() == pytest.approx([0.0, 0.0, 2.0])
    assert b.vecProd(a).arr3().tolist() == pytest.approx([0.0, 0.0, -2.0])

    rot = a.getMatrixAligningTo(Vec3(-1.0, 0.0, 0.0))
    assert np.linalg.det(rot) == pytest.approx(1.0)
    assert (rot @ a.arr3()).tolist() == pytest.approx([-2.0, 0.0, 0.0])

    with pytest.raises(ValueError, match="zero-length"):
        Vec3(0.0, 0.0, 0.0).getMatrixAligningTo(b)
