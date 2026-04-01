import itertools

import numpy as np
import pytest
from anatomical_orientation import (
    extract_orientation,
    make_direction_2d,
    make_direction_3d,
    make_direction_4d,
)


class TestMakeDirection3d:
    def test_RIA(self):
        result = make_direction_3d("RIA")
        expected = np.array([[1, 0, 0],
                             [0, 0, 1],
                             [0, 1, 0]], dtype=float)
        np.testing.assert_array_equal(result, expected)

    def test_RIP(self):
        result = make_direction_3d("RIP")
        expected = np.array([[1, 0, 0],
                             [0, 0, -1],
                             [0, 1, 0]], dtype=float)
        np.testing.assert_array_equal(result, expected)

    def test_LIP(self):
        result = make_direction_3d("LIP")
        expected = np.array([[-1, 0, 0],
                             [0, 0, -1],
                             [0, 1, 0]], dtype=float)
        np.testing.assert_array_equal(result, expected)


class TestMakeDirection2d:
    def test_RI_gives_RIP(self):
        result_2d = make_direction_2d("RI")
        result_3d = make_direction_3d("RIP")
        np.testing.assert_array_equal(result_2d, result_3d)


class TestMakeDirection4d:
    def test_shape(self):
        result = make_direction_4d("RIA")
        assert result.shape == (4, 4)

    def test_last_row_col(self):
        result = make_direction_4d("RIA")
        np.testing.assert_array_equal(result[3, :], [0, 0, 0, 1])
        np.testing.assert_array_equal(result[:, 3], [0, 0, 0, 1])

    def test_upper_block_matches_3d(self):
        result_4d = make_direction_4d("RIA")
        result_3d = make_direction_3d("RIA")
        np.testing.assert_array_equal(result_4d[:3, :3], result_3d)


# ---------------------------------------------------------------------------
# Generate all 48 valid 3-letter orientation codes
# Each code picks one letter per anatomical axis (R/L, A/P, I/S) in any order.
# ---------------------------------------------------------------------------
_axis_pairs = [('R', 'L'), ('A', 'P'), ('I', 'S')]

def _all_orientation_codes():
    codes = []
    for perm in itertools.permutations(_axis_pairs):
        for signs in itertools.product(range(2), repeat=3):
            code = perm[0][signs[0]] + perm[1][signs[1]] + perm[2][signs[2]]
            codes.append(code)
    return codes

ALL_CODES = _all_orientation_codes()


class TestExtractOrientation:
    """Round-trip: extract_orientation(make_direction_3d(code)) == code
    for every valid 3-letter orientation."""

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_roundtrip_3x3(self, code):
        mat = make_direction_3d(code)
        assert extract_orientation(mat) == code

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_roundtrip_4x4(self, code):
        mat = make_direction_4d(code)
        assert extract_orientation(mat) == code

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_roundtrip_with_spacing(self, code):
        """extract_orientation should work on an affine with non-unit spacing."""
        spacing = np.diag([0.5, 1.2, 3.0])
        mat = make_direction_3d(code) @ spacing
        assert extract_orientation(mat) == code

    def test_invalid_shape_raises(self):
        with pytest.raises(ValueError, match="3x3 or 4x4"):
            extract_orientation(np.eye(2))

    def test_invalid_direction_raises(self):
        # A matrix with columns that don't map to any orientation letter
        bad = np.array([[1, 1, 0],
                        [1, 0, 0],
                        [0, 0, 1]], dtype=float)
        with pytest.raises(ValueError, match="Cannot map vector"):
            extract_orientation(bad)
