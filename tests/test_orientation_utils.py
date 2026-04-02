import itertools

import numpy as np
import pytest
from anatomical_orientation import (
    extract_orientation_from_ants,
    extract_orientation_from_nifty,
    make_direction_2d_for_ants,
    make_direction_3d_for_ants,
    make_direction_4d_for_ants,
    make_direction_for_nifty,
)


class TestMakeDirection3d:
    def test_RIA(self):
        result = make_direction_3d_for_ants("RIA")
        expected = np.array([[1, 0, 0],
                             [0, 0, 1],
                             [0, 1, 0]], dtype=float)
        np.testing.assert_array_equal(result, expected)

    def test_RIP(self):
        result = make_direction_3d_for_ants("RIP")
        expected = np.array([[1, 0, 0],
                             [0, 0, -1],
                             [0, 1, 0]], dtype=float)
        np.testing.assert_array_equal(result, expected)

    def test_LIP(self):
        result = make_direction_3d_for_ants("LIP")
        expected = np.array([[-1, 0, 0],
                             [0, 0, -1],
                             [0, 1, 0]], dtype=float)
        np.testing.assert_array_equal(result, expected)


class TestMakeDirection2d:
    def test_RI_gives_RIP(self):
        result_2d = make_direction_2d_for_ants("RI")
        result_3d = make_direction_3d_for_ants("RIP")
        np.testing.assert_array_equal(result_2d, result_3d)


class TestMakeDirection4d:
    def test_shape(self):
        result = make_direction_4d_for_ants("RIA")
        assert result.shape == (4, 4)

    def test_last_row_col(self):
        result = make_direction_4d_for_ants("RIA")
        np.testing.assert_array_equal(result[3, :], [0, 0, 0, 1])
        np.testing.assert_array_equal(result[:, 3], [0, 0, 0, 1])

    def test_upper_block_matches_3d(self):
        result_4d = make_direction_4d_for_ants("RIA")
        result_3d = make_direction_3d_for_ants("RIA")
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
    """Round-trip: extract_orientation_from_ants(make_direction_3d_for_ants(code)) == code
    for every valid 3-letter orientation."""

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_roundtrip_3x3(self, code):
        mat = make_direction_3d_for_ants(code)
        assert extract_orientation_from_ants(mat) == code

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_roundtrip_4x4(self, code):
        mat = make_direction_4d_for_ants(code)
        assert extract_orientation_from_ants(mat) == code

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_roundtrip_with_spacing(self, code):
        """extract_orientation should work on an affine with non-unit spacing."""
        spacing = np.diag([0.5, 1.2, 3.0])
        mat = make_direction_3d_for_ants(code) @ spacing
        assert extract_orientation_from_ants(mat) == code

    def test_invalid_shape_raises(self):
        with pytest.raises(ValueError, match="3x3 or 4x4"):
            extract_orientation_from_ants(np.eye(2))

    def test_invalid_direction_raises(self):
        # A matrix with columns that don't map to any orientation letter
        bad = np.array([[1, 1, 0],
                        [1, 0, 0],
                        [0, 0, 1]], dtype=float)
        with pytest.raises(ValueError, match="Cannot map vector"):
            extract_orientation_from_ants(bad)


class TestMakeNiftiAffine:
    """make_direction_for_nifty should produce a 4x4 RAS affine that, when read back
    by ANTs (LPS), gives the original orientation string."""

    def test_LSP_shape(self):
        aff = make_direction_for_nifty('LSP', [0.6528, 0.6528, 1.0])
        assert aff.shape == (4, 4)
        np.testing.assert_array_equal(aff[3, :], [0, 0, 0, 1])

    def test_LSP_values(self):
        aff = make_direction_for_nifty('LSP', [0.6528, 0.6528, 1.0])
        expected = np.array([
            [ 0.6528,  0.,      0.,     0.],
            [ 0.,      0.,      1.,     0.],
            [ 0.,     -0.6528,  0.,     0.],
            [ 0.,      0.,      0.,     1.],
        ])
        np.testing.assert_array_almost_equal(aff, expected)

    def test_RSA_values(self):
        aff = make_direction_for_nifty('RSA', [0.6528, 0.6528, 1.0])
        expected = np.array([
            [-0.6528,  0.,      0.,     0.],
            [ 0.,      0.,     -1.,     0.],
            [ 0.,     -0.6528,  0.,     0.],
            [ 0.,      0.,      0.,     1.],
        ])
        np.testing.assert_array_almost_equal(aff, expected)

    def test_origin(self):
        aff = make_direction_for_nifty('RSA', [1, 1, 1], origin=[10, 20, 30])
        np.testing.assert_array_equal(aff[:3, 3], [10, 20, 30])

    def test_2d_orientation(self):
        aff_2d = make_direction_for_nifty('RI', [0.5, 0.5])
        aff_3d = make_direction_for_nifty('RIP', [0.5, 0.5, 1.0])
        np.testing.assert_array_almost_equal(aff_2d, aff_3d)

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_roundtrip_with_extract(self, code):
        """make_direction_for_nifty -> extract_orientation_from_nifty should recover
        the original orientation for all 48 valid codes."""
        aff = make_direction_for_nifty(code, [0.5, 1.2, 3.0])
        assert extract_orientation_from_nifty(aff) == code

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_ants_roundtrip(self, code):
        """Simulates what ANTs does when reading the NIfTI affine: convert
        RAS -> LPS, extract direction, and verify the orientation matches."""
        spacing = [0.5, 1.2, 3.0]
        aff = make_direction_for_nifty(code, spacing)
        # ANTs converts RAS affine to LPS by negating rows 0 and 1
        lps_to_ras = np.diag([-1.0, -1.0, 1.0])
        lps_3x3 = lps_to_ras @ aff[:3, :3]
        # Recover direction by dividing out spacing (column norms)
        for col in range(3):
            lps_3x3[:, col] /= np.linalg.norm(lps_3x3[:, col])
        assert extract_orientation_from_ants(lps_3x3) == code


class TestExtractOrientationFromNifti:
    def test_invalid_shape_raises(self):
        with pytest.raises(ValueError, match="3x3 or 4x4"):
            extract_orientation_from_nifty(np.eye(2))

    def test_3x3_input(self):
        """Should accept just the 3x3 rotation-zoom block."""
        aff = make_direction_for_nifty('LSP', [1, 1, 1])
        result = extract_orientation_from_nifty(aff[:3, :3])
        assert result == 'LSP'
