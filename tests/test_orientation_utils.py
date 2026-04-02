import itertools

import numpy as np
import pytest
from anatomical_orientation import (
    extract_orientation,
    extract_orientation_from_nifti,
    make_direction_2d,
    make_direction_3d,
    make_direction_4d,
    make_nifti_affine,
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


class TestMakeNiftiAffine:
    """make_nifti_affine should produce a 4x4 RAS affine that, when read back
    by ANTs (LPS), gives the original orientation string."""

    def test_LSP_shape(self):
        aff = make_nifti_affine('LSP', [0.6528, 0.6528, 1.0])
        assert aff.shape == (4, 4)
        np.testing.assert_array_equal(aff[3, :], [0, 0, 0, 1])

    def test_LSP_values(self):
        aff = make_nifti_affine('LSP', [0.6528, 0.6528, 1.0])
        expected = np.array([
            [ 0.6528,  0.,      0.,     0.],
            [ 0.,      0.,      1.,     0.],
            [ 0.,     -0.6528,  0.,     0.],
            [ 0.,      0.,      0.,     1.],
        ])
        np.testing.assert_array_almost_equal(aff, expected)

    def test_RSA_values(self):
        aff = make_nifti_affine('RSA', [0.6528, 0.6528, 1.0])
        expected = np.array([
            [-0.6528,  0.,      0.,     0.],
            [ 0.,      0.,     -1.,     0.],
            [ 0.,     -0.6528,  0.,     0.],
            [ 0.,      0.,      0.,     1.],
        ])
        np.testing.assert_array_almost_equal(aff, expected)

    def test_origin(self):
        aff = make_nifti_affine('RSA', [1, 1, 1], origin=[10, 20, 30])
        np.testing.assert_array_equal(aff[:3, 3], [10, 20, 30])

    def test_2d_orientation(self):
        aff_2d = make_nifti_affine('RI', [0.5, 0.5])
        aff_3d = make_nifti_affine('RIP', [0.5, 0.5, 1.0])
        np.testing.assert_array_almost_equal(aff_2d, aff_3d)

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_roundtrip_with_extract(self, code):
        """make_nifti_affine -> extract_orientation_from_nifti should recover
        the original orientation for all 48 valid codes."""
        aff = make_nifti_affine(code, [0.5, 1.2, 3.0])
        assert extract_orientation_from_nifti(aff) == code

    @pytest.mark.parametrize("code", ALL_CODES)
    def test_ants_roundtrip(self, code):
        """Simulates what ANTs does when reading the NIfTI affine: convert
        RAS -> LPS, extract direction, and verify the orientation matches."""
        spacing = [0.5, 1.2, 3.0]
        aff = make_nifti_affine(code, spacing)
        # ANTs converts RAS affine to LPS by negating rows 0 and 1
        lps_to_ras = np.diag([-1.0, -1.0, 1.0])
        lps_3x3 = lps_to_ras @ aff[:3, :3]
        # Recover direction by dividing out spacing (column norms)
        for col in range(3):
            lps_3x3[:, col] /= np.linalg.norm(lps_3x3[:, col])
        assert extract_orientation(lps_3x3) == code


class TestExtractOrientationFromNifti:
    def test_invalid_shape_raises(self):
        with pytest.raises(ValueError, match="3x3 or 4x4"):
            extract_orientation_from_nifti(np.eye(2))

    def test_3x3_input(self):
        """Should accept just the 3x3 rotation-zoom block."""
        aff = make_nifti_affine('LSP', [1, 1, 1])
        result = extract_orientation_from_nifti(aff[:3, :3])
        assert result == 'LSP'
