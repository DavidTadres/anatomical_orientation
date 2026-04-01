import numpy as np
import pytest
from anatomical_orientation import make_direction_2d, make_direction_3d, make_direction_4d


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
