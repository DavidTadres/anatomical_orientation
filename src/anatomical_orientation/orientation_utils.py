"""
Conversion between image coordinate systems and anatomical coordinate systems.

Two coordinate systems are at play:

1. **Anatomical coordinate system** (patient/subject space)
   - DICOM / ITK / ANTs use **LPS**: Left, Posterior, Superior
   - NIfTI uses **RAS**: Right, Anterior, Superior
   - LPS and RAS differ only in the sign of the first two axes.

2. **Image coordinate system** (voxel layout)
   - Imaging data is a 3D array indexed by (i, j, k) — just array indices
     with no inherent anatomical meaning.
   - A 3-letter orientation code (e.g. 'LSP', 'RSA') declares how each
     voxel axis maps to anatomy.  Each letter names the **origin** of
     that axis: 'L' means i starts at Left and increases toward Right.
   - The orientation code is NOT the anatomical coordinate system.
     'LSP' does not mean "LPS" — it means i starts at L, j at S, k at P.

This module converts image orientation codes into direction matrices
expressed in the LPS anatomical coordinate system (for ANTs) or into
NIfTI affines expressed in the RAS anatomical coordinate system.

For Drosophila / quadruped data we follow the de-facto community mapping:
    Dorsal = Superior,  Ventral = Inferior,
    Anterior = Anterior,  Posterior = Posterior,
    Left = Left,  Right = Right.
"""

import numpy as np

# ---------------------------------------------------------------------------
# Anatomical coordinate system conversion
# ---------------------------------------------------------------------------
_ANATOMICAL_LPS_TO_RAS = np.diag([-1.0, -1.0, 1.0])

# ---------------------------------------------------------------------------
# Image-to-anatomical mapping
#
# Each letter describes the ORIGIN of a voxel axis.  The vector gives the
# direction that axis increases in, expressed in the LPS anatomical
# coordinate system.
#
#   Letter  Origin   Axis increases toward   LPS vector
#   ------  ------   --------------------    ----------
#     R     Right        Left               [+1,  0,  0]
#     L     Left         Right              [-1,  0,  0]
#     A     Anterior     Posterior           [ 0, +1,  0]
#     P     Posterior    Anterior            [ 0, -1,  0]
#     I     Inferior     Superior            [ 0,  0, +1]
#     S     Superior     Inferior            [ 0,  0, -1]
# ---------------------------------------------------------------------------
_IMAGE_AXIS_TO_ANATOMICAL_LPS = {
    'R': np.array([1, 0, 0]),
    'L': np.array([-1, 0, 0]),
    'A': np.array([0, 1, 0]),
    'P': np.array([0, -1, 0]),
    'I': np.array([0, 0, 1]),
    'S': np.array([0, 0, -1]),
}


def _anatomical_lps_vec_to_image_label(v):
    """Map a unit vector in LPS anatomical space back to an image axis label."""
    for letter, vec in _IMAGE_AXIS_TO_ANATOMICAL_LPS.items():
        if np.allclose(v, vec):
            return letter
    raise ValueError(f"Cannot map vector {v} to an orientation letter")


# ---------------------------------------------------------------------------
# Image orientation -> ANTs direction matrix (LPS anatomical coordinates)
# ---------------------------------------------------------------------------

def make_direction_3d_for_ants(orientation):
    """
    Convert a 3-letter image orientation code into a 3x3 direction matrix
    in the LPS anatomical coordinate system, for use with ANTs.

    Each column of the returned matrix is the direction that the
    corresponding voxel axis increases in, expressed in LPS.

    Parameters
    ----------
    orientation : str
        3-character image orientation code (e.g. 'LSP', 'RSA').
        Each letter names the origin of that voxel axis.

    Returns
    -------
    np.ndarray
        3x3 direction matrix in LPS anatomical coordinates.
    """
    cols = np.array(
        [_IMAGE_AXIS_TO_ANATOMICAL_LPS[c] for c in orientation], dtype=float
    )
    return cols.T


def make_direction_2d_for_ants(orientation):
    """
    Convert a 2-letter image orientation code into a 3x3 direction matrix
    in the LPS anatomical coordinate system, for use with ANTs.

    The third (out-of-plane) axis is derived automatically via cross product.

    Parameters
    ----------
    orientation : str
        2-character image orientation code (e.g. 'RI').

    Returns
    -------
    np.ndarray
        3x3 direction matrix in LPS anatomical coordinates.

    Example
    -------
    >>> make_direction_2d_for_ants('RI')   # third axis = 'P', equivalent to 'RIP'
    """
    v0 = _IMAGE_AXIS_TO_ANATOMICAL_LPS[orientation[0]]
    v1 = _IMAGE_AXIS_TO_ANATOMICAL_LPS[orientation[1]]
    v2 = np.cross(v0, v1)
    third_letter = _anatomical_lps_vec_to_image_label(v2)
    return make_direction_3d_for_ants(orientation + third_letter)


def make_direction_4d_for_ants(orientation):
    """
    Same as make_direction_3d_for_ants but returns a 4x4 matrix for 3D+time volumes.

    The upper-left 3x3 block is the LPS direction matrix; the fourth
    row/column is identity (time axis).
    """
    d4 = np.eye(4)
    d4[:3, :3] = make_direction_3d_for_ants(orientation)
    return d4


# ---------------------------------------------------------------------------
# Image orientation -> NIfTI affine (RAS anatomical coordinates)
# ---------------------------------------------------------------------------

def make_direction_for_nifty(orientation, spacing, origin=None):
    """
    Build a 4x4 NIfTI affine from an image orientation code and voxel spacing.

    The affine maps voxel indices (i, j, k) to the RAS anatomical
    coordinate system, as required by the NIfTI format.

    Internally this converts the LPS direction matrix to RAS by negating
    the first two rows (Left->Right, Posterior->Anterior).

    Parameters
    ----------
    orientation : str
        2- or 3-character image orientation code (e.g. 'LSP', 'RSA').
    spacing : sequence of float
        Voxel sizes. Length 2 for 2D (third axis defaults to 1.0),
        length 3 for 3D.
    origin : sequence of float, optional
        Origin in RAS anatomical coordinates. Defaults to (0, 0, 0).

    Returns
    -------
    np.ndarray
        4x4 affine matrix in RAS anatomical coordinates,
        suitable for nibabel Nifti1Image / Nifti2Image.
    """
    spacing = np.asarray(spacing, dtype=float)
    if len(orientation) == 2:
        direction_lps = make_direction_2d_for_ants(orientation)
        if len(spacing) == 2:
            spacing = np.array([spacing[0], spacing[1], 1.0])
    elif len(orientation) == 3:
        direction_lps = make_direction_3d_for_ants(orientation)
    else:
        raise ValueError(f"Orientation must be 2 or 3 characters, got '{orientation}'")

    affine = np.eye(4)
    # Convert direction from LPS anatomical to RAS anatomical, then scale
    affine[:3, :3] = _ANATOMICAL_LPS_TO_RAS @ direction_lps @ np.diag(spacing)
    if origin is not None:
        affine[:3, 3] = np.asarray(origin, dtype=float)
    return affine


# ---------------------------------------------------------------------------
# Direction matrix / affine -> image orientation code
# ---------------------------------------------------------------------------

def extract_orientation_from_nifty(affine):
    """
    Extract the image orientation code from a NIfTI affine (RAS).

    Converts the RAS affine back to LPS anatomical coordinates, then
    reads off the orientation.

    Parameters
    ----------
    affine : array_like
        4x4 NIfTI affine (RAS), or its 3x3 rotation-zoom block.

    Returns
    -------
    str
        3-character image orientation code (e.g. 'LSP', 'RSA').
    """
    mat = np.asarray(affine, dtype=float)
    if mat.shape == (4, 4):
        mat = mat[:3, :3]
    elif mat.shape != (3, 3):
        raise ValueError(f"Expected a 3x3 or 4x4 matrix, got {mat.shape}")

    # Convert from RAS anatomical back to LPS anatomical
    lps_mat = _ANATOMICAL_LPS_TO_RAS @ mat
    return extract_orientation_from_ants(lps_mat)


def extract_orientation_from_ants(direction_matrix):
    """
    Extract the image orientation code from an ANTs direction matrix (LPS).

    Each column of the direction matrix is normalized and mapped back to
    an image axis label.

    Parameters
    ----------
    direction_matrix : array_like
        3x3 direction matrix in LPS anatomical coordinates,
        or a 4x4 matrix (upper-left 3x3 block is used).
        Columns may include spacing (they are normalized internally).

    Returns
    -------
    str
        3-character image orientation code (e.g. 'LSP', 'RSA').
    """
    mat = np.asarray(direction_matrix, dtype=float)
    if mat.shape == (4, 4):
        mat = mat[:3, :3]
    elif mat.shape != (3, 3):
        raise ValueError(f"Expected a 3x3 or 4x4 matrix, got {mat.shape}")

    orientation = ''
    for col in range(3):
        v = mat[:, col]
        v = v / np.linalg.norm(v)
        orientation += _anatomical_lps_vec_to_image_label(v)
    return orientation
