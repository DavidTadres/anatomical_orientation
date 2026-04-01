import numpy as np

_label_to_lps = {
    'R': np.array([1, 0, 0]),    # from R → points toward L (+x LPS)
    'L': np.array([-1, 0, 0]),    # from L → points toward R (-x LPS)
    'I': np.array([0, 0, 1]),  # from I → points toward S (+z LPS)
    'S': np.array([0, 0, -1]),    # from S → points toward I (-z LPS)
    'A': np.array([0, 1, 0]),    # from A → points toward P (+y LPS)
    'P': np.array([0, -1, 0]),  # from P → points toward A (-y LPS)
}


def _vec_to_label(v):
    for letter, vec in _label_to_lps.items():
        if np.allclose(v, vec):
            return letter
    raise ValueError(f"Cannot map vector {v} to an orientation letter")


def make_direction_3d(orientation):
    """
    3-char orientation string, e.g. 'RIP'.
    Uses column convention (ITK formal / human intuition).
    !> Transposes internally to match ANTsPy's row convention. <!
    """
    cols = np.array([_label_to_lps[c] for c in orientation], dtype=float)
    return cols.T


def make_direction_2d(orientation):
    """
    2-char orientation string, e.g. 'RI'.
    Derives the out-of-plane (slice) axis automatically from the cross product
    of the two in-plane axis directions.
    Returns a 3x3 ANTsPy direction matrix for embedding in a 4x4 NIfTI affine.

    Example: 'RI' → in-plane axes R ([1,0,0]) and I ([0,0,1]) in LPS,
    cross product = [0,-1,0] → 'P', so full orientation = 'RIP'.
    """
    v0 = _label_to_lps[orientation[0]]
    v1 = _label_to_lps[orientation[1]]
    v2 = np.cross(v0, v1)
    third_letter = _vec_to_label(v2)
    return make_direction_3d(orientation + third_letter)


def make_direction_4d(orientation):
    """Same as make_direction_3d but returns 4x4 matrix for 3D+time volumes."""
    d4 = np.eye(4)
    d4[:3, :3] = make_direction_3d(orientation)
    return d4

def extract_orientation(affine):
    """Does the inverse: Returns a three-letter orientation string from a
    direction matrix (3x3) or affine matrix (4x4)."""
    mat = np.asarray(affine, dtype=float)
    if mat.shape == (4, 4):
        mat = mat[:3, :3]
    elif mat.shape != (3, 3):
        raise ValueError(f"Expected a 3x3 or 4x4 matrix, got {mat.shape}")

    # Normalize each column to get pure direction vectors
    orientation = ''
    for col in range(3):
        v = mat[:, col]
        v = v / np.linalg.norm(v)
        orientation += _vec_to_label(v)
    return orientation
