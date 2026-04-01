"""
Problem: We want an intuitive description to describe orientation of data.

For example, when I open the back of the head of a fly and record a volumetric
stack the data we get is: x/y/z = L->R, I->S, P->A.

This should be called LIP!

Another dataset might come from IHC with antennal lobes closest to the objectiong and
we'll have x/y/z = L->R, I->S, A->P.

This should be called LIA to be consistent.

Claude suggested this workaround

Usage:
# x=R→L, y=I→S, z=A→P
make_direction('RIA')
# array([[1, 0, 0],
#        [0, 0, 1],
#        [0, 1, 0]])   ← RIA

# x=R→L, y=I→S, z=P→A
make_direction('RIP)
# array([[ 1, 0, 0],
#        [ 0, 0, 1],
#        [ 0,-1, 0]])   ← RIP
"""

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
