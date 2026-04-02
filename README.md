# anatomical-orientation

Convert image orientation codes (e.g. `'LSP'`, `'RSA'`) into direction matrices
and NIfTI affines for neuroimaging data.

Code was developed in snake_brainsss\workflow\dev\20260312-orientation.ipynb with the
help of Claude.

* Note: Our spacing is in um, NOT mm which is standard for medical imaging. See end of 
this document for reasoning.

## Two coordinate systems

In the imaging world we can think of 3 different coordinate systems as explained here:
(see [Slicer: Coordinate systems](https://www.slicer.org/wiki/Coordinate_systems)):

On the left we have *world* coordinate system, in the center is the *anatomical*
coordinate system and the right we have the *imaging* coordinate system.
![Coordinate systems overview](docs/images/coordinate_systems_overview.png)

Here, we only have to worry about the **anatomical** and the **imaging** coordinate
system.

### 1. Anatomical coordinate system (patient/subject space)

A coordinate system defined by anatomical directions of the subject.
Two conventions exist:

| Convention | x+ | y+ | z+ | Used by |
|---|---|---|---|---|
| **LPS** | Left | Posterior | Superior | [DICOM](https://dicom.innolitics.com/ciods/ct-image/image-plane/00200037), [ITK](https://slicer.readthedocs.io/en/latest/user_guide/coordinate_systems.html), [ANTs](https://github.com/ANTsX/ANTsPy/wiki/ANTs-transform-concepts-and-file-formats) |
| **RAS** | Right | Anterior | Superior | [NIfTI](https://nipy.org/nibabel/nifti_images.html), [nibabel](https://nipy.org/nibabel/coordinate_systems.html), [FreeSurfer](https://surfer.nmr.mgh.harvard.edu/fswiki/CoordinateSystems) |

LPS and RAS differ only in the sign of the first two axes
([Slicer: Coordinate systems](https://www.slicer.org/wiki/Coordinate_systems)).

For Drosophila and other non-human data we follow the de-facto community
mapping used by
[Allen CCF](https://pmc.ncbi.nlm.nih.gov/articles/PMC8152789/),
[BrainGlobe](https://brainglobe.info/documentation/brainglobe-atlasapi/index.html),
and [Waxholm Space](https://pmc.ncbi.nlm.nih.gov/articles/PMC2930145/).
For Drosophila anatomy terminology see
[Wikipedia: Anatomical terms — Insects](https://en.wikipedia.org/wiki/Anatomical_terms_of_location#Insects):

| Animal axis | Maps to | Rationale |
|---|---|---|
| Dorsal | Superior | Both point "up" relative to the brain |
| Ventral | Inferior | Both point "down" relative to the brain |
| Anterior / Rostral | Anterior | Both point toward the front |
| Posterior / Caudal | Posterior | Both point toward the back |
| Left / Right | Left / Right | Same |

### 2. Image coordinate system (voxel layout)

Imaging data is stored as a 3D array indexed by **(i, j, k)** — these are
just array indices with no inherent anatomical meaning. The anatomical
meaning comes entirely from the direction matrix or affine that maps
(i, j, k) onto the anatomical coordinate system.

A **3-letter orientation code** declares how each voxel axis maps to anatomy.
Each letter names the **origin** (starting point) of that axis:

| Letter | Origin | Axis increases toward |
|---|---|---|
| R | Right | Left |
| L | Left | Right |
| A | Anterior | Posterior |
| P | Posterior | Anterior |
| I | Inferior | Superior |
| S | Superior | Inferior |

**The image orientation code is NOT the anatomical coordinate system.**
`'LSP'` does not mean "LPS rearranged" — it means:
- **i** starts at **L**eft, increases toward Right
- **j** starts at **S**uperior, increases toward Inferior
- **k** starts at **P**osterior, increases toward Anterior

This library converts image orientation codes into matrices expressed in
the anatomical coordinate system — LPS for ANTs, or RAS for NIfTI.

## Problem examples

Volumetric imaging data can arrive in many orientations depending on the
preparation. For example, in the Clandinin lab:

- **2-photon recording** (opening the back of the head) gives axes
  i = L->R, j = S->I, k = P->A — image orientation **`LSP`**.
![LSP orientation example](docs/images/LSP_example.jpg)
- **IHC / JRC2018 template** (antennal lobes closest to the objective) gives
  axes i = R->L, j = S->I, k = A->P — image orientation **`RSA`**.
![RSA orientation example](docs/images/RSA_example.jpg)

We need a consistent way to declare these different *imaging* parameters
and make sure everything ends up in the same *anatomical* space. This 
is complicated by us using both nifty/nibabel which uses RAS+ and ants that
used LPS+. 

* Note: I am aware that the orientations of the 2P recording session are not
perfectly LSP but a bit more from the top. This *should* be ok as we just need
roughly the right orientation for ANTs to work properly and not get stuck
in a local minimum.

## Installation

From GitHub:

```bash
pip install git+https://github.com/davidtadres/anatomical_orientation.git
```

Local editable install (useful when developing alongside other repos):

```bash
pip install -e /path/to/anatomical_orientation
```

## Usage

### For ANTs (LPS anatomical coordinate system)

Use `make_direction_3d_for_ants` / `make_direction_2d_for_ants` / `make_direction_4d_for_ants` to get
direction matrices for `image.set_direction()`:

```python
from anatomical_orientation import make_direction_3d_for_ants, make_direction_2d_for_ants

# 3D volume
make_direction_3d_for_ants('LSP')
>>> array([[-1.,  0.,  0.],
           [ 0.,  0., -1.],
           [ 0., -1.,  0.]])

# 2D slice — third axis derived via cross product
# 'RI' -> third axis is 'P', equivalent to 'RIP'
make_direction_2d_for_ants('RI')
>>> array([[ 1.,  0.,  0.],
           [ 0.,  0., -1.],
           [ 0.,  1.,  0.]])
```

### For NIfTI (RAS anatomical coordinate system)

Use `make_direction_for_nifty` to build a 4x4 affine for nibabel. The LPS-to-RAS
conversion is handled internally:

```python
from anatomical_orientation import make_direction_for_nifty

make_direction_for_nifty('LSP', spacing=[0.6528, 0.6528, 1.0])
>>> array([[ 0.6528,  0.    ,  0.    ,  0.    ],
           [ 0.    ,  0.    ,  1.    ,  0.    ],
           [ 0.    , -0.6528,  0.    ,  0.    ],
           [ 0.    ,  0.    ,  0.    ,  1.    ]])
```

### Extracting orientation from existing data

```python
from anatomical_orientation import extract_orientation_from_ants, extract_orientation_from_nifty

# From an ANTs direction matrix (LPS)
extract_orientation_from_ants([[ 1.,  0.,  0.],
                               [ 0.,  0.,  1.],
                               [ 0., -1.,  0.]])
>>> 'RSA'

# From a NIfTI affine (RAS) — handles the RAS-to-LPS conversion internally
import nibabel as nib
img = nib.load('my_file.nii.gz')
extract_orientation_from_nifty(img.affine)
>>> 'LSP'
```

## References

- [Slicer: Coordinate systems](https://www.slicer.org/wiki/Coordinate_systems) —
  clear explanation of anatomical vs. image coordinate systems
- [dcm2nii: Spatial Coordinates](https://www.nitrc.org/plugins/mwiki/index.php/dcm2nii:MainPage#Spatial_Coordinates)
- [DICOM patient orientation](https://dicom.innolitics.com/ciods/12-lead-ecg/general-series/00102210)
- [nibabel: Coordinate systems](https://nipy.org/nibabel/coordinate_systems.html)

## Spacing units: um vs mm

Both NIfTI and DICOM store spatial measurements (pixel spacing, slice thickness,
origin, etc.) in **millimeters**. ANTs, being an ITK-based tool, follows the same
convention. Our microscopy data, however, has spacing in **micrometers** (e.g.
0.38 um). We currently pass um values directly to both ANTs and NIfTI, meaning
our files technically claim spacing in mm when it is actually um — off by 1000x.

### Why we stay with um for now

Switching to mm would require converting every spacing value across the entire
pipeline. At our resolution (0.38 um = 0.00038 mm) there is a risk of subtle
floating-point issues, especially since image data is stored as float32 (~7
significant digits). While the affine/spacing metadata is stored as float64
internally by both ITK/ANTs and nibabel, the small mm values could interact
poorly with tools or code that use fixed epsilon comparisons or single-precision
intermediates. The chance of introducing hard-to-find bugs during a bulk
conversion is non-trivial, so for now we keep everything in um and accept the
deviation from convention.

### Recommended approach for future mm conversion

The safest way to switch to mm is to convert spacing **once, at the I/O
boundary** — i.e. in `io_utils.py` where spacing enters ANTs or NIfTI:

1. In `load_ants_image`, after reading spacing from `scan.json`, divide by 1000
   before calling `image.set_spacing()`.
2. In `save_nifty`, when `spacing` is passed directly (not via `affine`), divide
   by 1000 before passing it to `make_direction_for_nifty`.
3. In `nifty_affine_from_ants_image`, no change is needed — it reads spacing
   from the ANTs image, so if step 1 is done correctly the affine will already
   be in mm.
4. Hardcoded spacing values elsewhere in the codebase (e.g. in
   `alignment_utils.py`, `explosion_plot.py`) would also need the `/1000`
   conversion.

A simple constant `UM_TO_MM = 1e-3` applied at each conversion point keeps
`scan.json` and all internal variables in um (matching the instrument) and only
converts at the file-format boundary.

### Alternative: convert at the source

Another approach is to introduce the um-to-mm conversion in
`brukerbridge/brukerbridge/tiff_to_nii.py`, which is where the initial NIfTI
files are created from raw TIFF data. If spacing is written in mm from the very
start, then every downstream consumer (`io_utils.py`, ANTs, nibabel) would
automatically receive mm values without any further changes. This has the
advantage of fixing the problem at its root but requires careful validation of
all existing data and any code paths that read spacing from `scan.json` or other
sources independently of the NIfTI files.

## Running tests

```bash
pip install -e ".[test]"
pytest
```
