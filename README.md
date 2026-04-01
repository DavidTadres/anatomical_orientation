# anatomical-orientation

Convert intuitive (for David) orientation strings (e.g. `'RIP'`, `'RSA'`) into direction
matrices for neuroimaging data.

Code was developed in snake_brainsss\workflow\dev\20260312-orientation.ipynb with the 
help of Claude.

## Problem

Volumetric imaging data can arrive in many orientations depending on the
preparation. For example, in the Clandinin lab:

- **2-photon recording** (opening the back of the head) gives axes
  x/y/z = L→R, S→I, P→A — orientation **`LSP`**.
![LSP orientation example](docs/images/LSP_example.jpg)
- **IHC / JRC2018 template** (antennal lobes closest to the objective) gives
  axes x/y/z = R→L, S→I, A→P — orientation **`RSA`**.
![RSA orientation example](docs/images/RSA_example.jpg)

We need a consistent way to declare these orientations and convert them into
the direction matrices that NIfTI files and ANTsPy expect.

* Note: I am aware that the orientations of the 2P recording session are not 
perfectly LSP but a bit more from the top. This *should* be ok as we just need 
roughly the right orienation for ants to work properly and not get stuck 
in a local minima.

## Convention

Each letter in an orientation string describes the **"from" direction**

| Letter | Meaning | LPS vector |
|--------|---------|------------|
| R | Right → Left | `[1, 0, 0]` |
| L | Left → Right | `[-1, 0, 0]` |
| A | Anterior → Posterior | `[0, 1, 0]` |
| P | Posterior → Anterior | `[0, -1, 0]` |
| I | Inferior → Superior | `[0, 0, 1]` |
| S | Superior → Inferior | `[0, 0, -1]` |

The resulting matrix follows the **ITK/NIfTI column convention** and is
transposed internally to match **ANTsPy's row convention**.

In other words, the functions return the ANTsPy row convention! 

## Examples

### `'LSP'` — Clandinin lab, 2-photon recording from back of head



```python
>>> from anatomical_orientation import make_direction_3d
>>> make_direction_3d('LSP')
array([[-1.,  0.,  0.],
       [ 0.,  0., -1.],
       [ 0., -1.,  0.]])
```

### `'RSA'` — JRC2018 template (BIFROST NIfTI compliant)

```python
>>> make_direction_3d('RSA')
array([[ 1.,  0.,  0.],
       [ 0.,  0.,  1.],
       [ 0., -1.,  0.]])
```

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

```python
from anatomical_orientation import make_direction_2d, make_direction_3d, make_direction_4d, extract_orientation

# 3D volume — pass a 3-letter orientation string
direction = make_direction_3d('RIP')
>>> array([[ 1.,  0.,  0.],
           [ 0.,  0., -1.],
           [ 0.,  1.,  0.]])

# 2D slice — pass 2 letters, the third axis is derived via cross product
# 'RI' → third axis is 'P', so equivalent to make_direction_3d('RIP')
direction = make_direction_2d('RI')
>>> array([[ 1.,  0.,  0.],
           [ 0.,  0., -1.],
           [ 0.,  1.,  0.]])

# 4D (3D + time) — returns a 4x4 identity with the 3x3 block filled in
direction = make_direction_4d('RIP')
>>> array([[ 1.,  0.,  0.,  0.],
           [ 0.,  0., -1.,  0.],
           [ 0.,  1.,  0.,  0.],
           [ 0.,  0.,  0.,  1.]])

# Get 3 letter orientation
extract_orientation([[ 1.,  0.,  0.],
                    [ 0.,  0.,  1.],
                    [ 0., -1.,  0.]])
>>> 'RSA'

```

## Running tests

```bash
pip install -e ".[test]"
pytest
```
