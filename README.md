# Superlattice and Nanocubes Tilted Together (SI Figure S18C)

Energy of the field-aligned rhombohedral superlattice of 16 nm Fe3O4
nanocubes when the lattice is tilted away from the field together with its
nanocubes. This is SI Figure S18C of *In Situ SAXS/WAXS Reveals Competing
Magnetic and van der Waals Interactions in Field- and Temperature-Driven
Assembly of Fe3O4 Nanocubes*.

The lattice at its energy minimum and the geometry conventions come from the
rhombohedral superlattice energy calculation (SI Section S13),
[Rhombohedral_Superlattice-Energy_calculation](https://github.com/ZehanMMM/Rhombohedral_Superlattice-Energy_calculation).
This repository needs only the three lattice parameters of that minimum,
which are written into `cotilt_landscape.py`, and runs on its own.

## Model

The lattice at its minimum (a = 20.35 nm, alpha = 73.7 degrees, cube twist
gamma = -13.5 degrees about the field) and its nanocubes are rotated
together by theta about an axis u(psi) = (0, cos psi, sin psi) perpendicular
to the field B (lab x). The registry of cubes and lattice is kept, so the
van der Waals and steric energies do not change and are not computed. The
common moment direction m is re-minimised at every (theta, psi) against

- Zeeman, -mu B m_x, with mu = Ms L^3
- cubic anisotropy, K1 V (m1^2 m2^2 + m2^2 m3^2 + m3^2 m1^2), with m_i in the cube frame
- dipolar, over the 26-neighbour shell (the S13 convention) or converged over
  a sphere of radius 24 a

with Ms = 285 kA/m (measured), L = 16 nm and T = 298.15 K. At theta = 0 the
cube [111] axis lies along B, and g(1, 1.4, 1) of the superlattice lies along
B at theta = 13.8 degrees (theta_obs).

Cases: B = 0.5 and 0.05 T, K1 = -2.0 x 10^4 J/m^3 (the S13 value) and
-1.1 x 10^4 J/m^3 (bulk magnetite), 26-neighbour and converged dipole,
theta = 0-30 degrees in 1.5 degree steps, psi = 30, 45, 60, 75 and 90
degrees.

## Results

The energy increases monotonically with theta for every case and every psi,
so no tilted orientation is a local minimum. At theta = 13.8 degrees and
psi = 30 degrees, the direction of the observed tilt:

| B (T) | K1 (J/m^3) | dipole | dE (kBT per particle) | moment from B (deg) |
|---|---|---|---|---|
| 0.5 | -2.0 x 10^4 | 26 neighbours | 0.88 | 2.9 |
| 0.5 | -1.1 x 10^4 | 26 neighbours | 0.64 | 2.1 |
| 0.5 | -2.0 x 10^4 | converged | 0.77 | 2.6 |
| 0.05 | -2.0 x 10^4 | 26 neighbours | 0.30 | 10.1 |

The script prints these values, with the remaining cases, at the end of the
run.

## Files

| File | Content |
|---|---|
| `cotilt_landscape.py` | the calculation, writes `outputs/cotilt_landscape.csv` |
| `figure_s18c.py` | SI Figure S18C from the csv |
| `outputs/cotilt_landscape.csv` | dE (kBT per particle, relative to theta = 0) and the moment tilt from B for every case, psi and theta (840 rows) |
| `outputs/Figure_S18C` (.pdf, 600 dpi .tif, .png) | SI Figure S18C: dE against theta for 0.5 T, K1 = -2.0 x 10^4 J/m^3, 26 neighbours, psi = 30 degrees, with the star at B // g(1, 1.4, 1) |

## Reproduce

```bash
pip install -r requirements.txt
python cotilt_landscape.py   # ~6 min
python figure_s18c.py        # seconds
```

Python 3.10 or later with NumPy, SciPy, Matplotlib and Pillow.

## References

1. Bickford, L. R., Jr. Ferromagnetic Resonance Absorption in Magnetite Single Crystals. *Phys. Rev.* **1950**, *78*, 449.
2. Aragón, R. Cubic Magnetic Anisotropy of Nonstoichiometric Magnetite. *Phys. Rev. B* **1992**, *46*, 5334.

## Citation

If this code is used in a publication, cite the associated article and this
repository. Publication details can be added after acceptance.
