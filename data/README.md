# AthenaK simulations of the binary black hole merger GW150914: CCE waveforms

Gravitational-wave strain at future null infinity from two `AthenaK` simulations targeted to GW150914, described in

> D. Radice, R. Gamba, H. Zhu, A. Rashti, *AthenaK simulations of the binary black hole merger GW150914*, [Class. Quantum Grav. 42 (2025) 185003](https://doi.org/10.1088/1361-6382/adfffa)

The waveforms were computed with Cauchy-characteristic extraction (CCE), transformed to the superrest frame, and include gravitational-wave memory. All modes with 2 ≤ ℓ ≤ 5 and |m| ≤ ℓ are provided.

| File | Base grid | Finest spacing | Samples | Time range |
|---|---|---|---|---|
| `GW150914_N192_CCE_strain.h5` | 192³ | 0.0104 M | 15524 | 0.31 M to 2369.07 M |
| `GW150914_N128_CCE_strain.h5` | 128³ | 0.0156 M | 16334 | 0.31 M to 2492.68 M |

The two simulations differ only in resolution. N128 is the baseline simulation used in the main text of the paper. N192 is the higher-resolution simulation presented in its appendix, and is the one we recommend for most applications. Use the difference between the two to estimate the numerical error.

> **Warning: the grid spacings quoted in the paper are too small by a factor of 2.** The base grid covers [−2048 M, 2048 M]³, so its spacing is 4096 M / N, not 2048 M / N. The correct values are listed below. This affects only the quoted resolutions, not the simulations or the waveforms.
>
> | | N128, paper | N128, correct | N192, paper | N192, correct |
> |---|---|---|---|---|
> | Finest spacing | 0.0078125 M | 0.015625 M | 0.0052083 M | 0.0104167 M |
> | Spacing within r = 200 M | 0.25 M | 0.5 M | not quoted | 0.3333 M |
>
> For the same reason, for N128 there are about 65 grid points across the coordinate diameter of the primary black hole and about 50 across the secondary, not 128.

## Quick start

Reading the data requires only `h5py` and `numpy`. Run this from the folder that contains this README:

```python
import h5py
import matplotlib.pyplot as plt

def read_mode(filename, l, m):
    with h5py.File(filename, "r") as f:
        t, re, im = f[f"Y_l{l}_m{m}.dat"][:].T
    return t, re + 1j * im

for N in (128, 192):
    t, h22 = read_mode(f"GW150914_N{N}_CCE_strain.h5", 2, 2)
    plt.plot(t, h22.real, label=f"N = {N}")

plt.xlabel(r"$u/M$")
plt.ylabel(r"$\mathrm{Re}\, r h_{22}/M$")
plt.legend()
plt.show()
```

To check that you are reading the files correctly: the maximum of |h₂₂| is 0.3894 at t = 2053.3 M for N128, and 0.3893 at t = 2052.0 M for N192.

## File format

Each mode is stored in a dataset called `Y_l{l}_m{m}.dat`, for example `Y_l2_m2.dat` or `Y_l3_m-1.dat`. Each dataset is a double-precision array with one row per time and three columns:

| Column | Content |
|---|---|
| 0 | t/M, retarded time |
| 1 | Re(r h_ℓm / M) |
| 2 | Im(r h_ℓm / M) |

The time column is the same for all modes in a file, and is uniformly spaced with Δt ≃ 0.1526 M. The times of the two files are not identical, so interpolate before subtracting them.

This is the SpEC waveform layout, as written by the [`scri`](https://github.com/moble/scri) package. Simulation parameters and conventions are stored as attributes of the root group. `History.txt` lists the software versions used for the frame transformation.

The files can also be loaded directly with `scri`:

```python
from scri.SpEC import read_from_h5

h = read_from_h5("GW150914_N192_CCE_strain.h5")
h22 = h.data[:, h.index(2, 2)]   # sampled at times h.t
```

## Conventions

- **Units.** G = c = 1, and all quantities are scaled by M, the initial total mass of the binary (the sum of the initial black hole masses).
- **Polarizations.** The strain at distance r is

  h₊ − i h× = (M/r) Σ_ℓm h_ℓm ₋₂Y_ℓm(ι, φ)

  The black holes orbit counterclockwise around the +z axis, and h_ℓm ∝ exp(−imΩt) during the inspiral.
- **Time.** t is approximately the simulation time at the CCE worldtube, minus the worldtube radius of 50 M. The orbital phase of the black holes at simulation time t therefore corresponds, to within about 10 M, to the waveform phase at the same t.
- **Frame.** The waveforms are in the superrest frame of the binary, fixed shortly after the junk radiation using the window 50 M ≤ t ≤ 350 M (`t_0_superrest=200` and `padding_time=150` in `scri`). This was done independently for the two resolutions. No time or phase alignment has been applied.

## Converting to physical units

This example computes the polarizations for a given total mass (in the detector frame), luminosity distance, inclination, and reference phase:

```python
from math import comb, factorial, sqrt, pi
import h5py
import numpy as np

GMSUN_C3 = 4.925490947641267e-6   # G Msun / c^3 [s]
C = 299792458.0                   # speed of light [m/s]
MPC = 3.0856775814913673e22       # megaparsec [m]

def ylm(l, m, iota, phi):
    """Spin-weighted spherical harmonic with s = -2"""
    c, s = np.cos(iota / 2), np.sin(iota / 2)
    norm = sqrt((2*l + 1) / (4*pi) * factorial(l + m) * factorial(l - m)
                / (factorial(l + 2) * factorial(l - 2)))
    d = sum((-1)**k * comb(l + 2, k + 2 - m) * comb(l - 2, k)
            * c**(2*l + m - 2 - 2*k) * s**(2*k + 2 - m)
            for k in range(max(0, m - 2), min(l + m, l - 2) + 1))
    return norm * d * np.exp(1j * m * phi)

def polarizations(filename, mass, distance, iota, phi):
    """mass in Msun, distance in Mpc, angles in rad. Returns t [s], h+, hx"""
    h = 0
    with h5py.File(filename, "r") as f:
        for l in range(2, 6):
            for m in range(-l, l + 1):
                t, re, im = f[f"Y_l{l}_m{m}.dat"][:].T
                h = h + (re + 1j * im) * ylm(l, m, iota, phi)
    h = h * mass * GMSUN_C3 * C / (distance * MPC)
    return t * mass * GMSUN_C3, h.real, -h.imag

t, hp, hc = polarizations("GW150914_N192_CCE_strain.h5",
                          mass=70.0, distance=460.0, iota=2.7, phi=0.0)
```

## Simulation parameters

The initial data follow the `LazEV` (RIT) configuration of [Lovelace et al. (2016)](https://doi.org/10.1088/0264-9381/33/24/244002).

| Parameter | Value |
|---|---|
| Black hole masses | 0.54945 M, 0.45055 M |
| Mass ratio | 1.2195 |
| Dimensionless spins | +0.33, −0.44 (along the orbital angular momentum) |
| Initial coordinate separation | 12.25 M |
| Eccentricity | 8.3 × 10⁻⁴ (N128) |
| Remnant mass | 0.95195 M (N128), 0.95193 M (N192) |
| Remnant dimensionless spin | 0.69191 (N128), 0.69192 (N192) |

The waveforms were obtained with `SpECTRE` (version 2024.09.29) from metric data on a worldtube of radius 50 M, and then transformed to the superrest frame with `scri`. The [tutorial](../README.md) in this repository describes all the steps and includes the input file and the analysis scripts. The files were packaged with [make_release.py](../scripts/cce/make_release.py).

## Known limitations

- **Junk radiation.** Discard the first ~200 M, which are contaminated by the relaxation of the initial data. In this interval the amplitude of some modes exceeds its physical value at merger.
- **Memory.** Because of memory, the strain does not return to zero after the merger, most visibly in the (2,0) mode. Taper or high-pass filter the data before taking Fourier transforms.
- **Numerical noise.** There are noise events in the inspiral, likely caused by reflections at mesh refinement boundaries. They are most visible in the (2,0), (4,0), (4,4), and (5,5) modes, at t ≃ 600–800 M for N128, and at t ≃ 400–500 M and 900–1000 M for N192.
- **Weak modes.** Modes dominated by memory, such as (4,0), are sensitive to the determination of the superrest frame and differ visibly between the two resolutions.
- **Phase error.** Without alignment, the (2,2) phases of the two simulations differ by 0.38 rad at merger.

## Citation

If you use these data, please cite the paper:

```bibtex
@article{Radice:2025GW150914,
    author  = "Radice, David and Gamba, Rossella and Zhu, Hengrui and Rashti, Alireza",
    title   = "{AthenaK simulations of the binary black hole merger GW150914}",
    journal = "Class. Quantum Grav.",
    volume  = "42",
    pages   = "185003",
    year    = "2025",
    doi     = "10.1088/1361-6382/adfffa"
}
```

Please also cite [`SpECTRE`](https://doi.org/10.5281/zenodo.16906840) and [`scri`](https://doi.org/10.5281/zenodo.4041972), which were used to produce the waveforms.

## License

The contents of this folder are released into the public domain under the [CC0 1.0 Universal](LICENSE) dedication. The rest of the repository is distributed under a different [license](../LICENSE). We ask that you cite the paper if you use them.
