#!/usr/bin/env python3
"""Package a superrest-frame CCE strain file for public release.

The input is the file written by super_rest.py. The modes with ell <= 5 are
copied without modification (no resampling, alignment, tapering, or change of
precision) and metadata are added. This script was used to create the files in
the data folder of this repository. To use it for another simulation, edit the
metadata in COMMON.

Example: make_release.py -N 128 Strain.h5 GW150914_N128_CCE_strain.h5
"""

import argparse
import re
from pathlib import Path

import h5py
import numpy as np

LMAX = 5
MODE = re.compile(r"Y_l(\d+)_m(-?\d+)\.dat")

COMMON = {
    "title": "AthenaK simulations of the binary black hole merger GW150914: CCE strain",
    "authors": "David Radice, Rossella Gamba, Hengrui Zhu, Alireza Rashti",
    "reference": "Class. Quantum Grav. 42 (2025) 185003",
    "reference_doi": "10.1088/1361-6382/adfffa",
    "license": "CC0-1.0",
    "tutorial": "https://github.com/dradice/athenak-tutorial-gw150914",
    "quantity": "r h_lm / M at future null infinity, "
    "h_+ - i h_x = (M/r) sum_lm h_lm {-2}Y_lm",
    "columns": "t/M, Re(h_lm), Im(h_lm)",
    "units": "G = c = M = 1, M = initial total mass",
    "ell_min": 2,
    "ell_max": LMAX,
    "cce_worldtube_radius": 50.0,
    "cce_code": "SpECTRE CharacteristicExtract 2024.09.29",
    "bms_frame": "superrest",
    "superrest_t_0": 200.0,
    "superrest_padding_time": 150.0,
    # Initial data parameters
    "initial_separation": 12.25,
    "initial_mass1": 0.54945,
    "initial_mass2": 0.45055,
    "initial_dimensionless_spin1": [0.0, 0.0, 0.33],
    "initial_dimensionless_spin2": [0.0, 0.0, -0.44],
}


def software_versions(history):
    """Package versions from scri's history, without host name and paths."""
    return re.findall(r"^# (\w+)\.__version__ = (\S+)$", history, re.M)


def convert(source, target, resolution):
    with h5py.File(source, "r") as src, h5py.File(target, "w") as dst:
        for key, value in src.attrs.items():
            dst.attrs[key] = value
        for key, value in COMMON.items():
            dst.attrs[key] = value
        dst.attrs["base_grid_points"] = resolution
        dst.attrs["finest_grid_spacing"] = 4096.0 / resolution / 2**11

        versions = software_versions(src["History.txt"].asstr()[()])
        assert versions
        history = [
            "# Superrest-frame strain computed with scri from SpECTRE CCE output,",
            f"# restricted to ell <= {LMAX}.",
        ] + [f"# {name}.__version__ = {ver}" for name, ver in versions]
        dst["History.txt"] = "\n".join(history) + "\n"

        for ell in range(2, LMAX + 1):
            for m in range(-ell, ell + 1):
                name = f"Y_l{ell}_m{m}.dat"
                dset = dst.create_dataset(
                    name,
                    data=src[name][:],
                    compression="gzip",
                    compression_opts=9,
                    shuffle=True,
                )
                for key, value in src[name].attrs.items():
                    dset.attrs[key] = value


def verify(source, target):
    """Check that the release is an exact copy of the ell <= LMAX modes."""
    with h5py.File(source, "r") as src, h5py.File(target, "r") as dst:
        want = {k for k in src if MODE.match(k) and int(MODE.match(k)[1]) <= LMAX}
        have = {k for k in dst if MODE.match(k)}
        assert want == have and len(have) == (LMAX + 1) ** 2 - 4
        time = dst["Y_l2_m2.dat"][:, 0]
        assert np.all(np.diff(time) > 0)
        for name in have:
            ell, m = map(int, MODE.match(name).groups())
            data = dst[name][:]
            assert (dst[name].attrs["ell"], dst[name].attrs["m"]) == (ell, m)
            assert data.dtype == np.float64 and np.all(np.isfinite(data))
            assert np.array_equal(data, src[name][:])
            assert np.array_equal(data[:, 0], time)
    print(f"{target}: {len(have)} modes, {time.size} samples, "
          f"t = {time[0]:.4f} ... {time[-1]:.4f}, identical to source")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("input", type=Path, help="strain file written by super_rest.py")
    parser.add_argument("output", type=Path, help="file to create")
    parser.add_argument(
        "-N",
        "--resolution",
        type=int,
        required=True,
        help="number of base grid points in each direction (nx1)",
    )
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"{args.output} already exists")
    convert(args.input, args.output, args.resolution)
    verify(args.input, args.output)
