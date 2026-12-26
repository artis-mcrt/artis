#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Merge the files of the direction bins into light_curve_res.out, spec_res.out, and specpol_res.out."""

import argparse
import re
import sys
import tempfile
from pathlib import Path

if sys.version_info < (3, 11):  # ruff: ignore[outdated-version-block]
    sys.exit(f"mergeangleres.py needs python3 3.11 or later. This python3 is {sys.version.split()[0]}.")


def resfilepath(basefolder: Path | str, fileprefix: str, abin: int) -> Path:
    """Return the path of the file of one direction bin. The .zst file is the fallback of the plain file."""
    plainpath = Path(basefolder, f"{fileprefix}_res_{abin:02d}.out")
    zstpath = plainpath.with_name(plainpath.name + ".zst")
    return zstpath if not plainpath.is_file() and zstpath.is_file() else plainpath


def get_mabins() -> int:
    """Give the number of direction bins."""
    # one output file per direction bin (MABINS = NPHIBINS * NCOSTHETABINS), with the expected count
    # parsed from the spectrum_lightcurve.h of the source folder that this script belongs to
    spectrum_lightcurve_h = (Path(__file__).resolve().parent.parent / "spectrum_lightcurve.h").read_text(
        encoding="utf-8"
    )
    bincounts = {
        name: int(value)
        for name, value in re.findall(r"constexpr int (NPHIBINS|NCOSTHETABINS) = (\d+);", spectrum_lightcurve_h)
    }
    return bincounts["NPHIBINS"] * bincounts["NCOSTHETABINS"]


def get_input_files(fileprefix: str, mabins: int) -> list[Path]:
    """Return the file of each direction bin of one set, or an empty list if no folder has a file of the set.

    A set with an absent or empty file, or with a mixture of plain and .zst files, gives a ValueError.
    """
    # the files in speclc_angle_res take priority over files in the model folder
    for basefolder in [Path("speclc_angle_res"), Path()]:
        input_files = [resfilepath(basefolder, fileprefix, abin) for abin in range(mabins)]
        if not any(path.is_file() for path in input_files):
            continue
        for path in input_files:
            if not path.is_file() or path.stat().st_size == 0:
                msg = f"{path} is absent or empty."
                raise ValueError(msg)
            if path.suffix != input_files[0].suffix:
                msg = f"The {fileprefix}_res_??.out files in {basefolder} mix plain and .zst files."
                raise ValueError(msg)
        return input_files
    return []


def merge_files(fileprefix: str, input_files: list[Path]) -> None:
    """Join the files of the direction bins into one file in the current folder."""
    plainpath = Path(f"{fileprefix}_res.out")
    zstpath = plainpath.with_suffix(".out.zst")
    outfile, other = (zstpath, plainpath) if input_files[0].suffix == ".zst" else (plainpath, zstpath)
    print(f"Merging {fileprefix}_res_??.out into {outfile}")
    # A sequence of zstd frames is a valid zstd file. Keep the previous file until the last frame is complete.
    with tempfile.TemporaryDirectory(dir=".") as tmpdir:
        combined = Path(tmpdir, outfile.name)
        with combined.open("wb") as fout:
            for path in input_files:
                fout.write(path.read_bytes())
        combined.replace(outfile)
        other.unlink(missing_ok=True)


def main() -> None:
    """Merge each complete set of files of the direction bins, and stop with an error if a set is not complete."""
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    mabins = get_mabins()
    # an error in one set stops only that set, and the exit status then shows the error
    failures: list[str] = []
    for fileprefix in ["light_curve", "spec", "specpol"]:
        try:
            # a spherical model or a build without polarisation can omit a whole set of files
            if input_files := get_input_files(fileprefix, mabins):
                merge_files(fileprefix, input_files)
        except (OSError, ValueError) as err:
            print(f"The script did not merge the {fileprefix} files. {err}", file=sys.stderr)
            failures.append(fileprefix)
    if failures:
        sys.exit(f"The script did not merge these sets: {', '.join(failures)}")


if __name__ == "__main__":
    main()
