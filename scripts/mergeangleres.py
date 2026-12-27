#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Merge the files of the direction bins into light_curve_res.out, spec_res.out, and specpol_res.out."""

import argparse
import re
import sys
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


def merge_direction_bins(fileprefix: str, mabins: int) -> None:
    """Merge the files of all direction bins of one type, e.g. spec, into one file in the current folder."""
    # an old model folder can hold the files at its top level. The files in speclc_angle_res take priority
    for basefolder in [Path("speclc_angle_res"), Path()]:
        if any(basefolder.glob(f"{fileprefix}_res_[0-9][0-9].out*")):
            break
    else:
        # e.g. a 1D model, or specpol without POL_ON
        return

    input_files = [resfilepath(basefolder, fileprefix, abin) for abin in range(mabins)]
    if incomplete_files := [path for path in input_files if not path.is_file() or path.stat().st_size == 0]:
        msg = f"{len(incomplete_files)} of {mabins} files are missing or empty, e.g. {incomplete_files[0]}."
        raise ValueError(msg)
    # The merged file gets the form of the input files: plain, or zstd compressed. A join of
    # zstd frames is a valid zstd file, so the bytes of the files go together unchanged.
    compressed = input_files[0].suffix == ".zst"
    if any((input_file.suffix == ".zst") != compressed for input_file in input_files):
        msg = f"The {fileprefix}_res_??.out files in {basefolder} mix plain and .zst files."
        raise ValueError(msg)

    plainpath = Path(f"{fileprefix}_res.out")
    zstpath = Path(f"{fileprefix}_res.out.zst")
    outfile, stale_file = (zstpath, plainpath) if compressed else (plainpath, zstpath)
    print(f"Merging {fileprefix}_res_??.out into {outfile}")
    # the rename puts a complete file at the name in one step
    partial_file = Path(f"{outfile}.tmp")
    with partial_file.open("wb") as fout:
        for input_file in input_files:
            fout.write(input_file.read_bytes())
    partial_file.replace(outfile)
    stale_file.unlink(missing_ok=True)


def main() -> None:
    """Merge the files of the direction bins of each type."""
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    mabins = get_mabins()
    # an error in one type stops only that type, and the exit status then shows the error
    failures: list[str] = []
    for fileprefix in ["light_curve", "spec", "specpol"]:
        try:
            merge_direction_bins(fileprefix, mabins)
        except (OSError, ValueError) as err:
            print(f"The script did not merge the {fileprefix} files. {err}", file=sys.stderr)
            failures.append(fileprefix)
    if failures:
        sys.exit(f"The script did not merge the files of these types: {', '.join(failures)}")


if __name__ == "__main__":
    main()
