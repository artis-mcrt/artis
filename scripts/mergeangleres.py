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


def main() -> None:
    """Merge the files of the direction bins in the current folder and in speclc_angle_res."""
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    mabins = get_mabins()
    # A spherical model or a build without polarisation can omit a whole set of files.
    spectra: dict[str, list[Path]] = {}
    for basefolder in [Path(), Path("speclc_angle_res")]:
        if not basefolder.is_dir():
            continue
        for fileprefix in ["light_curve", "spec", "specpol"]:
            input_files = [resfilepath(basefolder, fileprefix, abin) for abin in range(mabins)]
            if not any(path.is_file() for path in input_files):
                continue
            for path in input_files:
                if not path.is_file() or path.stat().st_size == 0:
                    sys.exit(f"{path} is absent or empty. The script cannot merge the direction bins.")
                if path.suffix != input_files[0].suffix:
                    sys.exit(f"The {fileprefix} files in {basefolder} mix plain and .zst files.")
            # As before, the files in speclc_angle_res take priority over files in the model folder.
            spectra[fileprefix] = input_files

    for fileprefix, input_files in spectra.items():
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


if __name__ == "__main__":
    main()
