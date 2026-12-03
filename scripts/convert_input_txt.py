#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Convert an input.txt, which gives each value by the number of its line, to an input.toml with a key for each value.

Without an argument, the script converts input.txt and input-newrun.txt of the current folder. It writes the new file
next to the old file, with .toml in place of .txt, and it keeps the old file. The new file gets the comments of
input-template.toml.
"""

import argparse
import sys
from pathlib import Path

# the number of the lines of input.txt that are not blank and not comments
NUM_VALUE_LINES = 24

# the key of each used value of input.txt, with the type of the value. The index is the number of the line among the
# lines that are not blank and not comments, from 0. The other lines hold values that sn3d does not use.
KEYS_OF_VALUE_LINES: dict[int, list[tuple[str, type]]] = {
    0: [("random_seed", int)],
    1: [("num_timesteps", int)],
    2: [("timestep_start", int), ("timestep_finish", int)],
    3: [("time_start_days", float), ("time_end_days", float)],
    16: [("continue_from_saved", bool)],
    18: [("num_lte_timesteps", int)],
    19: [("grey_optical_depth_threshold", float), ("num_grey_timesteps", int)],
    21: [("num_packet_files", int)],
}


def read_values(inputtxtpath: Path) -> dict[str, str]:
    """Give the value of each key of input.toml, in the spelling of TOML, from the lines of an input.txt."""
    lines = inputtxtpath.read_text(encoding="utf-8").splitlines()
    valuelines = [line.split("#")[0].split() for line in lines if line.strip() and not line.lstrip().startswith("#")]
    if len(valuelines) != NUM_VALUE_LINES:
        msg = f"{inputtxtpath} has {len(valuelines)} lines with values, but an input.txt has {NUM_VALUE_LINES}"
        raise ValueError(msg)
    values: dict[str, str] = {}
    for lineindex, keys in KEYS_OF_VALUE_LINES.items():
        if len(valuelines[lineindex]) < len(keys):
            msg = f"{inputtxtpath}: the value line {lineindex} must hold {len(keys)} values"
            raise ValueError(msg)
        for (key, valuetype), text in zip(keys, valuelines[lineindex], strict=False):
            if valuetype is bool:
                if text not in {"0", "1"}:
                    msg = f"{inputtxtpath}: the value line {lineindex} must hold 0 or 1, not {text}"
                    raise ValueError(msg)
                values[key] = "true" if text == "1" else "false"
            else:
                # int() and float() remove the spellings that TOML does not have, e.g. 008 and 3.
                values[key] = repr(valuetype(text))
    return values


def convert(inputtxtpath: Path) -> Path:
    """Write the input.toml of an input.txt, and give the path of the new file."""
    values = read_values(inputtxtpath)
    tomlpath = inputtxtpath.with_suffix(".toml")
    if tomlpath.exists():
        msg = f"{tomlpath} exists, so the script does not convert {inputtxtpath}"
        raise FileExistsError(msg)
    templatelines = (Path(__file__).resolve().parent / "input-template.toml").read_text(encoding="utf-8").splitlines()
    tomllines: list[str] = []
    for line in templatelines:
        key, equals, valueandcomment = line.partition("=")
        if line.startswith("#") or not equals:
            tomllines.append(line)
            continue
        # the comment stays in its column if the value is short enough
        valuewidth = max(len(valueandcomment.partition("#")[0]) - 1, len(values[key.strip()]) + 2)
        tomllines.append(f"{key}= {values.pop(key.strip()):<{valuewidth}}#{valueandcomment.partition('#')[2]}")
    if values:
        msg = f"input-template.toml has no line for the keys {sorted(values)}"
        raise KeyError(msg)
    tomlpath.write_text("\n".join(tomllines) + "\n", encoding="utf-8")
    return tomlpath


def main() -> int:
    """Convert each given file, and give the status 1 if a file has no conversion."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("inputtxtpaths", nargs="*", type=Path, help="The files to convert. Each name ends with .txt")
    args = parser.parse_args()
    inputtxtpaths: list[Path] = args.inputtxtpaths or [
        path for path in (Path("input.txt"), Path("input-newrun.txt")) if path.is_file()
    ]
    if not inputtxtpaths:
        print("[error] The current folder has no input.txt and no input-newrun.txt", file=sys.stderr)
        return 1
    status = 0
    for inputtxtpath in inputtxtpaths:
        try:
            print(f"{inputtxtpath} -> {convert(inputtxtpath)}")
        except (OSError, ValueError, KeyError) as error:
            print(f"[error] {error}", file=sys.stderr)
            status = 1
    return status


if __name__ == "__main__":
    sys.exit(main())
