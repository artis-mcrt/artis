#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Convert an input.txt, which gives each value by the number of its line, to an input.toml with a key for each value.

Without an argument, the script converts input.txt and input-newrun.txt of the current folder. It writes each new file
next to the old file, with .toml in place of .txt and with the comments of input-template.toml. Then it adds .converted
to the name of each old file, so that no program reads a file that is out of date. An error in one file stops the
script before it changes a file.
"""

import argparse
import re
import sys
from pathlib import Path

# the number of the lines of input.txt that are not blank and not comments
NUM_VALUE_LINES = 24

# the key of each used value of input.txt, with the type of the value. The index is the number of the line among the
# lines that are not blank and not comments, from 0. The other lines hold values that sn3d does not use.
# sn3d tells the user to run this script, and the python3 of a cluster can be old. Thus each annotation that Python
# evaluates is a string, and no call needs a new version, e.g. zip() with strict.
KEYS_OF_VALUE_LINES: "dict[int, list[tuple[str, type]]]" = {
    0: [("random_seed", int)],
    1: [("num_timesteps", int)],
    2: [("timestep_start", int), ("timestep_finish", int)],
    3: [("time_start_days", float), ("time_end_days", float)],
    16: [("continue_from_saved", bool)],
    18: [("num_lte_timesteps", int)],
    19: [("grey_optical_depth_threshold", float), ("num_grey_timesteps", int)],
    21: [("num_packet_files", int)],
}

# the two parameter files of a model folder. The old sn3d used the second file when the first file was absent.
PARAMETER_FILE_NAMES = ("input.txt", "input-newrun.txt")


def read_values(input_txt_path: Path) -> "dict[str, str]":
    """Give the value of each key of input.toml, in the spelling of TOML, from the lines of an input.txt."""
    # the old sn3d read bytes, divided the lines only at a line feed, and knew only these three blank characters
    lines = input_txt_path.read_bytes().decode("latin-1").split("\n")
    texts_before_comments = [line.split("#")[0].strip(" \t\r") for line in lines]
    value_lines = [re.split(r"[ \t\r]+", text) for text in texts_before_comments if text]
    if len(value_lines) < NUM_VALUE_LINES:
        msg = f"the file has {len(value_lines)} lines with values, but an input.txt has {NUM_VALUE_LINES}"
        raise ValueError(msg)
    values: dict[str, str] = {}
    for line_index, keys in KEYS_OF_VALUE_LINES.items():
        if len(value_lines[line_index]) < len(keys):
            msg = f"the value line {line_index} must hold {len(keys)} values"
            raise ValueError(msg)
        for value_index, (key, value_type) in enumerate(keys):
            text = value_lines[line_index][value_index]
            try:
                # the old sn3d read the flag as an integer
                value = int(text) if value_type is bool else value_type(text)
            except ValueError as error:
                msg = f"the value line {line_index}: {error}"
                raise ValueError(msg) from None
            if value_type is not bool:
                # int() and float() remove the spellings that TOML does not have, e.g. 008 and 3.
                values[key] = repr(value)
            elif value in {0, 1}:
                values[key] = "true" if value == 1 else "false"
            else:
                msg = f"the value line {line_index} must hold 0 or 1, not {text}"
                raise ValueError(msg)
    return values


def get_toml_text(input_txt_path: Path) -> "tuple[str, list[str]]":
    """Give the text of the input.toml of an input.txt, and the keys that keep the value of input-template.toml.

    The text has the lines of input-template.toml with the values of input.txt. A key of the template that is newer
    than input.txt has no value there, so it keeps the value of the template.
    """
    values = read_values(input_txt_path)
    template_lines = (Path(__file__).resolve().parent / "input-template.toml").read_text(encoding="utf-8").splitlines()
    toml_lines: list[str] = []
    keys_with_template_value: list[str] = []
    for line in template_lines:
        key_text, equals_sign, value_and_comment = line.partition("=")
        key = key_text.strip()
        if line.startswith("#") or not equals_sign:
            toml_lines.append(line)
        elif key not in values:
            toml_lines.append(line)
            keys_with_template_value.append(key)
        else:
            value = values.pop(key)
            template_value, hash_sign, comment = value_and_comment.partition("#")
            # the comment stays in its column if the value is short enough
            value_width = max(len(template_value) - 1, len(value) + 2)
            toml_lines.append(f"{key_text}= {value:<{value_width}}{hash_sign}{comment}".rstrip())
    if values:
        msg = f"input-template.toml has no line for the keys {sorted(values)}"
        raise ValueError(msg)
    return "\n".join(toml_lines) + "\n", keys_with_template_value


def check_paths(input_txt_path: Path, input_txt_paths: "list[Path]") -> None:
    """Raise an error if the script must not convert this file."""
    if input_txt_path.suffix != ".txt":
        msg = "the name of the file must end with .txt"
        raise ValueError(msg)
    compressed_path = Path(f"{input_txt_path}.zst")
    if compressed_path.exists():
        msg = f"{compressed_path} exists. Decompress it with zstd -d --rm, or remove it"
        raise ValueError(msg)
    for new_path in (input_txt_path.with_suffix(".toml"), Path(f"{input_txt_path}.converted")):
        if new_path.exists():
            msg = f"{new_path} exists, and the script replaces no file. Remove the file that is not correct"
            raise ValueError(msg)
    if input_txt_path.name in PARAMETER_FILE_NAMES:
        resolved_paths = {path.resolve() for path in input_txt_paths}
        for name in PARAMETER_FILE_NAMES:
            other_path = input_txt_path.with_name(name)
            other_file_exists = other_path.is_file() or Path(f"{other_path}.zst").is_file()
            if other_file_exists and other_path.resolve() not in resolved_paths:
                # an old sn3d starts a new simulation from input-newrun.txt if input.txt has a different name
                msg = f"{other_path} is in the same folder. Give the two files to one call of the script"
                raise ValueError(msg)


def main() -> int:
    """Convert the given files, and give the status 1 if a file has an error."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input_txt_paths", nargs="*", type=Path, help="The files to convert. Each name ends with .txt")
    args = parser.parse_args()
    input_txt_paths = args.input_txt_paths or [
        Path(name) for name in PARAMETER_FILE_NAMES if Path(name).is_file() or Path(f"{name}.zst").is_file()
    ]
    if not input_txt_paths:
        print("[error] The current folder has no input.txt and no input-newrun.txt", file=sys.stderr)
        return 1
    toml_texts: dict[Path, tuple[str, list[str]]] = {}
    errors: list[str] = []
    for input_txt_path in input_txt_paths:
        try:
            check_paths(input_txt_path, input_txt_paths)
            toml_texts[input_txt_path] = get_toml_text(input_txt_path)
        except (OSError, ValueError) as error:
            errors.append(f"{input_txt_path}: {error}")
    if errors:
        for error_text in errors:
            print(f"[error] {error_text}", file=sys.stderr)
        print("[error] The script changed no file", file=sys.stderr)
        return 1
    for input_txt_path, (toml_text, _) in toml_texts.items():
        input_txt_path.with_suffix(".toml").write_text(toml_text, encoding="utf-8")
    # each old file keeps its name until every new file is complete
    for input_txt_path, (_, keys_with_template_value) in toml_texts.items():
        input_toml_path = input_txt_path.with_suffix(".toml")
        converted_path = Path(f"{input_txt_path}.converted")
        input_txt_path.rename(converted_path)
        print(f"{input_toml_path} has the values of {input_txt_path}, which is now {converted_path}")
        for key in keys_with_template_value:
            print(f"  {key} has the value of input-template.toml, because {input_txt_path} does not give it")
    return 0


if __name__ == "__main__":
    sys.exit(main())
