#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Check that the hand-written tables of docs/ agree with the source.

The script makes three checks:

- the help text of the Makefile, MAKE_OPTION_NAMES of the Makefile, and the table of docs/makeoptions.md have the
  same options;
- each log message that docs/troubleshooting.md quotes is in the source;
- input_parameter_keys of input.cc, the table of docs/inputfiles.md, and scripts/input-template.toml have the same
  keys, each one time, and the template gives each key a value that sn3d accepts.

With the option --quickstart-testrun, the script makes a different check in place of these three. It compares the
values that docs/quickstart.md and docs/planning.md quote for the kilonova_1d test with the output files of a run of
that test. ci.yml gives this option after the test, because the check needs the output files. The script calculates
each value from the output files, which hold six significant digits. The pages must hold the values of the script.

The script gives the status 0 when each check passes, 2 for an incorrect argument, and 1 otherwise.
"""

import argparse
import re
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import tomllib
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DOCS_PATH = REPO_ROOT / "docs"

# a shorter part of a quoted message, e.g. "cell", also occurs by chance in the source
MIN_QUOTED_FRAGMENT_LENGTH = 12

# the form of a value of input.toml for each type of a member of InputParameters, as parse_toml_value() of input.h
# accepts it
TOML_INTEGER_PATTERN = r"-?(0|[1-9][0-9]*)"
TOML_VALUE_PATTERNS = {
    "bool": r"true|false",
    "double": TOML_INTEGER_PATTERN + r"(\.[0-9]+)?([eE][-+]?[0-9]+)?",
    "int": TOML_INTEGER_PATTERN,
    "std::int64_t": TOML_INTEGER_PATTERN,
}

SPEED_OF_LIGHT_KM_PER_S = 299792.458


def find_make_option_differences() -> list[str]:
    """Give a message for each option that the Makefile help, MAKE_OPTION_NAMES, and the page do not all name."""
    makefile = (REPO_ROOT / "Makefile").read_text(encoding="utf-8")
    help_match = re.search(r"^define HELP_TEXT$(.*?)^endef$", makefile, re.MULTILINE | re.DOTALL)
    if help_match is None:
        return ["Makefile: the definition of HELP_TEXT is absent"]
    options_text = help_match.group(1).partition("Options:")[2]
    names_in_help = set(re.findall(r"\b([A-Z_]+)=", options_text))
    names_match = re.search(r"^MAKE_OPTION_NAMES := (.*)$", makefile, re.MULTILINE)
    if names_match is None:
        return ["Makefile: the definition of MAKE_OPTION_NAMES is absent"]
    names_accepted_by_make = set(names_match.group(1).split())
    page = (DOCS_PATH / "makeoptions.md").read_text(encoding="utf-8")
    first_table_cells = re.findall(r"^\| (`.*?) \|", page, re.MULTILINE)
    names_on_page = {name for cell in first_table_cells for name in re.findall(r"`([A-Z_]+)=", cell)}
    return [
        f"the Makefile help and {compared_list} differ on {name}"
        for compared_list, compared_names in (
            ("docs/makeoptions.md", names_on_page),
            ("MAKE_OPTION_NAMES", names_accepted_by_make),
        )
        for name in sorted(names_in_help ^ compared_names)
    ]


def read_source_with_joined_literals() -> str:
    """Give the text of the tracked C++ source of the repository root, with adjacent string literals joined."""
    # git lists no untracked copy, e.g. "sn3d 2.cc" of a cloud sync. ":(glob)" keeps out the files of the subfolders
    listing = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        ["git", "-C", str(REPO_ROOT), "ls-files", ":(glob)*.cc", ":(glob)*.h"],  # ruff: ignore[start-process-with-partial-path]
        capture_output=True,
        text=True,
        check=True,
    )
    source = "\n".join((REPO_ROOT / name).read_text(encoding="utf-8") for name in listing.stdout.split())
    return re.sub(r'"\s*\n\s*"', "", source)


def find_quoted_messages_not_in_source(source: str) -> list[str]:
    """Give a message for each part of a log message of docs/troubleshooting.md that the source does not hold."""
    page = (DOCS_PATH / "troubleshooting.md").read_text(encoding="utf-8")
    quoted_section = re.sub(r"\{term\}`[^`]*`", "", page[page.index("### Warnings that most runs give") :])
    code_spans = (" ".join(code_span.split()) for code_span in re.findall(r"`([^`]*)`", quoted_section))
    errors: list[str] = []
    # a quoted log message has more than one word. A command also has more than one word, and it starts with artistools.
    for quoted_message in (span for span in code_spans if " " in span and not span.startswith("artistools ")):
        for fragment in quoted_message.split("..."):
            stripped_fragment = fragment.strip(" :;.")
            if len(stripped_fragment) >= MIN_QUOTED_FRAGMENT_LENGTH and stripped_fragment not in source:
                errors.append(f"docs/troubleshooting.md quotes text that the source does not hold: {stripped_fragment}")
    return errors


def find_input_key_differences(source: str) -> list[str]:
    """Give a message for each key of input.toml that input.cc, docs/inputfiles.md, and the template do not all hold.

    A second table row or a second template line for a key also gives a message. So does a value of the template that
    sn3d does not accept.
    """
    array_match = re.search(r"input_parameter_keys = .*?\(\{(.*?)\n\}\);", source, re.DOTALL)
    struct_match = re.search(r"struct InputParameters \{(.*?)\n\};", source, re.DOTALL)
    if array_match is None or struct_match is None:
        return ["input.cc: the array input_parameter_keys or the struct InputParameters is absent"]
    members_of_keys = dict(re.findall(r'\.key = "(\w+)",\s*\.member = &InputParameters::(\w+)', array_match.group(1)))
    types_of_members = {
        member: cpp_type
        for cpp_type, member in re.findall(r"^ *([\w:]+) (\w+)\{\};$", struct_match.group(1), re.MULTILINE)
    }
    page = (DOCS_PATH / "inputfiles.md").read_text(encoding="utf-8")
    input_section = page[page.index("## input.toml") : page.index("## model.txt")]
    keys_on_page = re.findall(r"^\| `(\w+)` \| .* \| .* \|$", input_section, re.MULTILINE)
    template = (REPO_ROOT / "scripts" / "input-template.toml").read_text(encoding="utf-8")
    values_in_template = [
        (key, value_text.strip()) for key, value_text in re.findall(r"^(\w+) *=([^#\n]*)", template, re.MULTILINE)
    ]
    keys_of_files = {
        "docs/inputfiles.md": keys_on_page,
        "scripts/input-template.toml": [key for key, _ in values_in_template],
    }
    errors = [
        f"the key {key} of input.toml: input.cc and {name} differ on whether it exists"
        for name, keys in keys_of_files.items()
        for key in sorted(set(members_of_keys) ^ set(keys))
    ]
    errors += [
        f"the key {key} of input.toml: {name} has it {keys.count(key)} times"
        for name, keys in keys_of_files.items()
        for key in sorted(set(keys))
        if keys.count(key) > 1
    ]
    for key, value_text in values_in_template:
        cpp_type = types_of_members.get(members_of_keys.get(key, ""), "")
        if key in members_of_keys and cpp_type not in TOML_VALUE_PATTERNS:
            errors.append(f"the key {key} of input.toml: check_docs.py has no value pattern for its type '{cpp_type}'")
        elif key in members_of_keys and re.fullmatch(TOML_VALUE_PATTERNS[cpp_type], value_text) is None:
            errors.append(f"scripts/input-template.toml: sn3d does not accept the value '{value_text}' of {key}")
    return errors


def read_rows_of_model_folder_file(model_folder: Path, filename: str) -> list[list[str]]:
    """Give the values of each row that is not a comment, from the plain file or from its zstd compressed form."""
    plain_path = model_folder / filename
    file_path = plain_path if plain_path.is_file() else model_folder / f"{filename}.zst"
    if not file_path.is_file():
        msg = f"the test run has no {plain_path} and no {file_path}"
        raise FileNotFoundError(msg)
    # zstdcat writes a plain file without a change, so one command reads both forms. Its messages go to stderr
    file_text = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        ["zstdcat", str(file_path)],  # ruff: ignore[start-process-with-partial-path]
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    ).stdout
    return [line.split() for line in file_text.splitlines() if line.strip() and not line.lstrip().startswith("#")]


def find_quickstart_value_differences(testrun_folder: Path) -> list[str]:
    """Give a message for each value of the kilonova_1d test that a page quotes and the test run does not give.

    The function raises OSError, ValueError, KeyError, or subprocess.CalledProcessError for a test run that it cannot
    read.
    """
    model_rows = read_rows_of_model_folder_file(testrun_folder, "model.txt")
    model_cell_count = int(model_rows[0][0])
    if len(model_rows) < 2 + model_cell_count:
        msg = f"model.txt of {testrun_folder} has fewer than {model_cell_count} cells"
        raise ValueError(msg)
    # the test model is 1D, and the second value of the row of a shell is its outer velocity in km/s
    v_max_km_per_s = float(model_rows[2 + model_cell_count - 1][1])
    v_max_over_c = v_max_km_per_s / SPEED_OF_LIGHT_KM_PER_S

    timestep_rows = read_rows_of_model_folder_file(testrun_folder, "timesteps.out")
    timestep_count = len(timestep_rows)
    timestep_start_days = [float(row[1]) for row in timestep_rows]
    timestep_mid_days = [float(row[2]) for row in timestep_rows]
    # sn3d and artistools take the start of the next timestep as the end of a timestep. The width has rounded digits
    timestep_end_days = [*timestep_start_days[1:], timestep_start_days[-1] + float(timestep_rows[-1][3])]

    def get_timestep_of_time(time_days: float) -> int:
        for timestep in range(timestep_count):
            if timestep_start_days[timestep] <= time_days < timestep_end_days[timestep]:
                return timestep
        msg = f"no timestep of {testrun_folder} holds the time of {time_days} days"
        raise ValueError(msg)

    # the spherical propagation grid of the test gives the range of docs/planning.md with v = v_max
    arrival_time_min_days = timestep_start_days[0] * (1 + v_max_over_c)
    arrival_time_max_days = timestep_end_days[-1] * (1 - v_max_over_c)

    # timestep_finish of input-newrun.toml is the stop timestep of the first job
    input_newrun = tomllib.loads((testrun_folder / "input-newrun.toml").read_text(encoding="utf-8"))
    first_job_stop_timestep = int(input_newrun["timestep_finish"])
    if not 1 <= first_job_stop_timestep <= timestep_count:
        msg = f"input-newrun.toml of {testrun_folder} has the stop timestep {first_job_stop_timestep}"
        raise ValueError(msg)
    first_job_stop_days = timestep_end_days[first_job_stop_timestep - 1]

    # deposition.out has one row for each complete timestep, and artistools check reads the count from it
    complete_timestep_count = len(read_rows_of_model_folder_file(testrun_folder, "deposition.out"))

    # artistools plots the points of the light curve whose midpoint is in the range of the arrival times
    luminosities = [float(row[1]) for row in read_rows_of_model_folder_file(testrun_folder, "light_curve.out")]
    plotted_timesteps = [
        timestep
        for timestep in range(min(len(luminosities), timestep_count))
        if arrival_time_min_days <= timestep_mid_days[timestep] <= arrival_time_max_days
    ]
    if not plotted_timesteps:
        msg = f"light_curve.out of {testrun_folder} has no timestep in the range of the arrival times"
        raise ValueError(msg)
    peak_timestep = max(plotted_timesteps, key=lambda timestep: luminosities[timestep])

    timestep_of_one_day = get_timestep_of_time(1.0)
    timestep_of_five_days = get_timestep_of_time(5.0)
    arrival_time_range = f"from {arrival_time_min_days:.2f} to {arrival_time_max_days:.2f} days"
    first_job_arrival_time_max_days = first_job_stop_days * (1 - v_max_over_c)
    range_of_timestep_of_one_day = (
        f"from {timestep_start_days[timestep_of_one_day]:.2f} to {timestep_end_days[timestep_of_one_day]:.2f} days"
    )
    range_of_timestep_of_five_days = (
        f"from {timestep_start_days[timestep_of_five_days]:.2f} to {timestep_end_days[timestep_of_five_days]:.2f} days"
    )
    expected_texts_of_pages = {
        "quickstart.md": [
            f"Look for {model_cell_count} spherical shells and an outer velocity of about {v_max_km_per_s:.0f} km/s",
            f"Look for {complete_timestep_count} complete timesteps",
            f"gives the range {arrival_time_range}",
            f"The first job stops at {first_job_stop_days:.2f} days",
            f"Its range of arrival times ends at {first_job_arrival_time_max_days:.2f} days",
            f"selects timestep {timestep_of_one_day}, {range_of_timestep_of_one_day}",
            f"The luminosity has a peak near {timestep_mid_days[peak_timestep]:.2f} days",
            f"Each of the {len(plotted_timesteps)} points gives the luminosity",
        ],
        "planning.md": [
            f"gives a range {arrival_time_range}",
            f"A request for 5 days selects timestep {timestep_of_five_days}, {range_of_timestep_of_five_days}",
        ],
    }
    errors: list[str] = []
    for page_name, expected_texts in expected_texts_of_pages.items():
        page_text_on_one_line = " ".join((DOCS_PATH / page_name).read_text(encoding="utf-8").split())
        errors.extend(
            f"docs/{page_name} does not hold this text, which the test run gives: {expected_text}"
            for expected_text in expected_texts
            if expected_text not in page_text_on_one_line
        )
    return errors


def main() -> int:
    """Run the checks, and give the status 1 for a difference."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--quickstart-testrun",
        type=Path,
        metavar="FOLDER",
        help="the model folder of a complete run of the kilonova_1d test, e.g. tests/kilonova_1d_testrun",
    )
    args = parser.parse_args()
    if args.quickstart_testrun is not None:
        if not args.quickstart_testrun.is_dir():
            parser.error(f"{args.quickstart_testrun} is not a folder")
        try:
            errors = find_quickstart_value_differences(args.quickstart_testrun)
        except (OSError, ValueError, IndexError, KeyError, subprocess.CalledProcessError) as error:
            errors = [f"the script cannot read the test run in {args.quickstart_testrun}: {error}"]
    else:
        source = read_source_with_joined_literals()
        errors = [
            *find_make_option_differences(),
            *find_quoted_messages_not_in_source(source),
            *find_input_key_differences(source),
        ]
    for error in errors:
        print(f"[error] {error}", file=sys.stderr)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
