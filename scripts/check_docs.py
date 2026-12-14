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

The script gives the status 0 when each check passes, 2 for an incorrect argument, and 1 otherwise.
"""

import argparse
import re
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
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


def main() -> int:
    """Run the checks, and give the status 1 for a difference."""
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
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
