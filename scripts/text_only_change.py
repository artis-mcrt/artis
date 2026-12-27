#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Tell if a list of changed files holds only text that no build and no end-to-end test reads.

The script reads the paths from the standard input. Separate the paths with NUL characters, as
`git diff --name-only -z` does, or with newlines. The script prints "true" for a text-only change, and "false"
otherwise. An empty list gives "false". ci.yml uses the result to skip the simulations of a text-only branch.

Each path that is not on the allowlist gives "false". Examples of these paths are:

- a file of tests/, .github/, scripts/, or data/;
- docs/quickstart.md and docs/planning.md, because the kilonova_1d job compares them with the output files of its run;
- the Makefile;
- a C++ file;
- a preset.

Give a rename as two paths, the old path and the new path (git diff --no-renames).
"""

import sys

if sys.version_info < (3, 11):  # ruff: ignore[outdated-version-block]
    sys.exit(f"text_only_change.py needs python3 3.11 or later. This python3 is {sys.version.split()[0]}.")

# these files of the repository root go into no build and into no end-to-end test
TEXT_FILES_IN_REPO_ROOT = frozenset({
    "AGENTS.md",
    "CITATION.cff",
    "CLAUDE.md",
    "CONTRIBUTING.md",
    "LICENSE",
    "README.md",
    "artisoptions_doc.md",
    ".readthedocs.yaml",
})

# the files of the documentation site. ci-checks.yml builds the site for each push
TEXT_FOLDER_PREFIXES = ("docs/",)

# the kilonova_1d job of ci.yml compares these pages with the output files of its run (check_docs.py
# --quickstart-testrun), so a change of one of them needs the simulations
PAGES_THAT_A_TEST_JOB_READS = frozenset({"docs/planning.md", "docs/quickstart.md"})


def is_text_file(path: str) -> bool:
    """Tell if no build and no end-to-end test reads the file at this path of the repository."""
    if path in PAGES_THAT_A_TEST_JOB_READS:
        return False
    return path in TEXT_FILES_IN_REPO_ROOT or path.startswith(TEXT_FOLDER_PREFIXES)


def split_paths(changed_files_text: str) -> list[str]:
    """Split the text of the standard input into paths, at NUL characters if there are some, else at newlines."""
    paths = changed_files_text.split("\0") if "\0" in changed_files_text else changed_files_text.splitlines()
    return [path for path in paths if path]


def main() -> None:
    """Print "true" if each changed file is a text file, and "false" otherwise."""
    changed_paths = split_paths(sys.stdin.read())
    paths_that_need_simulations = [path for path in changed_paths if not is_text_file(path)]
    if not changed_paths:
        print("The list of changed files is empty, so the simulations run.", file=sys.stderr)
    elif paths_that_need_simulations:
        print(f"The simulations run, because these files changed: {paths_that_need_simulations}", file=sys.stderr)
    else:
        print(f"Only text files changed: {changed_paths}", file=sys.stderr)
    print("true" if changed_paths and not paths_that_need_simulations else "false")


if __name__ == "__main__":
    main()
