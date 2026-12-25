#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Wrap the long prose lines of the hand-written pages of docs/ at 120 characters.

The script changes a paragraph or a list item only if one of its lines is longer than the limit. It then fills the
lines of that paragraph or list item again. It does not change these lines:

- a table row, because a table row cannot continue on a second line;
- a heading, a line of a code block, and a line of a display equation;
- an option line of a directive, e.g. ":alt:";
- a line of a block quote, a definition of a link reference, and a target, e.g. "(label)=";
- a line that ends with a backslash, which is a line break of Markdown;
- the content of a directive that holds no prose, e.g. the entries of a toctree;
- a line that has no space at which the script can divide it.

The script does not divide the text of a code span or of an inline equation. Give the pages as arguments, or give no
argument for each page of docs/. docs/options.md is the output of make_options_docs.py, so the script skips it.

The script gives the status 1 when it changes a page, 2 for an incorrect argument or a page that it cannot read, and
0 otherwise.
"""

import argparse
import re
import sys
from pathlib import Path

if sys.version_info < (3, 11):  # ruff: ignore[outdated-version-block]
    sys.exit(f"wrap_docs.py needs python3 3.11 or later. This python3 is {sys.version.split()[0]}.")

REPO_ROOT = Path(__file__).resolve().parent.parent
DOCS_PATH = REPO_ROOT / "docs"
GENERATED_PAGE_NAMES = frozenset({"options.md"})

MAX_LINE_LENGTH = 120

LIST_MARKER_PATTERN = re.compile(r"^(\s*)([-*+]|\d+[.)])\s+")
FENCE_PATTERN = re.compile(r"^\s*(`{3,}|~{3,}|:{3,})")
# the start of a directive with colons, with the name of the directive
COLON_DIRECTIVE_PATTERN = re.compile(r"^\s*:{3,}\{([A-Za-z-]+)\}")
# the directives whose content is prose. The content of each other directive stays as it is, e.g. of a toctree
PROSE_DIRECTIVE_NAMES = frozenset({
    "admonition",
    "attention",
    "caution",
    "danger",
    "error",
    "figure",
    "glossary",
    "hint",
    "important",
    "note",
    "seealso",
    "tip",
    "warning",
})
DIRECTIVE_OPTION_PATTERN = re.compile(r"^\s*:[A-Za-z-]+:(\s|$)")
# a word of a line that Markdown reads as the start of a block, e.g. of a list item or of a heading
# A block quote and a comment of MyST need no space after their first character, so ">=" also starts a block
BLOCK_START_WORD_PATTERN = re.compile(r"^(-+|=+|[*+]|>.*|%.*|\+\+\+.*|#{1,6}|\d+[.)]|\|.*)$")
# a line that is not prose: a block quote, a comment of MyST, a definition of a link reference, a target, the
# underline of a heading, and a line that ends with the backslash of a line break
NOT_PROSE_LINE_PATTERN = re.compile(r"^\s*(>|%|\[[^\]]+\]:\s|\(.+\)=\s*$|=+\s*$|-+\s*$)|\\$")
# a display equation that ends on its first line, with an optional label after it
ONE_LINE_EQUATION_PATTERN = re.compile(r"^\s*\$\$.+\$\$\s*(\([^)]*\))?\s*$")
# the text of a code span or of an inline equation, which must stay on one line
UNBREAKABLE_SPAN_PATTERN = re.compile(r"`[^`]*`|\$[^$]*\$")
# a link with its text and its target. The script keeps a link on one line if the link is not longer than a line
LINK_PATTERN = re.compile(r"\[[^\]\n]*\]\([^)\s]*\)")


def split_into_words(text: str, max_link_length: int) -> list[str]:
    """Give the words of the text. A code span, an inline equation, or a short link with spaces stays in one word."""

    def protect_spaces(span: re.Match[str]) -> str:
        return span.group(0).replace(" ", "\0")

    def protect_spaces_of_short_link(link: re.Match[str]) -> str:
        return protect_spaces(link) if len(link.group(0)) <= max_link_length else link.group(0)

    protected_text = LINK_PATTERN.sub(protect_spaces_of_short_link, UNBREAKABLE_SPAN_PATTERN.sub(protect_spaces, text))
    return [word.replace("\0", " ") for word in protected_text.split()]


def fill_lines(text: str, first_line_prefix: str, continuation_prefix: str) -> list[str]:
    """Give the text as lines of the maximum length, with the prefix of the first line and of each later line."""
    filled_lines: list[str] = []
    current_line = first_line_prefix
    current_line_has_words = False
    for word in split_into_words(text, max_link_length=MAX_LINE_LENGTH - len(continuation_prefix)):
        if not current_line_has_words:
            current_line += word
            current_line_has_words = True
        elif len(current_line) + 1 + len(word) <= MAX_LINE_LENGTH or BLOCK_START_WORD_PATTERN.match(word):
            # a word that starts a block in Markdown stays on the current line, also beyond the limit
            current_line += f" {word}"
        else:
            filled_lines.append(current_line)
            current_line = continuation_prefix + word
    filled_lines.append(current_line)
    return filled_lines


def is_prose_line(line: str) -> bool:
    """Tell if the line is text that the script can fill, and not a table row, a heading, or an option line."""
    stripped_line = line.strip()
    return bool(stripped_line) and not (
        stripped_line.startswith(("|", "#", "<!--", "$$"))
        or DIRECTIVE_OPTION_PATTERN.match(line)
        or NOT_PROSE_LINE_PATTERN.search(line)
    )


def wrap_prose_block(block_lines: list[str]) -> list[str]:
    """Fill each paragraph and each list item of the block that has a line above the maximum length."""
    # a new unit starts at a list marker, and at a change of the indentation that follows no list marker, e.g. from
    # a term of a glossary to its definition
    units: list[list[str]] = []
    for line in block_lines:
        indentation = len(line) - len(line.lstrip())
        starts_unit = not units or LIST_MARKER_PATTERN.match(line) is not None
        if not starts_unit:
            previous_line = units[-1][-1]
            previous_indentation = len(previous_line) - len(previous_line.lstrip())
            previous_line_starts_item = len(units[-1]) == 1 and LIST_MARKER_PATTERN.match(previous_line) is not None
            starts_unit = indentation != previous_indentation and not previous_line_starts_item
        if starts_unit:
            units.append([line])
        else:
            units[-1].append(line)

    wrapped_lines: list[str] = []
    for unit_lines in units:
        if all(len(line) <= MAX_LINE_LENGTH for line in unit_lines):
            wrapped_lines.extend(unit_lines)
            continue
        first_line = unit_lines[0]
        marker_match = LIST_MARKER_PATTERN.match(first_line)
        if marker_match is not None:
            first_line_prefix = marker_match.group(0)
            continuation_prefix = " " * len(first_line_prefix)
        else:
            first_line_prefix = first_line[: len(first_line) - len(first_line.lstrip())]
            continuation_prefix = first_line_prefix
        text = " ".join([first_line[len(first_line_prefix) :].strip(), *(line.strip() for line in unit_lines[1:])])
        wrapped_lines.extend(fill_lines(text, first_line_prefix, continuation_prefix))
    return wrapped_lines


def wrap_page_text(page_text: str) -> str:
    """Give the text of a page with each long prose line filled again."""
    output_lines: list[str] = []
    prose_block: list[str] = []
    open_fence: str | None = None
    in_display_equation = False

    def end_prose_block() -> None:
        if prose_block:
            output_lines.extend(wrap_prose_block(prose_block))
            prose_block.clear()

    for line in page_text.split("\n"):
        fence_match = FENCE_PATTERN.match(line)
        if open_fence is not None:
            # the content of a code block, or of a directive that holds no prose, stays as it is
            if fence_match is not None and fence_match.group(1).startswith(open_fence):
                open_fence = None
            output_lines.append(line)
        elif fence_match is not None:
            end_prose_block()
            fence_characters = fence_match.group(1)
            directive_match = COLON_DIRECTIVE_PATTERN.match(line)
            # the script fills the prose of a directive with colons, e.g. of a note. A fence of colons with no name
            # is the end of such a directive
            holds_prose = fence_characters.startswith(":") and (
                directive_match is None or directive_match.group(1) in PROSE_DIRECTIVE_NAMES
            )
            if not holds_prose:
                open_fence = fence_characters
            output_lines.append(line)
        elif in_display_equation:
            # the equation ends at the line that ends with "$$"
            if line.rstrip().endswith("$$"):
                in_display_equation = False
            output_lines.append(line)
        elif line.strip().startswith("$$"):
            end_prose_block()
            in_display_equation = ONE_LINE_EQUATION_PATTERN.match(line) is None
            output_lines.append(line)
        elif not is_prose_line(line):
            end_prose_block()
            output_lines.append(line)
        else:
            prose_block.append(line)
    end_prose_block()
    return "\n".join(output_lines)


def main() -> int:
    """Wrap the pages, and give the status 1 if a page changed."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pages", nargs="*", type=Path, help="the pages to wrap. The default is each page of docs/")
    args = parser.parse_args()
    page_paths = args.pages or sorted(DOCS_PATH.glob("*.md"))
    for page_path in page_paths:
        if not page_path.is_file():
            parser.error(f"{page_path} is not a file")
    changed_page_count = 0
    for page_path in page_paths:
        if page_path.name in GENERATED_PAGE_NAMES:
            continue
        page_text = page_path.read_text(encoding="utf-8")
        wrapped_text = wrap_page_text(page_text)
        if wrapped_text != page_text:
            page_path.write_text(wrapped_text, encoding="utf-8")
            print(f"wrapped the long lines of {page_path}")
            changed_page_count += 1
    return 1 if changed_page_count else 0


if __name__ == "__main__":
    sys.exit(main())
