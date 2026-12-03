#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Write docs/options.md and the comparison table of docs/presets.md.

The sources are artisoptions_doc.md, the presets, and option_rules.h.

artisoptions_doc.md holds one fenced C++ block. The block has a group marker of the form "// --- Name ---", and then
for each option a comment block and a declaration. This script turns each group into a section of the page, and each
option into a subsection with its type, its description, and the value of each preset. A comment block with no
declaration after it becomes a note at the top of its section. A summary at the top of the page has one table for each
group, with the first sentence and the preset values of each option. In the descriptions, the notes, and the summary,
the name of another option is a link to its subsection.

option_rules.h holds the static_assert rules between the options. The subsection of an option lists the message of
each rule whose condition names the option. In the message, the name of another option is a link to its subsection. A
message that leaves out an option of its condition stops the script, and so does a rule that names no option. An #if
block also stops the script, because the page cannot show the condition of the block.

The script reads the presets that the repository tracks, so an untracked preset of your own stays out of the page.
It also checks that the presets and artisoptions_doc.md name the same options, in both directions. An option that the
doc does not describe, and an option that a preset does not declare, both stop the script. Both checks cover every
tracked preset, also a preset that PRESETS_NOT_ON_PAGE keeps off the page.

The script gives the status 0 when it wrote the page or when the page was already current, 2 for an incorrect
argument, and 1 for all other errors. The pre-commit hook fails when the script changes the page, so that the commit
holds the new content.
"""

import argparse
import re
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import typing as t
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DOC_PATH = REPO_ROOT / "artisoptions_doc.md"
RULES_PATH = REPO_ROOT / "option_rules.h"
PAGE_PATH = REPO_ROOT / "docs" / "options.md"
PRESETS_PAGE_PATH = REPO_ROOT / "docs" / "presets.md"
PRESET_TABLE_BEGIN = "<!-- begin the table that scripts/make_options_docs.py writes -->"
PRESET_TABLE_END = "<!-- end the table that scripts/make_options_docs.py writes -->"
# a longer value, e.g. the body of a function option, gets a code block in a subsection and "see the option" in a table
MAX_INLINE_PRESET_VALUE_LENGTH = 40

# the presets that the page leaves out, because they are work in progress and their values will change
PRESETS_NOT_ON_PAGE = ("kilonova_nlte",)

GROUP_PATTERN = re.compile(r"^// --- (.+?) ---$")
COMMENT_PATTERN = re.compile(r"^\s*//(.*)$")
DECLARATION_PATTERN = re.compile(r"^constexpr\s+(.+?)\s*\b([A-Z][A-Z0-9_]*)\b\s*(\([^)]*\))?\s*;$")
# the name of an option of a preset, before its value, its body, or its semicolon
PRESET_OPTION_PATTERN = re.compile(r"^constexpr\s+.*?\b([A-Z][A-Z0-9_]*)\b\s*[(;={]", re.MULTILINE)
STRING_LITERAL_PATTERN = re.compile(r'"((?:[^"\\]|\\.)*)"')
# a comment marker inside a string literal is text, so the pattern takes each string literal as a whole
CXX_STRING_OR_COMMENT_PATTERN = re.compile(rf"{STRING_LITERAL_PATTERN.pattern}|//[^\n]*|/\*.*?\*/", re.DOTALL)
CXX_ESCAPE_SEQUENCE_PATTERN = re.compile(r"\\(.)")
STATIC_ASSERT_PATTERN = re.compile(r"\bstatic_assert\s*\(")
CONDITIONAL_DIRECTIVE_PATTERN = re.compile(r"^[ \t]*#[ \t]*(?:if|elif|else)\w*\b.*$", re.MULTILINE)
RULES_INCLUDE_GUARD = "#ifndef OPTION_RULES_H"
MARKDOWN_MARKUP_CHARACTER_PATTERN = re.compile(r"([\\`*$\[\]<])")
IDENTIFIER_PATTERN = re.compile(r"\b[A-Za-z_]\w*\b")
# the full stop that ends the first sentence of a description, but not the full stop of "e.g.", "i.e.", or "et al."
END_OF_SENTENCE_PATTERN = re.compile(r"(?<!\be\.g)(?<!\bi\.e)(?<!\bet al)\.(?=\s+[A-Z(])")

PAGE_HEADER = """# Compile-time options

`artisoptions.h` holds the compile-time options of a run. It is a symlink to one of the `artisoptions_*.h` presets.
[Option presets](presets.md) says what each preset is for, and [Installation](installation.md) says how to select one.

A change of an option needs a new build. The log file of rank 0 holds the options of the run, so the log of a finished
simulation shows the values that gave its results.

`option_rules.h` holds the rules between the options. A rule that also needs a constant of the code or a make option
stays in its source file. The options must obey each rule, or the build stops with an error. The subsection of an
option lists each rule of `option_rules.h` that names the option.

This page lists every option, with the value of each preset of [Option presets](presets.md). For a `std::optional`
option, "no value" means that the option is empty, e.g. `GRID_TYPE_OVERRIDE` with no value keeps the grid type of
`model.txt`. The summary gives the first sentence of each description. Click the name of an option to read its full
description.
"""


class Option(t.NamedTuple):
    """One compile-time option of artisoptions.h."""

    name: str
    type_name: str
    parameters: str
    description: list[str]


class Rule(t.NamedTuple):
    """One static_assert rule of option_rules.h."""

    condition: str
    message: str


class Group(t.NamedTuple):
    """A group of options, as a group marker of artisoptions_doc.md names it."""

    name: str
    notes: list[str]
    options: list[Option]


def escape_markdown(text: str) -> str:
    """Escape the characters of a comment that markdown reads as markup.

    Markdown reads "<rank>" as an HTML tag and shows nothing for it, so the text needs the backslash.
    """
    return text.replace("<", r"\<")


def comment_to_markdown(comment_lines: list[str]) -> list[str]:
    """Turn the comment lines of an option into markdown blocks.

    A line that starts with "- " starts a list item. An indented line continues the block above it, and so does a line
    that follows a paragraph. A line that follows a list item without an indent starts a new paragraph, and an empty
    line also starts one.
    """
    blocks: list[str] = []
    for line in comment_lines:
        stripped = escape_markdown(line.strip())
        previous = blocks[-1] if blocks else ""
        continues_block = bool(previous) and (line.startswith(" ") or not previous.startswith("- "))
        if not stripped:
            blocks.append("")
        elif stripped.startswith("- "):
            blocks.append(stripped)
        elif continues_block:
            blocks[-1] = f"{blocks[-1]} {stripped}"
        else:
            blocks.append(stripped)
    return [block for block in blocks if block]


def parse_doc(text: str) -> list[Group]:
    """Read the groups, the notes, and the options of artisoptions_doc.md."""
    groups: list[Group] = []
    comment_lines: list[str] = []
    comment_has_option = False
    for linenum, line in enumerate(text.splitlines(), start=1):
        if line.startswith("```"):
            continue
        group_match = GROUP_PATTERN.match(line)
        comment_match = COMMENT_PATTERN.match(line)
        declaration_match = DECLARATION_PATTERN.match(line)
        if declaration_match:
            if not groups:
                message = f"{DOC_PATH.name} line {linenum}: an option comes before the first group marker"
                raise ValueError(message)
            groups[-1].options.append(
                Option(
                    name=declaration_match.group(2),
                    type_name=declaration_match.group(1),
                    parameters=declaration_match.group(3) or "",
                    description=comment_to_markdown(comment_lines),
                )
            )
            comment_has_option = True
        elif comment_match and not group_match:
            if comment_has_option:
                # a comment block after a declaration starts the description of the next option
                comment_lines = []
                comment_has_option = False
            text_of_line = comment_match.group(1)
            comment_lines.append(text_of_line.removeprefix(" "))
        else:
            # a group marker or a blank line ends the comment block. A block that no declaration used is a note
            if comment_lines and not comment_has_option and groups:
                groups[-1].notes.extend(comment_to_markdown(comment_lines))
            comment_lines = []
            comment_has_option = False
            if group_match:
                groups.append(Group(group_match.group(1), [], []))
    if comment_lines and not comment_has_option and groups:
        groups[-1].notes.extend(comment_to_markdown(comment_lines))
    return groups


def find_end_of_call(text: str, start: int) -> int:
    """Give the index after the parenthesis that closes the parenthesis at start. A parenthesis in a string is text."""
    depth = 0
    position = start
    while position < len(text):
        if text[position] == '"':
            string_match = STRING_LITERAL_PATTERN.match(text, position)
            if string_match is None:
                message = f"{RULES_PATH.name}: a string has no closing quote"
                raise ValueError(message)
            position = string_match.end()
            continue
        depth += {"(": 1, ")": -1}.get(text[position], 0)
        if depth == 0:
            return position + 1
        position += 1
    message = f"{RULES_PATH.name}: a static_assert has no closing parenthesis"
    raise ValueError(message)


def parse_rules(text: str) -> list[Rule]:
    """Read the condition and the message of each static_assert of option_rules.h.

    The message joins the adjacent string literals and decodes their escape sequences. A rule without a message gets an
    empty message. An #if block stops the script, because the page cannot show the condition of the block.
    """
    code = CXX_STRING_OR_COMMENT_PATTERN.sub(lambda match: match[0] if match[0].startswith('"') else " ", text)
    for directive in CONDITIONAL_DIRECTIVE_PATTERN.findall(code):
        if directive.strip() != RULES_INCLUDE_GUARD:
            message = f"{RULES_PATH.name}: the page cannot show the condition of {directive.strip()}"
            raise ValueError(message)
    rules: list[Rule] = []
    end_of_call = 0
    while (rule_match := STATIC_ASSERT_PATTERN.search(code, end_of_call)) is not None:
        open_parenthesis = rule_match.end() - 1
        end_of_call = find_end_of_call(code, open_parenthesis)
        arguments = code[open_parenthesis + 1 : end_of_call - 1]
        first_quote = arguments.find('"')
        if first_quote < 0:
            condition, message = arguments, ""
        else:
            condition = arguments[:first_quote].rpartition(",")[0]
            literals = "".join(STRING_LITERAL_PATTERN.findall(arguments, first_quote))
            message = CXX_ESCAPE_SEQUENCE_PATTERN.sub(
                lambda match: {"n": " ", "t": " "}.get(match[1], match[1]), literals
            )
        rules.append(Rule(" ".join(condition.split()), message))
    return rules


def rule_markdown(rule: Rule, option_names: list[str], own_name: str) -> str:
    """Give the list item of the rule: its message with a final punctuation mark.

    A backslash escapes each character of the message that Markdown reads as markup.
    """
    message = link_option_names(MARKDOWN_MARKUP_CHARACTER_PATTERN.sub(r"\\\1", rule.message), option_names, own_name)
    full_stop = "" if message.endswith((".", "?", "!", ":")) else "."
    return f"- {message}{full_stop}"


def rules_of_options(rules: list[Rule], option_names: list[str]) -> dict[str, list[Rule]]:
    """Give the rules of each option whose name is in the condition.

    The page shows only the message of a rule, so a message that leaves out an option of its condition stops the script.
    A rule that names no option also stops the script.
    """
    rules_by_option: dict[str, list[Rule]] = {}
    for rule in rules:
        named_options = [
            name for name in dict.fromkeys(IDENTIFIER_PATTERN.findall(rule.condition)) if name in option_names
        ]
        if not named_options:
            message = f"{RULES_PATH.name}: the rule {rule.condition} names no option of {DOC_PATH.name}"
            raise ValueError(message)
        identifiers_in_message = set(IDENTIFIER_PATTERN.findall(rule.message))
        options_not_in_message = [name for name in named_options if name not in identifiers_in_message]
        if options_not_in_message:
            options_not_in_message_text = ", ".join(options_not_in_message)
            message = (
                f"{RULES_PATH.name}: the message of the rule {rule.condition} names no {options_not_in_message_text}"
            )
            raise ValueError(message)
        for name in named_options:
            rules_by_option.setdefault(name, []).append(rule)
    return rules_by_option


def skip_spaces_and_comments(text: str, position: int, name: str) -> int:
    """Give the index of the next character that is neither a space nor part of a // comment."""
    while position < len(text):
        if text[position].isspace():
            position += 1
        elif text.startswith("//", position):
            end_of_line = text.find("\n", position)
            position = len(text) if end_of_line < 0 else end_of_line
        else:
            return position
    message = f"the declaration of {name} ends without a value, a body, or a semicolon"
    raise ValueError(message)


def find_end_of_body(text: str, start: int, name: str) -> int:
    """Give the index after the closing brace of the body that starts at the brace at start."""
    depth = 0
    position = start
    while position < len(text):
        if text.startswith("//", position):
            end_of_line = text.find("\n", position)
            position = len(text) if end_of_line < 0 else end_of_line
            continue
        depth += {"{": 1, "}": -1}.get(text[position], 0)
        if depth == 0:
            return position + 1
        position += 1
    message = f"the body of the function option {name} has no closing brace"
    raise ValueError(message)


def find_end_of_value(text: str, start: int, name: str) -> int:
    """Give the index of the semicolon that ends the value which starts at start."""
    position = start
    while position < len(text):
        if text.startswith("//", position):
            end_of_line = text.find("\n", position)
            position = len(text) if end_of_line < 0 else end_of_line
            continue
        if text[position] == ";":
            return position
        position += 1
    message = f"the value of {name} has no semicolon"
    raise ValueError(message)


def find_preset_value(preset_text: str, name: str) -> str | None:
    """Give the value that a preset sets for the option, "" for a declaration with no value, or None when absent.

    The value of a function option is its body with the braces. A value keeps its line breaks when it holds a comment,
    because one line would put the code after the "//" of that comment.
    """
    match = re.search(rf"^constexpr\b[^;{{=\n]*?\b{re.escape(name)}\b", preset_text, re.MULTILINE)
    if match is None:
        return None
    position = skip_spaces_and_comments(preset_text, match.end(), name)
    if preset_text[position] == ";":
        return ""
    if preset_text[position] == "(":
        position = skip_spaces_and_comments(preset_text, preset_text.index(")", position) + 1, name)
        if preset_text[position] != "{":
            message = f"the function option {name} has no body in braces"
            raise ValueError(message)
        return preset_text[position : find_end_of_body(preset_text, position, name)]
    if preset_text[position] in "={":
        start = position + 1 if preset_text[position] == "=" else position
        value = preset_text[start : find_end_of_value(preset_text, start, name)]
        return value.strip("\n") if "//" in value else " ".join(value.split())
    message = f"the declaration of {name} has no value, no body, and no semicolon"
    raise ValueError(message)


def shown_preset_values(presets: dict[str, str], option: Option) -> dict[str, str]:
    """Give the value of the option in each preset of the page, with "" for an option that has no value.

    Every tracked preset must declare the option, also a preset that PRESETS_NOT_ON_PAGE keeps off the page.
    """
    values = {preset: find_preset_value(text, option.name) for preset, text in presets.items()}
    missing = sorted(preset for preset, value in values.items() if value is None)
    if missing:
        message = f"the presets {', '.join(missing)} declare no option {option.name}"
        raise ValueError(message)
    # an optional option that a preset sets to std::nullopt has no value, the same as a declaration with no value
    return {
        preset: "" if value is None or value == "std::nullopt" else value
        for preset, value in values.items()
        if preset not in PRESETS_NOT_ON_PAGE
    }


def format_preset_value(value: str) -> str:
    """Give the markdown of one preset value. An option with no value gets the text "no value"."""
    return f"`{value}`" if value else "no value"


def preset_values(presets: dict[str, str], option: Option) -> list[str]:
    """Give the markdown blocks that hold the value of the option in each preset of the page."""
    shown = shown_preset_values(presets, option)
    one_line = all("\n" not in value for value in shown.values())
    if len(set(shown.values())) == 1 and one_line:
        return [f"**Every preset:** {format_preset_value(next(iter(shown.values())))}"]
    if one_line and all(len(value) <= MAX_INLINE_PRESET_VALUE_LENGTH for value in shown.values()):
        inline_values = ", ".join(f"{preset} {format_preset_value(value)}" for preset, value in shown.items())
        return [f"**Preset values:** {inline_values}"]
    blocks: list[str] = ["**Preset values:**"]
    blocks.extend(
        f"{preset}\n\n```c++\n{value}\n```" if value else f"{preset}: no value" for preset, value in shown.items()
    )
    return blocks


def heading_anchor(heading: str) -> str:
    """Give the anchor that MyST makes for a heading, e.g. "packets-and-timesteps" for "Packets and timesteps"."""
    return re.sub(r"[^\w\- ]", "", heading.strip().lower().replace(" ", "-"))


def link_option_names(text: str, option_names: list[str], own_name: str) -> str:
    """Give the text with each name of another option as a link to the subsection of that option."""
    names_pattern = "|".join(re.escape(name) for name in option_names)

    def link(match: re.Match[str]) -> str:
        name = match.group(1)
        return name if name == own_name else f"[{name}](#{heading_anchor(name)})"

    return re.sub(rf"\b({names_pattern})\b", link, text)


def first_sentence(option: Option) -> str:
    """Give the first sentence of the description of the option, and end it with a full stop.

    A final colon becomes a full stop. An empty description gives an empty sentence.
    """
    first_block = option.description[0] if option.description else ""
    end_match = END_OF_SENTENCE_PATTERN.search(first_block)
    sentence = (first_block[: end_match.end()] if end_match else first_block).removesuffix(":")
    return f"{sentence}." if sentence and not sentence.endswith(".") else sentence


def summary_preset_values(presets: dict[str, str], option: Option) -> str:
    """Give the preset values of the option for one cell of the summary table."""
    shown = shown_preset_values(presets, option)
    one_line = all("\n" not in value for value in shown.values())
    if len(set(shown.values())) == 1 and one_line:
        return f"every preset: {format_preset_value(next(iter(shown.values())))}"
    if not one_line or any(len(value) > MAX_INLINE_PRESET_VALUE_LENGTH for value in shown.values()):
        return "see the option"
    return ", ".join(f"{preset} {format_preset_value(value)}" for preset, value in shown.items())


def make_summary(groups: list[Group], presets: dict[str, str], option_names: list[str]) -> list[str]:
    """Give the markdown blocks of the summary: one table for each group, with one row for each option."""
    blocks: list[str] = ["## Summary"]
    for group in groups:
        rows = ["| Option | Description | Preset values |", "| --- | --- | --- |"]
        for option in group.options:
            description = link_option_names(first_sentence(option), option_names, option.name)
            cells = [
                f"[{option.name}](#{heading_anchor(option.name)})",
                description,
                summary_preset_values(presets, option),
            ]
            rows.append("| " + " | ".join(cell.replace("|", "\\|") for cell in cells) + " |")
        blocks.extend((f"**[{group.name}](#{heading_anchor(group.name)})**", "\n".join(rows)))
    return blocks


def make_page(groups: list[Group], presets: dict[str, str], rules: list[Rule]) -> str:
    """Give the content of docs/options.md."""
    option_names = [option.name for group in groups for option in group.options]
    rules_by_option = rules_of_options(rules, option_names)
    blocks: list[str] = [PAGE_HEADER.strip(), *make_summary(groups, presets, option_names)]
    for group in groups:
        blocks.append(f"## {group.name}")
        blocks.extend(link_option_names(note, option_names, "") for note in group.notes)
        for option in group.options:
            blocks.extend((f"### {option.name}", f"`{option.type_name} {option.name}{option.parameters}`"))
            blocks.extend(link_option_names(block, option_names, option.name) for block in option.description)
            if option.name in rules_by_option:
                rule_items = (rule_markdown(rule, option_names, option.name) for rule in rules_by_option[option.name])
                rules_label = "**Build rules:** the options must obey these rules, or the build stops with an error."
                blocks.extend((rules_label, "\n".join(rule_items)))
            blocks.extend(preset_values(presets, option))
    return "\n\n".join(blocks) + "\n"


def make_preset_table(groups: list[Group], presets: dict[str, str]) -> str:
    """Give a markdown table of the options whose values differ between the presets of the page."""
    shown_presets = [preset for preset in presets if preset not in PRESETS_NOT_ON_PAGE]
    rows = [f"| Option | {' | '.join(shown_presets)} |", f"| --- |{' --- |' * len(shown_presets)}"]
    for option in (option for group in groups for option in group.options):
        values = list(shown_preset_values(presets, option).values())
        if len(set(values)) > 1:
            cells = [
                format_preset_value(value).replace("|", "\\|")
                if "\n" not in value and len(value) <= MAX_INLINE_PRESET_VALUE_LENGTH
                else "see the option"
                for value in values
            ]
            rows.append(f"| [{option.name}](options.md#{heading_anchor(option.name)}) | {' | '.join(cells)} |")
    return "\n".join(rows)


def replace_preset_table(presets_page: str, table: str) -> str:
    """Give the text of docs/presets.md with a new comparison table between its two markers."""
    before, begin_marker, remainder = presets_page.partition(PRESET_TABLE_BEGIN)
    _, end_marker, after = remainder.partition(PRESET_TABLE_END)
    if not begin_marker or not end_marker:
        message = f"{PRESETS_PAGE_PATH.name} does not hold the two markers of the comparison table"
        raise ValueError(message)
    return f"{before}{PRESET_TABLE_BEGIN}\n\n{table}\n\n{PRESET_TABLE_END}{after}"


def read_presets() -> dict[str, str]:
    """Give the text of each preset that the repository tracks, by the name of the preset."""
    try:
        listing = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
            ["git", "-C", str(REPO_ROOT), "ls-files", "artisoptions_*.h"],  # ruff: ignore[start-process-with-partial-path]
            capture_output=True,
            text=True,
            check=True,
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        message = f"git cannot list the presets of {REPO_ROOT}: {exc}"
        raise ValueError(message) from exc
    presets = {
        Path(line).stem.removeprefix("artisoptions_"): (REPO_ROOT / line).read_text(encoding="utf-8")
        for line in sorted(listing.stdout.split())
    }
    if not presets:
        message = f"{REPO_ROOT} tracks no artisoptions_*.h preset"
        raise ValueError(message)
    return presets


def check_every_option_documented(presets: dict[str, str], documented: set[str]) -> None:
    """Stop when a preset holds an option that artisoptions_doc.md does not describe."""
    for preset, text in presets.items():
        undocumented = sorted(set(PRESET_OPTION_PATTERN.findall(text)) - documented)
        if undocumented:
            message = f"{DOC_PATH.name} describes no option {', '.join(undocumented)} of {preset}"
            raise ValueError(message)


def build_pages() -> tuple[str, str, int, int]:
    """Give the content of the options page and of the presets page, and the numbers of options and presets."""
    presets = read_presets()
    groups = parse_doc(DOC_PATH.read_text(encoding="utf-8"))
    rules = parse_rules(RULES_PATH.read_text(encoding="utf-8"))
    documented = {option.name for group in groups for option in group.options}
    check_every_option_documented(presets, documented)
    untracked = sorted(set(PRESETS_NOT_ON_PAGE) - presets.keys())
    if untracked:
        message = f"PRESETS_NOT_ON_PAGE names {', '.join(untracked)}, which the repository does not track"
        raise ValueError(message)
    presets_page = replace_preset_table(
        PRESETS_PAGE_PATH.read_text(encoding="utf-8"), make_preset_table(groups, presets)
    )
    return make_page(groups, presets, rules), presets_page, len(documented), len(presets) - len(PRESETS_NOT_ON_PAGE)


def main() -> int:
    """Write docs/options.md and docs/presets.md, and give the status 1 for an error."""
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    try:
        page, presets_page, noptions, npresets = build_pages()
    except ValueError as exc:
        print(f"[error] {exc}", file=sys.stderr)
        return 1

    if page != (PAGE_PATH.read_text(encoding="utf-8") if PAGE_PATH.exists() else ""):
        PAGE_PATH.write_text(page, encoding="utf-8")
        print(f"{PAGE_PATH.name}: {noptions} options of {npresets} presets")
    if presets_page != PRESETS_PAGE_PATH.read_text(encoding="utf-8"):
        PRESETS_PAGE_PATH.write_text(presets_page, encoding="utf-8")
        print(f"{PRESETS_PAGE_PATH.name}: new comparison table")
    return 0


if __name__ == "__main__":
    sys.exit(main())
