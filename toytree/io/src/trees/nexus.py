#!/usr/bin/env python

"""Extract serialized trees and translation tables from NEXUS text."""

from __future__ import annotations

import re
from collections.abc import Iterator

__all__ = ["get_newicks_and_translation_from_nexus"]


def _extract_trees_block(data: str) -> str:
    """Read the first trees block independently of line formatting."""
    from ._text import split_outside

    active = False
    records = []
    for command in list(split_outside(data, ";"))[::2]:
        command = command.strip()
        if not active:
            if re.search(r"\bbegin\s+trees$", command, flags=re.I):
                active = True
        elif command.lower() in ("end", "endblock"):
            return ";".join(records) + ";"
        else:
            records.append(command)
    raise IOError("NEXUS file must contain a complete 'begin trees' block.")


def _extract_translate_map(trees_block: str) -> dict[str, str]:
    from ._text import split_outside

    translated = {}
    for command in list(split_outside(trees_block, ";"))[::2]:
        match = re.match(r"\s*translate\s+([\s\S]*)", command, flags=re.I)
        if not match:
            continue
        for entry in list(split_outside(match[1], ","))[::2]:
            if not entry.strip():
                continue
            parts = entry.strip().split(None, 1)
            if len(parts) != 2 or parts[0] in translated:
                raise IOError("Invalid or duplicate NEXUS translation entry.")
            translated[parts[0]] = _unquote_nexus_label(parts[1].strip())
    return translated


def _iter_newick_strings(trees_block: str) -> Iterator[str]:
    from ._text import protected_end, split_outside

    for command in list(split_outside(trees_block, ";"))[::2]:
        parts = list(split_outside(command, "="))
        if len(parts) != 3 or not re.match(
            r"\s*(?:tree|utree)\s+", parts[0], flags=re.I
        ):
            continue
        data = parts[2].strip()
        while data.startswith("["):
            data = data[protected_end(data, 0) + 1 :].lstrip()
        yield data + ";"


def _unquote_nexus_label(value: str) -> str:
    """Return one NEXUS translate label with quotes unescaped."""
    if len(value) >= 2 and value[0] == "'" and value[-1] == "'":
        return value[1:-1].replace("''", "'")
    return value


def get_newicks_and_translation_from_nexus(
    data: str,
) -> tuple[list[str], dict[str, str]]:
    r"""Return serialized Newick strings and translation labels from NEXUS text.

    Parameters
    ----------
    data : str
        Serialized NEXUS text containing a `begin trees;` block.

    Returns
    -------
    tuple[list[str], dict[str, str]]
        A list of serialized Newick strings and a translation mapping
        from tip tokens to labels when a `translate` block is present.

    Raises
    ------
    IOError
        Raised if the NEXUS text does not contain a `begin trees;`
        block.

    Examples
    --------
    >>> text = "#NEXUS\\nbegin trees;\\n tree t0 = ((1,2),3);\\nend;"
    >>> get_newicks_and_translation_from_nexus(text)[0]
    ['((1,2),3);']

    See Also
    --------
    toytree.io.src.trees.parse.parse_data_from_str
    toytree.tree
    """
    trees_block = _extract_trees_block(data)
    return list(_iter_newick_strings(trees_block)), _extract_translate_map(trees_block)
