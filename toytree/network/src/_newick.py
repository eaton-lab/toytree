"""Normalize network edge fields before using the shared Newick parser.

Tokenization protects quoted labels and comments; hybrid identity and gamma
are stored separately from user labels and metadata. No graph edits occur here.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

from toytree.utils import ToytreeError
from toytree.io.src.trees._text import split_outside as _parts


@dataclass(frozen=True)
class NodeLabel:
    """Original label and optional hybrid edge data for one occurrence."""

    name: str
    hybrid: str | None
    gamma: float | None
    support: float | None


def _number(text: str, kind: str) -> float:
    """Require finite, nonnegative numeric edge data."""
    try:
        value = float(text)
    except ValueError as exc:
        raise ToytreeError(f"Invalid network {kind}: {text!r}.") from exc
    if not math.isfinite(value) or value < 0:
        raise ToytreeError(f"Network {kind} must be finite and nonnegative.")
    if kind == "inheritance probability" and value > 1:
        raise ToytreeError("Network inheritance probability must be in [0, 1].")
    return value


def normalize_network(value: str | Path) -> tuple[str, dict[str, NodeLabel]]:
    """Read exactly one network and encode its labels with unique tokens."""
    if not isinstance(value, (str, Path)):
        raise TypeError("newick must be a Newick string or a pathlib.Path.")
    if isinstance(value, str) and not value.strip():
        raise ToytreeError("Network input is empty.")
    if isinstance(value, Path) or (
        isinstance(value, str) and ";" not in value and "(" not in value
    ):
        try:
            text = Path(value).expanduser().read_text(encoding="utf-8")
        except (OSError, UnicodeError, ValueError) as exc:
            raise ToytreeError(f"Could not read network file: {value!s}") from exc
    else:
        text = value
    text = text.strip()
    if not text:
        raise ToytreeError("Network input is empty.")
    chunks = list(_parts(text, "(),;"))
    if chunks.count(";") != 1 or chunks[-2:] != [";", ""]:
        raise ToytreeError(
            "Expected exactly one network ending in ';', with no trailing data."
        )

    output, labels = [], {}
    prefix = "_network_"
    while prefix in text:
        prefix = "_" + prefix
    for chunk in chunks[:-1]:
        if chunk in ("(", ")", ",", ";"):
            output.append(chunk)
            continue
        if not chunk.strip():
            # Empty internal labels are valid; the shared parser checks structure.
            output.append("")
            continue
        fields = (
            list(_parts(chunk, ":"))[::2]
            if any(char in chunk for char in "'[]{}")
            else chunk.split(":")
        )
        label_text = fields[0].strip()
        if label_text.startswith("'"):
            match = re.match(r"'((?:[^']|'')*)'", label_text)
            if match is None:
                raise ToytreeError("Invalid quoted network label.")
            name = match[1].replace("''", "'")
            suffix = label_text[match.end() :].strip()
            hybrid = None
        else:
            match = re.match(r"([^\[{]*)(.*)", label_text, re.S)
            name, suffix = match[1].strip(), match[2]
            hybrid_match = re.fullmatch(r"([^#]*)#(H\w+)", name)
            hybrid = hybrid_match[2] if hybrid_match else None
            if "#" in name and hybrid is None:
                raise ToytreeError(
                    "Hybrid labels must end in #H followed by an identifier."
                )
            if hybrid:
                name = hybrid_match[1]
        if suffix and not suffix.startswith(("[", "{")):
            raise ToytreeError("Unexpected text after a network label.")
        if len(fields) > (4 if hybrid else 2):
            raise ToytreeError("Expected hybrid fields :length:support:gamma.")
        gamma = None
        if len(fields) == 4 and fields[3].strip():
            gamma = _number(fields[3].strip(), "inheritance probability")
        # Keep explicit support separate from user metadata during normalization.
        support = None
        if len(fields) >= 3 and fields[2].strip():
            support = _number(fields[2].strip(), "support")
        length = fields[1].strip() if len(fields) >= 2 else ""
        if length:
            # Delegate ordinary edge metadata to the shared parser.
            numeric = re.split(r"[\[{]", length, maxsplit=1)[0].strip()
            _number(numeric, "branch length")
        token = name
        if hybrid or label_text.startswith("'"):
            token = f"{prefix}{len(labels)}"
            labels[token] = NodeLabel(name, hybrid, gamma, support)
        output.append(token + suffix + (":" + length if length else ""))
    return "".join(output), labels
