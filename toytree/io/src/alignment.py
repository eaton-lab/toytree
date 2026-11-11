"""Native, deliberately explicit FASTA and PHYLIP alignment I/O."""

import gzip
import io
from contextlib import contextmanager
from pathlib import Path

from toytree.core.alignment import Alignment
from toytree.utils import ToytreeError

_FORMATS = {
    "fasta",
    "phylip-sequential",
    "phylip-interleaved",
    "phylip-relaxed-sequential",
    "phylip-relaxed-interleaved",
}


@contextmanager
def _handle(source, mode):
    if isinstance(source, (str, Path)):
        opener = gzip.open if str(source).lower().endswith(".gz") else open
        with opener(source, mode + "t", encoding="utf-8", newline=None) as stream:
            yield stream
    elif hasattr(source, "read" if mode == "r" else "write"):
        yield source
    else:
        raise ToytreeError(
            "Supply a file path or text handle; use from_string for literal text."
        )


def _sequence(text, *, phylip=False):
    try:
        result = "".join(text.split()).encode("ascii")
    except UnicodeError as exc:
        raise ToytreeError("Sequence data must contain ASCII DNA symbols.") from exc
    if phylip and b"." in result:
        raise ToytreeError(
            "PHYLIP period shorthand is unsupported; supply explicit bases."
        )
    return result


def _fasta(lines):
    names, descriptions, rows = [], [], []
    for number, line in lines:
        if line.startswith(">"):
            header = line[1:].strip().split(maxsplit=1)
            if not header:
                raise ToytreeError(f"Empty FASTA identifier on line {number}.")
            names.append(header[0])
            descriptions.append(header[1] if len(header) > 1 else "")
            rows.append(bytearray())
        elif line.strip():
            if not rows:
                raise ToytreeError(f"Expected FASTA header on line {number}.")
            rows[-1].extend(_sequence(line))
    return Alignment._from_rows(rows, names, descriptions)


def _phylip(lines, format):
    lines = iter((n, line.rstrip("\r\n")) for n, line in lines if line.strip())
    try:
        _, header = next(lines)
    except StopIteration as exc:
        raise ToytreeError("Empty PHYLIP input.") from exc
    fields = header.split()
    if len(fields) != 2 or any(not x.isascii() or not x.isdigit() for x in fields):
        raise ToytreeError(
            "PHYLIP header must contain exactly two positive dimensions."
        )
    ntax, nsites = map(int, fields)
    if ntax < 1 or nsites < 1:
        raise ToytreeError("PHYLIP dimensions must be positive.")
    relaxed = "relaxed" in format
    interleaved = format.endswith("interleaved")
    names, rows = [], []

    def next_line():
        try:
            return next(lines)
        except StopIteration as exc:
            raise ToytreeError("Incomplete PHYLIP rows or blocks.") from exc

    def named(line):
        if relaxed:
            parts = line.split(maxsplit=1)
            if len(parts) != 2:
                raise ToytreeError(
                    "Relaxed PHYLIP needs a name and sequence on the first line."
                )
            name, seq = parts
        else:
            if len(line) <= 10 or not line[:10].isascii() or "\t" in line[:10]:
                raise ToytreeError(
                    "Strict PHYLIP requires a ten-character ASCII name field."
                )
            name, seq = line[:10].strip(), line[10:]
        data = _sequence(seq, phylip=True)
        if not name or not data:
            raise ToytreeError(
                "PHYLIP names and initial sequence segments must be nonempty."
            )
        return name, bytearray(data)

    for _ in range(ntax):
        _, line = next_line()
        name, row = named(line)
        if not interleaved:
            while len(row) < nsites:
                _, line = next_line()
                row.extend(_sequence(line, phylip=True))
        if len(row) > nsites:
            raise ToytreeError("PHYLIP sequence exceeds the declared site count.")
        names.append(name)
        rows.append(row)
    if interleaved:
        if len({len(row) for row in rows}) != 1:
            raise ToytreeError(
                "PHYLIP interleaved blocks require equal segment lengths."
            )
        while len(rows[0]) < nsites:
            for row in rows:
                _, line = next_line()
                row.extend(_sequence(line, phylip=True))
            if len({len(row) for row in rows}) != 1 or len(rows[0]) > nsites:
                raise ToytreeError(
                    "PHYLIP block lengths disagree with declared dimensions."
                )
    if next(lines, None) is not None:
        raise ToytreeError("Trailing PHYLIP data or multiple datasets are unsupported.")
    return Alignment._from_rows(rows, names)


def read_alignment(source, *, format=None):
    """Read one rectangular DNA alignment from a path or caller-owned text handle.

    Formats: fasta, phylip-sequential, phylip-interleaved,
    phylip-relaxed-sequential, phylip-relaxed-interleaved. None detects FASTA
    by its first nonblank header; PHYLIP always requires an explicit dialect.
    Gzip paths are recognized by .gz. Input is UTF-8 text; DNA symbols are ASCII.

    FASTA uses the first header token as name and preserves the description.
    Strict PHYLIP names occupy exactly ten ASCII characters (space padded).
    Relaxed names are whitespace-delimited. Continuation lines contain only
    sequence segments, never repeated labels. Blank lines and sequence whitespace
    are allowed. Dot shorthand, header options, and multiple PHYLIP datasets
    are unsupported. No identifiers are truncated or silently made unique.
    """
    if format is not None and format not in _FORMATS:
        raise ToytreeError(
            f"Unknown alignment format {format!r}; choose {sorted(_FORMATS)}."
        )
    with _handle(source, "r") as handle:
        lines = iter(enumerate(handle, 1))
        first = None
        for first in lines:
            if not isinstance(first[1], str):
                raise ToytreeError("Supply a text handle, not a binary handle.")
            if first[1].strip():
                break
        if first is None or not first[1].strip():
            raise ToytreeError("Alignment file is empty.")
        if format is None:
            if not first[1].startswith(">"):
                raise ToytreeError(
                    "Specify the PHYLIP dialect explicitly; only FASTA is autodetected."
                )
            format = "fasta"
        from itertools import chain

        stream = chain([first], lines)
        return _fasta(stream) if format == "fasta" else _phylip(stream, format)


def write_alignment(alignment, path=None, *, format="fasta"):
    """Write bounded sequence segments without constructing the full text first."""
    if format not in _FORMATS:
        raise ToytreeError(f"Unknown alignment format {format!r}.")
    relaxed = "relaxed" in format
    for name, desc in zip(alignment.names, alignment.descriptions):
        if "\n" in name or "\r" in name or "\n" in desc or "\r" in desc:
            raise ToytreeError(
                "File identifiers and descriptions cannot contain newlines."
            )
        if format == "fasta" or relaxed:
            if any(c.isspace() for c in name) or name.startswith(">"):
                raise ToytreeError(
                    "This file format requires whitespace-free identifiers."
                )
        elif (
            len(name) > 10 or not name.isascii() or "\t" in name or name != name.strip()
        ):
            raise ToytreeError(
                "Strict PHYLIP names must fit ten ASCII characters without truncation."
            )
    if format != "fasta":
        for row in alignment._data:
            for start in range(0, alignment.nsites, 1_000_000):
                if (row[start : start + 1_000_000] == ord(".")).any():
                    raise ToytreeError(
                        "PHYLIP cannot represent '.' without ambiguity; "
                        "replace it explicitly."
                    )

    def segment(row, start):
        return alignment._data[row, start : start + 60].tobytes().decode("ascii")

    def emit(handle):
        if format == "fasta":
            for row, (name, desc) in enumerate(
                zip(alignment.names, alignment.descriptions)
            ):
                handle.write(">" + name + (" " + desc if desc else "") + "\n")
                for start in range(0, alignment.nsites, 60):
                    handle.write(segment(row, start) + "\n")
            return
        handle.write(f"{alignment.nseqs} {alignment.nsites}\n")

        def prefix(row):
            return (
                alignment.names[row] + " " if relaxed else f"{alignment.names[row]:10}"
            )

        if format.endswith("sequential"):
            for row in range(alignment.nseqs):
                for start in range(0, alignment.nsites, 60):
                    handle.write(
                        (prefix(row) if start == 0 else "") + segment(row, start) + "\n"
                    )
        else:
            for start in range(0, alignment.nsites, 60):
                if start:
                    handle.write("\n")
                for row in range(alignment.nseqs):
                    handle.write(
                        (prefix(row) if start == 0 else "") + segment(row, start) + "\n"
                    )

    if path is None:
        handle = io.StringIO()
        emit(handle)
        return handle.getvalue()
    with _handle(path, "w") as handle:
        emit(handle)
    return None
