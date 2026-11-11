"""Compact immutable DNA alignments with bounded notebook previews."""

import io
from collections.abc import Mapping
from html import escape

import numpy as np
import pandas as pd

from toytree.utils import ToytreeError
from toytree.utils.src.labels import validate_labels

_SYMBOLS = b"ACGTRYSWKMBDHVN-?."
_VALID = np.zeros(256, dtype=bool)
_VALID[list(_SYMBOLS)] = True


class Alignment:
    """Own a rectangular, uppercase DNA alignment using one byte per character.

    Accept a name-to-string mapping, a character DataFrame, or a 2D character
    array. Only unnamed arrays accept ``names``; otherwise names come from the
    mapping or DataFrame index. Numeric array row names default to strings.
    Partial IUPAC, N, '-', '?', and '.' remain distinct. RNA U is not converted.
    At least one row and one site are required. No alignment is inferred.

    Data and metadata are immutable; selections produce new objects and public
    conversions produce independent data. ``to_numpy`` returns dtype S1 (ASCII
    bytes); ``to_dataframe`` returns character strings. ``nbytes`` counts the
    sequence buffer only, not Python metadata. Site indices and preview labels
    are zero-based within this Alignment, including after site selection.

    Previews include a visual consensus: the most frequent exact symbol at each
    displayed column across all sequences, including hidden rows. Ties follow
    ACGTRYSWKMBDHVN-?. order; missing, gap, and ambiguity symbols are counted
    separately. Matching tip characters display as dots without changing stored
    observations. This consensus is not an inferred ancestral sequence.
    """

    __slots__ = ("_data", "_names", "_descriptions")

    def __init__(self, data, names=None):
        if isinstance(data, Alignment):
            if names is not None:
                raise ToytreeError("names applies only to unnamed character arrays.")
            self._install(data._data.tobytes(), data.names, data.descriptions)
            return
        if isinstance(data, Mapping):
            if names is not None:
                raise ToytreeError("names applies only to unnamed character arrays.")
            labels, rows = list(data), list(data.values())
        else:
            if isinstance(data, pd.DataFrame):
                if names is not None:
                    raise ToytreeError(
                        "names applies only to unnamed character arrays."
                    )
                labels = list(data.index)
                array = data.to_numpy()
            else:
                try:
                    array = np.asarray(data)
                except (TypeError, ValueError) as exc:
                    raise ToytreeError(
                        "Alignment requires a rectangular character array."
                    ) from exc
                labels = (
                    names
                    if names is not None
                    else list(range(len(array)))
                    if array.ndim
                    else []
                )
            if array.ndim != 2 or array.dtype.kind not in "USO":
                raise ToytreeError("Alignment requires a 2D character array.")
            rows = []
            for row in array:
                if array.dtype.kind == "S":
                    if array.dtype.itemsize != 1 and any(len(x) != 1 for x in row):
                        raise ToytreeError(
                            "Array entries must contain one DNA character."
                        )
                    try:
                        rows.append(
                            row.astype("S1", copy=False).tobytes().decode("ascii")
                        )
                    except UnicodeError as exc:
                        raise ToytreeError(
                            "Sequence data must contain ASCII DNA symbols."
                        ) from exc
                else:
                    if any(not isinstance(x, str) or len(x) != 1 for x in row):
                        raise ToytreeError(
                            "Array entries must contain one DNA character."
                        )
                    rows.append("".join(row))
        labels = validate_labels(list(labels))
        if not labels or len(labels) != len(rows):
            raise ToytreeError("Alignment needs at least one row and one name per row.")
        encoded = []
        length = None
        for i, row in enumerate(rows):
            if not isinstance(row, str):
                raise ToytreeError("Mapping values must be sequence strings.")
            try:
                raw = row.encode("ascii").upper()
            except UnicodeError as exc:
                raise ToytreeError(f"Non-ASCII DNA character in row {i}.") from exc
            self._check_row(raw, i)
            length = len(raw) if length is None else length
            if len(raw) != length:
                raise ToytreeError("Sequences must have the same nonzero length.")
            encoded.append(raw)
        self._install(b"".join(encoded), labels, [""] * len(labels))

    def __setattr__(self, name, value):
        """Prevent replacement of owned data and metadata."""
        raise AttributeError(
            "Alignment is immutable; select or construct a new object."
        )

    @staticmethod
    def _check_row(raw, row):
        if not raw:
            raise ToytreeError("Sequences must have the same nonzero length.")
        # Bounded temporary buffers also apply to very long rows.
        for start in range(0, len(raw), 1_000_000):
            valid = _VALID[
                np.frombuffer(raw[start : start + 1_000_000], dtype=np.uint8)
            ]
            if not valid.all():
                site = start + int(np.flatnonzero(~valid)[0])
                raise ToytreeError(
                    f"Invalid DNA character {chr(raw[site])!r} "
                    f"at row {row}, site {site}."
                )

    def _install(self, raw, names, descriptions):
        # bytes provides an immutable owner: even setflags(write=True) fails.
        object.__setattr__(
            self, "_data", np.frombuffer(raw, dtype=np.uint8).reshape(len(names), -1)
        )
        object.__setattr__(self, "_names", tuple(names))
        object.__setattr__(self, "_descriptions", tuple(descriptions))

    @classmethod
    def _from_rows(cls, rows, names, descriptions=None):
        labels = validate_labels(list(names))
        if not labels or len(labels) != len(rows):
            raise ToytreeError("Alignment requires nonempty named rows.")
        length = len(rows[0])
        normalized = []
        for idx, row in enumerate(rows):
            row = bytes(row).upper()
            cls._check_row(row, idx)
            if len(row) != length:
                raise ToytreeError("Sequences must have the same nonzero length.")
            normalized.append(row)
        obj = object.__new__(cls)
        obj._install(b"".join(normalized), labels, descriptions or [""] * len(labels))
        return obj

    @classmethod
    def from_string(cls, text, *, format="fasta"):
        """Read literal text using the same explicit formats as read_alignment."""
        from toytree.io.src.alignment import read_alignment

        if not isinstance(text, str):
            raise ToytreeError("text must be a string.")
        return read_alignment(io.StringIO(text), format=format)

    @property
    def names(self):
        """Return immutable row names in alignment order."""
        return self._names

    @property
    def descriptions(self):
        """Return immutable FASTA descriptions, in row order (empty if absent)."""
        return self._descriptions

    @property
    def shape(self):
        """Return (number of sequences, number of sites)."""
        return self._data.shape

    @property
    def nseqs(self):
        """Return the number of aligned sequences."""
        return self.shape[0]

    @property
    def nsites(self):
        """Return the number of aligned sites."""
        return self.shape[1]

    @property
    def nbytes(self):
        """Return sequence-buffer bytes, excluding metadata."""
        return self._data.nbytes

    def select_taxa(self, names):
        """Copy named rows in requested order; reject duplicates and empty sets."""
        labels = [names] if isinstance(names, str) else validate_labels(list(names))
        if not labels or len(set(labels)) != len(labels):
            raise ToytreeError("Select a nonempty set of unique names.")
        index = {name: i for i, name in enumerate(self.names)}
        if any(n not in index for n in labels):
            raise ToytreeError("Selected taxon is absent from the alignment.")
        indices = [index[n] for n in labels]
        obj = object.__new__(type(self))
        obj._install(
            self._data[indices].tobytes(),
            labels,
            [self.descriptions[i] for i in indices],
        )
        return obj

    def select_sites(self, sites):
        """Copy columns selected by slice, integer indices, or a Boolean mask.

        Repeated integer indices are retained, permitting bootstrap resampling.
        Negative integer indices use NumPy indexing conventions.
        """
        if not isinstance(sites, slice):
            sites = np.asarray(sites)
            if sites.ndim != 1 or sites.dtype.kind not in "iub":
                raise ToytreeError(
                    "sites must be a slice, integer vector, or Boolean mask."
                )
            if sites.dtype.kind in "iu" and (
                (sites >= self.nsites).any()
                or (sites.dtype.kind == "i" and (sites < -self.nsites).any())
            ):
                raise ToytreeError("Site index is out of bounds.")
            if sites.dtype.kind == "b" and len(sites) != self.nsites:
                raise ToytreeError("Site mask length must equal nsites.")
        try:
            data = self._data[:, sites]
        except (IndexError, ValueError, TypeError) as exc:
            raise ToytreeError("Invalid site selection.") from exc
        if not data.shape[1]:
            raise ToytreeError("Site selection must not be empty.")
        obj = object.__new__(type(self))
        obj._install(data.tobytes(), self.names, self.descriptions)
        return obj

    def get_sequence(self, name):
        """Return one sequence as an independently owned string."""
        try:
            idx = self.names.index(name)
        except ValueError as exc:
            raise ToytreeError(f"Unknown taxon {name!r}.") from exc
        return self._data[idx].tobytes().decode("ascii")

    def iter_sequences(self):
        """Yield (name, sequence-string) pairs without expanding all rows."""
        for idx, name in enumerate(self.names):
            yield name, self._data[idx].tobytes().decode("ascii")

    def to_dict(self):
        """Return an independently owned name-to-sequence dictionary."""
        return dict(self.iter_sequences())

    def to_numpy(self):
        """Return an independent 2D S1 character array."""
        return self._data.view("S1").copy()

    def to_dataframe(self):
        """Return an independent DataFrame of single-character strings."""
        return pd.DataFrame(self._data.view("S1").astype("U1"), index=self.names)

    def write(self, path=None, *, format="fasta"):
        """Write a file/handle, or return text when path is None."""
        from toytree.io.src.alignment import write_alignment

        return write_alignment(self, path, format=format)

    def _preview(self):
        rows = (
            list(range(self.nseqs))
            if self.nseqs <= 8
            else [0, 1, 2, 3, None, *range(self.nseqs - 4, self.nseqs)]
        )
        cols = (
            list(range(self.nsites))
            if self.nsites <= 60
            else [*range(30), None, *range(self.nsites - 30, self.nsites)]
        )
        return rows, cols

    def _preview_consensus(self, cols):
        """Count all sequences one displayed column at a time, with fixed ties."""
        symbols = np.frombuffer(_SYMBOLS, dtype=np.uint8)
        return {
            col: chr(
                symbols[
                    np.argmax(np.bincount(self._data[:, col], minlength=256)[symbols])
                ]
            )
            for col in cols
            if col is not None
        }

    def _preview_positions(self):
        """Label indices within this Alignment, including selected alignments."""
        if self.nsites > 60:
            return f"0–29 ... {self.nsites-30}–{self.nsites-1}"
        return f"0–{self.nsites-1}"

    def __repr__(self):
        """Show a bounded consensus and differences using zero-based indices."""
        rows, cols = self._preview()
        consensus = self._preview_consensus(cols)
        lines = [
            f"Alignment(DNA, {self.nseqs} sequences × {self.nsites} sites, "
            f"{self.nbytes:,} bytes)",
            f"Sites (0-based): {self._preview_positions()}",
            ". = consensus match; original missing '.' may also appear; "
            "... = omitted sites",
            f"{'consensus':20} "
            + "".join("..." if col is None else consensus[col] for col in cols),
        ]
        for row in rows:
            if row is None:
                lines.append(f"... {self.nseqs-8} rows omitted ...")
                continue
            name = self.names[row]
            name = name if len(name) <= 20 else name[:17] + "…"
            seq = "".join(
                "..."
                if col is None
                else "."
                if chr(self._data[row, col]) == consensus[col]
                else chr(self._data[row, col])
                for col in cols
            )
            lines.append(f"{name:20} {seq}")
        return "\n".join(lines)

    def _repr_html_(self):
        """Show colored differences from a modal-symbol consensus in notebooks."""
        rows, cols = self._preview()
        consensus = self._preview_consensus(cols)
        colors = {
            "A": "#d8efd8",
            "C": "#dceafb",
            "G": "#fff0bf",
            "T": "#f7dada",
            "missing": "#eeeeee",
            "ambiguity": "#e9dff5",
        }

        def cells(row):
            output = []
            for col in cols:
                if col is None:
                    output.append(
                        '<span class="tt-spacer" style="width:3ch">...</span>'
                    )
                    continue
                base = consensus[col] if row is None else chr(self._data[row, col])
                match = row is not None and base == consensus[col]
                label = f"Observed: {base}" if row is not None else f"Consensus: {base}"
                if base == ".":
                    label += " (missing symbol)"
                if match:
                    output.append(f'<span title="{label}">.</span>')
                else:
                    category = (
                        base
                        if base in "ACGT"
                        else "missing"
                        if base in "N-?."
                        else "ambiguity"
                    )
                    output.append(
                        f'<span class="tt-{category}" title="{label}">{base}</span>'
                    )
            return "".join(output)

        body = [
            '<div role="row" style="display:table-row">'
            '<span role="rowheader" style="display:table-cell;padding:0 12px 0 0;'
            'font-style:italic;color:#666;border-bottom:1px solid #ddd">'
            "consensus</span>"
            '<span role="cell" style="display:table-cell;padding:0;white-space:pre;'
            '">' + cells(None) + "</span></div>"
        ]
        for row in rows:
            if row is None:
                body.append(
                    '<div role="row" style="display:table-row">'
                    '<span role="rowheader" class="tt-spacer" '
                    'style="display:table-cell"></span>'
                    '<span role="cell" class="tt-spacer" '
                    'style="display:table-cell;padding:0;white-space:nowrap">'
                    f"... {self.nseqs-8} rows omitted ...</span></div>"
                )
                continue
            name = self.names[row][:40] + ("…" if len(self.names[row]) > 40 else "")
            desc = self.descriptions[row][:120]
            body.append(
                '<div role="row" style="display:table-row">'
                f'<span role="rowheader" title="{escape(desc, quote=True)}" '
                'style="display:table-cell;padding:0 12px 0 0;'
                'font-weight:bold;white-space:nowrap">'
                f"{escape(name)}</span>"
                '<span role="cell" style="display:table-cell;padding:0;'
                'white-space:pre">' + cells(row) + "</span></div>"
            )
        positions = self._preview_positions()
        palette = "".join(
            f".tt-alignment-preview .tt-{key}{{background:{color}}}"
            for key, color in colors.items()
        )
        return (
            '<div class="tt-alignment-preview" style="overflow-x:auto">'
            "<style>.tt-alignment-preview [role=cell]>span{display:inline-block;"
            "width:1ch;font:inherit;color:black;text-align:center;"
            "border-right:1px solid #ddd;border-bottom:1px solid #ddd}"
            ".tt-alignment-preview [role=cell]{border-left:1px solid #ddd}"
            ".tt-alignment-preview [role=row]:first-child [role=cell]{"
            "border-top:1px solid #ddd}"
            ".tt-alignment-preview .tt-spacer,"
            ".tt-alignment-preview [role=cell]>.tt-spacer{"
            "background:#c7c7c7;color:white}" + palette + "</style>"
            "<p><strong>DNA Alignment</strong> · "
            f"{self.nseqs} sequences × {self.nsites} sites · {self.nbytes:,} bytes</p>"
            f"<div>Sites (0-based): {positions}</div>"
            "<div>. = consensus match; hover for original symbols; "
            "... = omitted sites</div>"
            f'<div role="table" aria-label="Sites (0-based): {positions}" '
            'style="display:table;font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;'
            'font-size:14px;line-height:1.15;color:black">'
            + "".join(body)
            + "</div></div>"
        )
