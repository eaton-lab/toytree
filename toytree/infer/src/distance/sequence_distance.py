"""Nucleotide distances with explicit deletion and saturation handling."""

import warnings
from collections.abc import Mapping

import numpy as np
import pandas as pd

from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance._distance_inference import validate_labels
from toytree.utils import ToytreeError

__all__ = ["sequence_distance_matrix"]


# Independent uniform base distributions for usable IUPAC observations.
_SYMBOLS = "ACGTRYSWKMBDHV"
_SETS = (
    "A",
    "C",
    "G",
    "T",
    "AG",
    "CT",
    "CG",
    "AT",
    "GT",
    "AC",
    "CGT",
    "AGT",
    "ACT",
    "ACG",
)
_WEIGHTS = np.array(
    [[float(b in bases) / len(bases) for b in "ACGT"] for bases in _SETS]
)
# Last dimension: match, A/G transition, C/T transition, transversion.
_PAIR_COUNTS = np.zeros((len(_SYMBOLS), len(_SYMBOLS), 4))
for _a in range(4):
    for _b in range(4):
        _kind = (
            0
            if _a == _b
            else 1
            if {_a, _b} == {0, 2}
            else 2
            if {_a, _b} == {1, 3}
            else 3
        )
        _PAIR_COUNTS[:, :, _kind] += np.outer(_WEIGHTS[:, _a], _WEIGHTS[:, _b])


def _frequency_option(value, model):
    """Validate supplied proportions; never reinterpret arbitrary counts."""
    if model not in ("F81", "TN93"):
        if value is not None:
            raise ToytreeError("base_frequencies applies only to F81 and TN93.")
        return None, None
    if value is None:
        return "alignment", None
    if isinstance(value, str):
        if value == "pairwise":
            return "pairwise", None
        raise ToytreeError("base_frequencies string must be 'pairwise'.")
    if isinstance(value, Mapping):
        if set(value) != set("ACGT"):
            raise ToytreeError("Frequency mapping must have exactly A, C, G, T keys.")
        value = [value[b] for b in "ACGT"]
    try:
        raw = np.asarray(value)
        if raw.dtype.kind not in "iuf":
            raise ValueError
        freq = np.array(raw, dtype=float, copy=True)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ToytreeError("Frequencies must be four real proportions.") from exc
    if (
        freq.shape != (4,)
        or not np.isfinite(freq).all()
        or (freq < 0).any()
        or not np.isclose(freq.sum(), 1, rtol=0, atol=1e-12)
    ):
        raise ToytreeError(
            "Frequencies must be finite, nonnegative and sum to one (atol=1e-12)."
        )
    # Canonicalize only accepted rounding noise, not arbitrary counts.
    return "supplied", freq / freq.sum()


def _empirical(codes):
    """Pool usable observations, weighting partial codes uniformly."""
    usable = codes[codes >= 0]
    if not len(usable):
        return np.full(4, np.nan)
    return np.bincount(usable, minlength=len(_SYMBOLS)) @ _WEIGHTS / len(usable)


def _composition_correction(ag, ct, tv, total, model, freq):
    """F81 and TN93 closed-form corrections, with explicit domains."""
    if not total:
        return np.nan, "no_comparable_sites"
    if not np.isfinite(freq).all():
        return np.nan, "undefined_base_frequencies"
    if model == "F81":
        # Pair products avoid cancellation near monomorphic frequencies.
        diversity = 2 * sum(
            freq[i] * freq[j] for i in range(4) for j in range(i + 1, 4)
        )
        if diversity <= 0:
            return np.nan, "invalid_F81_frequencies"
        fraction = (ag + ct + tv) / total / diversity
        if fraction >= 1:
            return np.nan, "saturated_F81"
        return float(-diversity * np.log1p(-fraction)), None
    if (freq <= 0).any():
        return np.nan, "invalid_TN93_frequencies"
    if ag + ct + tv == 0:
        return 0.0, None
    a, c, g, t = freq
    pur, pyr = a + g, c + t
    k1, k2 = 2 * a * (g / pur), 2 * c * (t / pyr)
    k3 = 2 * (pur * pyr - a * (g / pur) * pyr - c * (t / pyr) * pur)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        terms = np.array(
            [
                ag / total / k1 + tv / total / (2 * pur),
                ct / total / k2 + tv / total / (2 * pyr),
                tv / total / (2 * pur * pyr),
            ]
        )
    if not np.isfinite(terms).all() or (terms >= 1).any():
        return np.nan, "saturated_TN93"
    return float(-np.dot([k1, k2, k3], np.log1p(-terms))), None


def _alignment(alignment, ambiguity="missing", minimum=2):
    """Copy and encode a labeled alignment; encode partial bases only when requested."""
    from toytree.core.alignment import Alignment

    if isinstance(alignment, PreparedAlignment):
        if len(alignment.labels) < minimum:
            raise ToytreeError(
                f"Alignment requires at least {minimum} taxa and one site."
            )
        return alignment.encoded(ambiguity), list(alignment.labels)
    if isinstance(alignment, Alignment):
        if alignment.nseqs < minimum:
            raise ToytreeError(
                f"Alignment requires at least {minimum} taxa and one site."
            )
        lookup = np.full(256, -1, dtype=np.int8)
        alphabet = _SYMBOLS if ambiguity == "fractional" else "ACGT"
        lookup[list(alphabet.encode("ascii"))] = np.arange(len(alphabet))
        return lookup[alignment._data], list(alignment.names)
    if isinstance(alignment, Mapping):
        labels = list(alignment)
        sequences = list(alignment.values())
        if not all(isinstance(s, str) for s in sequences):
            raise ToytreeError("Mapping values must be sequence strings.")
        if len({len(s) for s in sequences}) != 1:
            raise ToytreeError("Sequences must have the same nonzero length.")
        raw = np.asarray([list(s) for s in sequences], dtype=object)
    else:
        try:
            raw = np.asarray(alignment, dtype=object)
        except (ValueError, TypeError) as exc:
            raise ToytreeError(
                "Alignment must be a rectangular character array."
            ) from exc
        labels = (
            list(alignment.index)
            if isinstance(alignment, pd.DataFrame)
            else list(range(len(raw)))
            if raw.ndim
            else []
        )
    if raw.ndim != 2 or raw.shape[0] < minimum or raw.shape[1] == 0:
        raise ToytreeError(
            "Alignment requires at least two taxa and one site."
            if minimum == 2
            else "Alignment requires at least one taxon and one site."
        )
    labels = validate_labels(labels)
    codes = np.full(raw.shape, -1, dtype=np.int8)
    alphabet = {
        b: i for i, b in enumerate(_SYMBOLS if ambiguity == "fractional" else "ACGT")
    }
    missing = set("RYSWKMBDHVN-?.")
    for pos, value in np.ndenumerate(raw):
        if not isinstance(value, str) or len(value) != 1:
            raise ToytreeError(
                f"Expected one DNA character at row {pos[0]}, site {pos[1]}."
            )
        base = value.upper()
        if base in alphabet:
            codes[pos] = alphabet[base]
        elif base not in missing:
            raise ToytreeError(
                f"Invalid DNA character {value!r} at row {pos[0]}, site {pos[1]}."
            )
    return codes, labels


def _correct_counts(transitions, transversions, length, model):
    """Return a correction and an optional failure reason from exact counts."""
    if not length:
        return np.nan, "no_comparable_sites"
    p, q = transitions / length, transversions / length
    if model == "p":
        return p + q, None
    if model == "JC69":
        if 4 * (transitions + transversions) >= 3 * length:
            return np.nan, "saturated_JC69"
        return float(-0.75 * np.log1p(-4 * (p + q) / 3)), None
    if 2 * transitions + transversions >= length or 2 * transversions >= length:
        return np.nan, "saturated_K80"
    return float(-0.5 * np.log1p(-2 * p - q) - 0.25 * np.log1p(-2 * q)), None


def sequence_distance_matrix(
    alignment,
    *,
    model="p",
    deletion="pairwise",
    ambiguity="missing",
    base_frequencies=None,
    on_invalid="raise",
    full=False,
):
    """Estimate p, JC69, K80, F81 or TN93 distances from aligned DNA.

    Accept a name->sequence mapping, 2D character array, or DataFrame with
    taxa as rows. Names must be unique after string conversion; unnamed rows
    receive numeric string labels. Inputs are unchanged. Lowercase is accepted.

    ambiguity='missing' excludes all ambiguous observations. 'fractional'
    treats RYSWKMBDHV as uniform independent base distributions; N, ?, -, .
    remain missing. This is neither likelihood marginalization nor a genotype
    distance. Identical partial codes can yield positive off-diagonal distances.
    Pairwise deletion uses usable sites for each pair; complete deletion uses
    columns usable in every row. Diagonals are always zero.

    F81/TN93 use alignment-wide empirical base frequencies by default, after
    deletion. base_frequencies='pairwise' pools both rows at comparable sites.
    Alternatively supply four proportions in A,C,G,T order or a mapping with
    exactly those keys (finite, nonnegative, sum=1 within absolute 1e-12).
    Partial codes contribute uniform weights. Explicit frequencies are rejected
    for other models. F81 needs positive base diversity; TN93 needs all four
    frequencies positive. No pseudocounts are added.

    Undefined pairs raise ToytreeError; on_invalid='nan' instead emits one
    summary warning and retains NaNs. NJ/BIONJ require finite distances.
    Malformed supplied frequency arguments always raise.

    Return a labeled DataFrame. full=True returns distances, integer n_sites,
    model, deletion, invalid_pairs, ambiguity, frequency_source, base_frequencies
    (one row per unordered pair, or None for p/JC69/K80), and n_ambiguous_sites
    (retained sites involving at least one partial code). Count diagonals refer
    to each row alone. Counts do not quantify effective statistical information.
    """
    if model not in ("p", "JC69", "K80", "F81", "TN93"):
        raise ToytreeError("model must be 'p', 'JC69', 'K80', 'F81', or 'TN93'.")
    if ambiguity not in ("missing", "fractional"):
        raise ToytreeError("ambiguity must be 'missing' or 'fractional'.")
    frequency_source, supplied = _frequency_option(base_frequencies, model)
    if deletion not in ("pairwise", "complete"):
        raise ToytreeError("deletion must be 'pairwise' or 'complete'.")
    if on_invalid not in ("raise", "nan"):
        raise ToytreeError("on_invalid must be 'raise' or 'nan'.")
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    codes, labels = _alignment(alignment, ambiguity)
    if deletion == "complete":
        mask = (
            alignment.complete_mask(ambiguity)
            if isinstance(alignment, PreparedAlignment)
            else np.all(codes >= 0, axis=0)
        )
        codes = codes[:, mask]
    global_freq = (
        supplied
        if supplied is not None
        else (_empirical(codes) if frequency_source == "alignment" else None)
    )
    n = len(labels)
    distances = np.zeros((n, n))
    counts = np.zeros((n, n), dtype=np.int64) if full else None
    invalid = []
    frequency_rows = []
    ambiguous_counts = np.zeros_like(counts) if full else None
    fully_observed = bool(np.all(codes >= 0))
    has_partial = bool(np.any(codes >= 4))
    for i in range(n):
        if full:
            ambiguous_counts[i, i] = np.count_nonzero(codes[i] >= 4)
            counts[i, i] = np.count_nonzero(codes[i] >= 0)
        for j in range(i + 1, n):
            if fully_observed:
                a, b = codes[i], codes[j]
            else:
                valid = (codes[i] >= 0) & (codes[j] >= 0)
                a, b = codes[i, valid], codes[j, valid]
            total = len(a)
            partial = np.count_nonzero((a >= 4) | (b >= 4)) if has_partial else 0
            if full:
                ambiguous_counts[i, j] = ambiguous_counts[j, i] = partial
            if partial:
                _, ag, ct, tv = _PAIR_COUNTS[a, b].sum(axis=0)
            elif model != "TN93":
                # Preserve separate transition/transversion divisions, including
                # their rounding at zero-limb and joining boundaries.
                differences = np.bincount(np.abs(a - b), minlength=4)
                ag, ct = int(differences[2]), 0
                tv = int(differences[1] + differences[3])
            else:
                # Keep integer arithmetic and saturation boundaries for DNA.
                transition = np.abs(a - b) == 2
                ag = int(np.count_nonzero(transition & ((a == 0) | (a == 2))))
                ct = int(np.count_nonzero(transition)) - ag
                tv = int(np.count_nonzero(a != b)) - ag - ct
            if frequency_source is None:
                value, reason = _correct_counts(ag + ct, tv, total, model)
            else:
                freq = (
                    _empirical(np.concatenate([a, b]))
                    if frequency_source == "pairwise"
                    else global_freq
                )
                if full:
                    frequency_rows.append((labels[i], labels[j], *freq))
                value, reason = _composition_correction(ag, ct, tv, total, model, freq)
            if reason:
                invalid.append((labels[i], labels[j], reason))
            distances[i, j] = distances[j, i] = value
            if full:
                counts[i, j] = counts[j, i] = total
    if invalid:
        message = (
            f"{len(invalid)} invalid sequence-distance pair(s); first: {invalid[0]}."
        )
        if on_invalid == "raise":
            raise ToytreeError(message)
        warnings.warn(message, UserWarning, stacklevel=2)
    frame = pd.DataFrame(distances, index=labels, columns=labels)
    if not full:
        return frame
    return dict(
        distances=frame,
        n_sites=pd.DataFrame(counts, index=labels, columns=labels),
        ambiguity=ambiguity,
        frequency_source=frequency_source,
        base_frequencies=(
            pd.DataFrame(
                frequency_rows, columns=["taxon1", "taxon2", "A", "C", "G", "T"]
            )
            if frequency_source is not None
            else None
        ),
        n_ambiguous_sites=pd.DataFrame(ambiguous_counts, index=labels, columns=labels),
        model=model,
        deletion=deletion,
        invalid_pairs=pd.DataFrame(invalid, columns=["taxon1", "taxon2", "reason"]),
    )
