"""Safe text and terminal-cell measurements for the lightweight viewer."""

import unicodedata

from wcwidth import wcswidth

from toytree.data._src.metadata.validation import is_missing_scalar


def safe_text(value):
    """Escape terminal controls and bidirectional formatting before layout."""
    result = []
    for char in str(value):
        code = ord(char)
        if char in "\n\r\t":
            result.append({"\n": r"\n", "\r": r"\r", "\t": r"\t"}[char])
        elif unicodedata.category(char) in {
            "Cc",
            "Cs",
            "Zl",
            "Zp",
        } or unicodedata.bidirectional(char) in {
            "LRE",
            "RLE",
            "LRO",
            "RLO",
            "PDF",
            "LRI",
            "RLI",
            "FSI",
            "PDI",
        }:
            result.append(f"\\x{code:02x}" if code < 256 else f"\\u{code:04x}")
        else:
            result.append(char)
    return "".join(result)


def cell_width(text):
    """Return terminal cells, preserving combining and wide characters."""
    return max(0, wcswidth(text))


def display_value(value, missing=""):
    """Format raw scalar or container data without pandas coercion."""
    return safe_text(missing if is_missing_scalar(value) else value)
