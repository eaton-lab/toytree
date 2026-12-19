"""Small shared scanners for quotes, comments, and serialized tree boundaries."""

import re

from toytree.utils import ToytreeError


def quoted_end(text, start):
    """Find a Newick single-quoted label, honoring doubled apostrophes."""
    idx = start + 1
    while idx < len(text):
        if text[idx] == "'":
            if idx + 1 < len(text) and text[idx + 1] == "'":
                idx += 2
                continue
            return idx
        idx += 1
    raise ToytreeError("Unclosed quoted Newick label.")


_BLOCK_CHAR = re.compile(r"[()[\]{}]")


def protected_end(text, start):
    """Skip a quoted label or a balanced square/curly comment block."""
    if text[start] == "'":
        return quoted_end(text, start)
    pairs = {"[": "]", "{": "}", "(": ")"}
    stack = [pairs[text[start]]]
    for match in _BLOCK_CHAR.finditer(text, start + 1):
        char = match.group()
        if char in pairs:
            stack.append(pairs[char])
        else:
            if char != stack.pop():
                raise ToytreeError("Newick string metadata blocks are imbalanced")
            if not stack:
                return match.start()
    raise ToytreeError("Newick string metadata blocks are imbalanced")


def split_outside(text, separators):
    """Yield alternating text and separators, preserving protected spans."""
    if not any(char in text for char in "'[]{}"):
        yield from re.split(f"([{re.escape(separators)}])", text)
        return
    start = idx = 0
    while idx < len(text):
        char = text[idx]
        if char in "'[{":
            idx = protected_end(text, idx) + 1
            continue
        if char in "]}":
            raise ToytreeError("Newick string metadata blocks are imbalanced")
        if char in separators:
            yield text[start:idx]
            yield char
            start = idx + 1
        idx += 1
    yield text[start:]


def compact_text(text, sub=""):
    """Remove formatting whitespace outside quoted labels and comments."""
    if not re.search(r"\s", text):
        return text
    output = []
    idx = 0
    while idx < len(text):
        if text[idx] in "'[{":
            end = protected_end(text, idx) + 1
            output.append(text[idx:end])
            idx = end
        else:
            output.append(sub if text[idx].isspace() else text[idx])
            idx += 1
    return "".join(output)


def tree_records(text):
    """Split semicolon-terminated records without splitting quoted data."""
    if text.count(";") == 1 and text.rstrip().endswith(";"):
        return [compact_text(text.strip())]
    chunks = list(split_outside(text, ";"))
    if chunks[-1].strip():
        raise ToytreeError("Tree text must end with ';'.")
    return [compact_text(chunk) + ";" for chunk in chunks[::2][:-1] if chunk.strip()]


_UNSAFE_LABEL = re.compile(r"[\s():;,\[\]{}']")


def quote_label(value):
    """Quote a literal label only when delimiters or whitespace require it."""
    text = str(value)
    if _UNSAFE_LABEL.search(text):
        return "'" + text.replace("'", "''") + "'"
    return text
