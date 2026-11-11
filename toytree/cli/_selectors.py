"""Tree-independent selector syntax shared by CLI workflows."""

import re


def validate_selectors(queries):
    """Validate syntax now; resolve names and indices only after reading the tree."""
    for query in queries:
        if type(query) is int:
            continue
        if not isinstance(query, str) or not query:
            raise ValueError(
                "node selectors must be nonempty strings or integer indices"
            )
        if query.startswith("idx:") and not re.fullmatch(r"-?[0-9]+", query[4:]):
            raise ValueError(f"Invalid index selector {query!r}; use idx:integer")
        if query.startswith("~"):
            try:
                re.compile(query[1:])
            except re.error as exc:
                raise ValueError(f"Invalid regex selector {query!r}: {exc}") from exc
