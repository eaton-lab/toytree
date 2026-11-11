"""Atomic CLI publication without scientific imports."""

import os
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path


def validate_destination(output):
    """Reject detectable output-path errors without creating or replacing files."""
    if output is None or str(output) == "-":
        return
    if not str(output):
        raise ValueError("output requires a nonempty file path")
    path = Path(output)
    if path.is_dir():
        raise ValueError("output must be a file, not a directory")
    if not path.parent.is_dir():
        raise ValueError("output directory does not exist")


def publish(payload, output):
    """Atomically replace files only after complete serialization."""
    if output is None or str(output) == "-":
        stream = sys.stdout.buffer if isinstance(payload, bytes) else sys.stdout
        stream.write(payload)
        stream.flush()
        return
    with staged_file(payload, output) as commit:
        commit()


@contextmanager
def staged_file(payload, output):
    """Stage a complete file and yield its atomic publication callback.

    Several outputs can be staged before any is published. Each replacement
    is atomic; this does not promise a filesystem transaction across paths.
    """
    path = Path(output)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=path.parent, prefix=f".{path.name}.", delete=False
        ) as handle:
            tmp = Path(handle.name)
            handle.write(
                payload if isinstance(payload, bytes) else payload.encode("utf-8")
            )
        if path.exists():
            os.chmod(tmp, path.stat().st_mode & 0o777)
        yield lambda: os.replace(tmp, path)
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)


def protect_input_file(source, output, *, tree_input=False, message=None):
    """Reject output aliases of a file input before consuming or replacing it.

    Tree readers additionally accept inline Newick/NEXUS and URLs; specification
    readers accept paths and stdin. No files are created by this check.
    """
    if source is None or output is None or str(source) == "-" or str(output) == "-":
        return
    text = str(source).strip()
    if tree_input and text.startswith(("(", "[", "#", "http://", "https://")):
        return
    path, target = Path(source), Path(output)
    try:
        exists = path.exists()
    except OSError:
        if tree_input:
            return  # Long single-tip inline Newick is not a filesystem path.
        raise
    same = path.resolve() == target.resolve() if not tree_input or exists else False
    if not same and exists and target.exists():
        same = path.samefile(target)
    if same:
        raise ValueError(
            message or "Output cannot overwrite the input file; choose another -o path."
        )
