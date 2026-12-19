"""Discovery contracts for data commands, independent of scientific imports."""


def data_contract(command):
    """Describe mode selection, validation stages, and portable output contracts."""
    getter = command.startswith("get-")
    loader = command == "load-data"
    result = {
        "input": "One tree from -i or stdin; imported data cannot share tree stdin.",
        "selectors": {
            "syntax": ["name", "integer", "idx:integer", "name:literal", "~regex"],
            "order": "node index",
            "get": "Union of matches, intersected with tips when --tips-only is set.",
            "set": (
                "Duplicate queries and conflicting overlaps are errors; "
                "--inherit retains descendant precedence."
            ),
        },
        "representation": (
            "dtype parses values; type declares categorical or "
            "probabilities interpretation."
        ),
        "validation": {
            "early": ["option applicability", "selector syntax", "destination paths"],
            "after_input": [
                "query matches",
                "feature existence",
                "retained values",
                "metadata consistency",
            ],
        },
        "publication": (
            "Complete serialization before atomic file replacement or "
            "stdout; existing permissions retained."
        ),
    }
    if getter:
        result.update(
            {
                "empty_flags": (
                    "Explicit --nodes and --features require at least one"
                    " value; omission selects all."
                ),
                "empty_results": (
                    "A valid empty intersection returns zero rows; "
                    "metadata retains declarations with zero counts."
                ),
                "output_modes": [
                    "delimited table",
                    "human-readable table",
                    "metadata",
                    "long probabilities",
                    "lossless JSON",
                ],
                "mutually_exclusive": [
                    ["--long", flag]
                    for flag in ("--metadata", "--json", "--index-by-name")
                ],
                "formatting": {
                    "precedence": [
                        "JSON ignores presentation options",
                        "metadata text and --human-readable override separator",
                    ],
                    "float_format": (
                        "One printf floating conversion: e/E/f/F/g/G, "
                        "e.g. %.6f; only formats floating values."
                    ),
                    "separator": "One character for delimited output.",
                    "index_by_name": "Presentation only; duplicate names are allowed.",
                },
                "json": (
                    "Typed node-indexed record; reload with load-data "
                    "--from-json. --metadata --json omits node values."
                ),
            }
        )
        result["validation"]["early"] += [
            "active formatting",
            "duplicate feature selections",
        ]
    else:
        result.update(
            {
                "requires": ["exactly one of --table or --from-json"]
                if loader
                else ["--feature with assignments, --default, or metadata edits"],
                "mutually_exclusive": [
                    ["--validate-only", "--output"],
                    ["--clear-metadata", "--remove-note"],
                ],
                "output": (
                    "Metadata-preserving Newick; --validate-only checks "
                    "portable serialization and writes only a stderr "
                    "summary."
                ),
                "table": {
                    "mode": (
                        "Table options require --table, even when "
                        "explicitly supplied with default values."
                    ),
                    "update": (
                        "Retain unlisted nodes by default; --replace "
                        "fills unlisted nodes with NaN."
                    ),
                    "separator": (
                        "Literal character or whitespace; quoted fields "
                        "and empty cells are preserved."
                    ),
                    "missing": (
                        "Empty cells become null by default; explicit "
                        "missing tokens replace that default."
                    ),
                },
                "metadata": (
                    "Patch one feature without changing unspecified "
                    "values or declarations; probabilities retain "
                    "declared component order."
                ),
                "dependencies": {
                    "--inherit": "--set",
                    "--dtype": "--set or --default",
                    "--state-label-dtype": "--state-labels",
                },
                "empty_flags": (
                    "Explicit --set requires at least one assignment; "
                    "metadata-only edits omit it."
                ),
            }
        )
        if command == "set-node-data":
            result["requires"] = ["choose --feature edits, --table, or --from-json"]
        result["validation"]["early"] += [
            "assignment values and duplicates",
            "metadata flag dependencies",
            "table option syntax",
        ]
        result["validation"]["after_input"] += [
            "table dimensions and columns",
            "JSON/tree identity",
            "retained state-label dtype",
        ]
    if loader:
        result.pop("dependencies")
        result.pop("empty_flags")
        result["metadata"] = (
            "Table imports retain existing metadata; typed JSON "
            "restores selected declarations exactly."
        )
        result["mutually_exclusive"] = [
            ["--table", "--from-json"],
            ["--validate-only", "--output"],
        ]
        result["validation"]["early"] = [
            "option applicability",
            "table option syntax",
            "destination paths",
        ]
    elif command == "set-data":
        result.pop("table")
        result["validation"]["early"].remove("table option syntax")
        result["validation"]["after_input"].remove("table dimensions and columns")
        result["validation"]["after_input"].remove("JSON/tree identity")
    return result
