"""Shared lightweight parsing and help conventions for nested CLI methods."""

from argparse import SUPPRESS, ArgumentError, _SubParsersAction

from ._help_links import workflow_help
from .subparsers import SingleMetavarHelpFormatter


class _PrefixChoices(dict):
    """Accept prefixes until the method action resolves them."""

    def __contains__(self, key):
        return super().__contains__(key) or any(name.startswith(key) for name in self)


class MethodAction(_SubParsersAction):
    """Resolve unambiguous method prefixes using ordinary argparse errors."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._name_parser_map = _PrefixChoices(self._name_parser_map)
        self.choices = self._name_parser_map

    def __call__(self, parser, namespace, values, option_string=None):
        token = values[0]
        if token not in self.choices.keys():
            matches = [name for name in self.choices if name.startswith(token)]
            if len(matches) != 1:
                raise ArgumentError(
                    self,
                    f"ambiguous method prefix {token!r}; matches: {', '.join(matches)}",
                )
            values = [matches[0], *values[1:]]
        return super().__call__(parser, namespace, values, option_string)


def help_kwargs(prog, summary, details, examples, formatter=SingleMetavarHelpFormatter):
    """Return the shared banner, aligned descriptions, and example footer."""
    rule = "-" * 67
    return dict(
        prog=prog,
        usage=f"{prog} [options]",
        add_help=False,
        formatter_class=lambda prog: formatter(prog, width=120, max_help_position=120),
        description=(
            f"{rule}\n| {prog}: {summary}\n{rule}\n"
            + "\n".join(f"| {line}" for line in details)
            + f"\n{rule}"
        ),
        epilog="Examples\n--------\n"
        + "\n".join(f"$ {ex}" for ex in examples)
        + workflow_help(prog),
    )


def add_help_option(parser):
    """Add a final Options group containing help."""
    parser.add_argument_group("Options").add_argument(
        "-h",
        "--help",
        action="help",
        default=SUPPRESS,
        help="show this help message and exit",
    )
