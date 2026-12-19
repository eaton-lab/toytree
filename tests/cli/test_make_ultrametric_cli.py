#!/usr/bin/env python

import io
import json
import tempfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from conftest import PytestCompat

import toytree
from toytree.cli.cli_make_ultrametric import (
    _parse_calibrations,
    run_make_ultrametric,
)
from toytree.cli.subparsers import (
    NEGATIVE_CAL_QUERY_PREFIX,
    get_parser_make_ultrametric,
    normalize_calibration_argv,
)
from toytree.core.apis import TreeModAPI
from toytree.utils import ToytreeError


class TestMakeUltrametricCLI(PytestCompat):
    """CLI regression tests for make-ultrametric."""

    def setUp(self):
        """Create a temporary non-ultrametric input tree."""
        self.tmpdir = Path(tempfile.mkdtemp(prefix="toytree-cli-make-ultrametric-"))
        self.tree_path = self.tmpdir / "tree.nwk"
        # non-ultrametric input
        self.tree_path.write_text("((a:1,b:2):1,c:1);\n", encoding="utf-8")
        self.parser = get_parser_make_ultrametric()

    def _run_capture_stdout(self, argv):
        args = self.parser.parse_args(argv)
        stream = io.StringIO()
        with redirect_stdout(stream):
            run_make_ultrametric(args)
        return stream.getvalue().strip()

    def test_extend_method_makes_tree_ultrametric(self):
        """Extend mode should emit an ultrametric tree."""
        out_nwk = self._run_capture_stdout(
            ["-i", str(self.tree_path), "--method", "extend"]
        )
        tree = toytree.tree(out_nwk)
        self.assertTrue(tree.is_ultrametric())

    def test_removed_full_flag_explains_replacement(self):
        """Removed stderr reports identify the supported replacements."""
        err = io.StringIO()
        with redirect_stderr(err), self.assertRaises(SystemExit):
            self.parser.parse_args(["--full"])
        self.assertIn("--stats", err.getvalue())
        self.assertIn("--report", err.getvalue())

    def test_correlated_method_json_summary(self):
        """Correlated PL mode should save a structured report."""
        args = self.parser.parse_args(
            [
                "-i",
                str(self.tree_path),
                "--method",
                "correlated",
                "--lam",
                "0.5",
                "--max-iter",
                "200",
                "--max-fun",
                "200",
                "--max-refine",
                "2",
                "--report",
                str(self.tmpdir / "fit.json"),
            ]
        )
        out = io.StringIO()
        err = io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            run_make_ultrametric(args)
        tree = toytree.tree(out.getvalue().strip())
        self.assertTrue(tree.is_ultrametric())
        payload = json.loads((self.tmpdir / "fit.json").read_text())["diagnostics"]
        self.assertEqual(payload["model"], "correlated")
        self.assertNotIn("PHIIC", payload)
        self.assertIn("penalized_pseudologlik", payload)
        self.assertEqual(payload["observation_model"], "fractional_poisson")

    def test_discrete_scalar_json_summary(self):
        """A fixed discrete category count should be reported in JSON."""
        args = self.parser.parse_args(
            [
                "-i",
                str(self.tree_path),
                "--method",
                "discrete",
                "--ncat",
                "2",
                "--max-iter",
                "200",
                "--max-fun",
                "200",
                "--max-refine",
                "2",
                "--report",
                str(self.tmpdir / "fit.json"),
            ]
        )
        out = io.StringIO()
        err = io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            run_make_ultrametric(args)
        tree = toytree.tree(out.getvalue().strip())
        self.assertTrue(tree.is_ultrametric())
        payload = json.loads((self.tmpdir / "fit.json").read_text())["diagnostics"]
        self.assertEqual(payload["model"], "discrete")
        self.assertEqual(payload["ncategories"], 2)
        self.assertNotIn("PHIIC", payload)
        self.assertNotIn("search", payload)

    def test_discrete_requires_ncategories(self):
        """Discrete mode should require at least one ncategory value."""
        args = self.parser.parse_args(
            ["-i", str(self.tree_path), "--method", "discrete"]
        )
        with self.assertRaises(ValueError):
            run_make_ultrametric(args)

    def test_lam_must_be_positive(self):
        """Nonpositive lambda values should be rejected."""
        args = self.parser.parse_args(
            [
                "-i",
                str(self.tree_path),
                "--method",
                "uncorrelated_lognormal",
                "--lam",
                "-0.1",
            ]
        )
        with self.assertRaises(ValueError):
            run_make_ultrametric(args)

    def test_parse_calibrations_single_and_range(self):
        """CLI calibration parsing should support fixed ages and ranges."""
        tree = toytree.tree("((a:1,b:1):1,c:1);")
        mrca = tree.get_mrca_node("a", "b")
        cals = _parse_calibrations(tree, ["-1=1.0", f"{mrca.idx}=0.1-0.2"])
        self.assertIn(tree[-1].idx, cals)
        self.assertEqual(cals[tree[-1].idx], (1.0, 1.0))
        self.assertEqual(cals[mrca.idx], (0.1, 0.2))

    def test_parse_calibrations_rejects_tip_and_negative_ages(self):
        """Unsupported calibration domains fail before fitting."""
        tree = toytree.tree("((a:1,b:1):1,c:1);")
        with self.assertRaises(ValueError):
            _parse_calibrations(tree, ["a=0.1"])
        with self.assertRaises(ValueError):
            _parse_calibrations(tree, ["-1=-0.1"])

    def test_cli_calibrations_accept_negative_node_query_token(self):
        """Negative node queries should be normalized before parsing."""
        argv = normalize_calibration_argv(
            ["-i", str(self.tree_path), "--method", "clock", "-c", "-1=1.0"]
        )
        args = self.parser.parse_args(argv)
        self.assertEqual(args.calibrations, [f"{NEGATIVE_CAL_QUERY_PREFIX}1=1.0"])

    def test_correlated_method_runs(self):
        """Correlated PL mode should run and emit an ultrametric tree."""
        out_nwk = self._run_capture_stdout(
            [
                "-i",
                str(self.tree_path),
                "--method",
                "correlated",
                "--lam",
                "0.5",
                "--max-iter",
                "200",
                "--max-fun",
                "200",
                "--max-refine",
                "2",
                "--nstarts",
                "2",
                "--ncores",
                "2",
                "--seed",
                "3",
            ]
        )
        tree = toytree.tree(out_nwk)
        self.assertTrue(tree.is_ultrametric())

    def test_discrete_candidate_list_is_rejected_by_parser(self):
        """The CLI no longer performs category-count model selection."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                [
                    "-i",
                    str(self.tree_path),
                    "--method",
                    "discrete",
                    "--ncat",
                    "1",
                    "2",
                ]
            )

    def test_penalized_methods_require_lambda(self):
        """Penalized fits require an explicit smoothing multiplier."""
        for method in ("relaxed", "uncorrelated_lognormal", "correlated"):
            args = self.parser.parse_args(
                ["-i", str(self.tree_path), "--method", method]
            )
            with self.assertRaises(ValueError):
                run_make_ultrametric(args)

    def test_removed_estimate_flag_fails_at_parse_time(self):
        """The removed estimate flag should be rejected by the parser."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                ["-i", str(self.tree_path), "--method", "clock", "--estimate", "3"]
            )

    def test_failed_fit_saves_requested_report_but_never_writes_tree(self):
        """A failed fit reports diagnostics, raises, and leaves stdout empty."""
        args = self.parser.parse_args(
            [
                "-i",
                str(self.tree_path),
                "--method",
                "clock",
                "--report",
                str(self.tmpdir / "fit.json"),
            ]
        )
        failed = {
            "model": "clock",
            "tree": toytree.tree("(a:1,b:1);"),
            "converged": False,
            "solution_stable": None,
            "fit_usable": False,
            "failure_reasons": ["optimizer_not_converged"],
            "optimizer_message": "iteration limit reached",
        }
        out = io.StringIO()
        err = io.StringIO()
        with (
            patch.object(TreeModAPI, "edges_make_ultrametric", return_value=failed),
            redirect_stdout(out),
            redirect_stderr(err),
        ):
            with self.assertRaisesRegex(
                ToytreeError, "clock fit is unusable.*optimizer_not_converged"
            ):
                run_make_ultrametric(args)

        self.assertEqual(out.getvalue(), "")
        payload = json.loads((self.tmpdir / "fit.json").read_text())["diagnostics"]
        self.assertFalse(payload["fit_usable"])
        self.assertEqual(payload["failure_reasons"], ["optimizer_not_converged"])
        self.assertEqual(payload["optimizer_message"], "iteration limit reached")
