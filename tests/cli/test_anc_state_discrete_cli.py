#!/usr/bin/env python

"""Regression tests for nested anc-state ctmc fitting and reconstruction."""

from __future__ import annotations

import io
import json
import tempfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from conftest import PytestCompat

import toytree
from toytree.cli._tree_transport import read_tree_auto
from toytree.cli.cli_anc_state import run_anc_state
from toytree.cli.subparsers import get_parser_anc_state


class TestAncStateDiscreteCLI(PytestCompat):
    """Validate discrete CTMC fitting and ancestral-state CLI behavior."""

    def setUp(self):
        """Create a small tree with one discrete tip feature for testing."""
        self.tmpdir = Path(tempfile.mkdtemp(prefix="toytree-cli-anc-state-ctmc-"))
        self.tree_path = self.tmpdir / "tree.nwk"
        self.tree_path.write_text(
            "((a[&X=A]:1,b[&X=B]:1):1,c[&X=A]:1);\n",
            encoding="utf-8",
        )
        self.parser = next(
            a for a in get_parser_anc_state()._actions if a.dest == "method"
        ).choices["ctmc"]

    def _run_capture(self, argv):
        """Run command args and return captured stdout and stderr strings."""
        args = self.parser.parse_args(argv)
        out = io.StringIO()
        err = io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            run_anc_state(args)
        return out.getvalue().strip(), err.getvalue().strip()

    def test_default_outputs_newick_with_packed_posteriors(self):
        """Default mode should emit Newick with MAP and packed posterior metadata."""
        out, err = self._run_capture(
            ["-i", str(self.tree_path), "-f", "X", "-n", "2", "-m", "ER"]
        )
        tree = toytree.tree(out)
        self.assertIn("X_anc", tree.features)
        self.assertIn("X_anc_posterior", tree.features)
        posterior = tree.get_node_data("X_anc_posterior").dropna().iloc[0]
        self.assertIsInstance(posterior, tuple)
        self.assertEqual(len(posterior), 2)
        self.assertAlmostEqual(sum(float(i) for i in posterior), 1.0, places=6)
        self.assertEqual("", err)

    def test_metadata_output_writes_transport_payload(self):
        """Metadata mode should emit transport payload containing a ToyTree."""
        out_path = self.tmpdir / "anc.nwk"
        args = self.parser.parse_args(
            [
                "-i",
                str(self.tree_path),
                "-f",
                "X",
                "-n",
                "2",
                "-o",
                str(out_path),
            ]
        )
        run_anc_state(args)
        obj = read_tree_auto(str(out_path))
        self.assertIn("X_anc", obj.features)
        self.assertIn("X_anc_posterior", obj.features)
        posterior = obj.get_node_data("X_anc_posterior").dropna().iloc[0]
        self.assertFalse(isinstance(posterior, str))

    def test_json_summary_reports_stationary_and_root_distributions(self):
        """Expose derived frequencies separately from the resolved root prior."""
        _, err = self._run_capture(
            [
                "-i",
                str(self.tree_path),
                "-f",
                "X",
                "-n",
                "2",
                "-m",
                "ER",
                "--results-dir",
                str(self.tmpdir / "results"),
            ]
        )
        from toytree.cli._anc_state_results import decode_value

        payload = decode_value(
            json.loads((self.tmpdir / "results" / "results.json").read_text())[
                "model_fit"
            ]
        )
        self.assertEqual(payload["state_labels"], ("A", "B"))
        for value in payload["state_frequencies"]:
            self.assertAlmostEqual(value, 0.5)
        for value in payload["root_prior"]:
            self.assertAlmostEqual(value, 0.5)

    def test_missing_trait_feature_raises(self):
        """Trait lookup should fail when requested feature is not on the tree."""
        args = self.parser.parse_args(["-i", str(self.tree_path), "-f", "Z", "-n", "2"])
        with self.assertRaises(ValueError):
            run_anc_state(args)

    def test_output_format_option_is_not_supported(self):
        """Legacy output-format arg should be rejected by parser."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                [
                    "-i",
                    str(self.tree_path),
                    "-f",
                    "X",
                    "-n",
                    "2",
                    "--output-format",
                    "tsv",
                ]
            )

    def test_meta_base_option_is_not_supported(self):
        """Reconstruction metadata base arg should be rejected by parser."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                [
                    "-i",
                    str(self.tree_path),
                    "-f",
                    "X",
                    "-n",
                    "2",
                    "--meta-base",
                    "Y",
                ]
            )

    def test_posterior_mode_option_is_not_supported(self):
        """Posterior mode arg should be rejected by parser."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                [
                    "-i",
                    str(self.tree_path),
                    "-f",
                    "X",
                    "-n",
                    "2",
                    "--posterior-mode",
                    "split",
                ]
            )

    def test_posterior_separator_option_is_not_supported(self):
        """Posterior separator arg should be rejected by parser."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                [
                    "-i",
                    str(self.tree_path),
                    "-f",
                    "X",
                    "-n",
                    "2",
                    "--posterior-sep",
                    ",",
                ]
            )

    def test_trait_option_is_not_supported(self):
        """Legacy trait arg should be rejected by parser."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                [
                    "-i",
                    str(self.tree_path),
                    "-t",
                    "X",
                    "-n",
                    "2",
                ]
            )

    def test_output_feature_formatting_options_are_not_supported(self):
        """Output formatting should be handled via `toytree io`, not this command."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                [
                    "-i",
                    str(self.tree_path),
                    "-f",
                    "X",
                    "-n",
                    "2",
                    "--features-prefix",
                    "&&NHX:",
                ]
            )

    def test_full_option_is_not_supported(self):
        """Legacy text-summary flag should be rejected by the parser."""
        with self.assertRaises(SystemExit):
            self.parser.parse_args(
                [
                    "-i",
                    str(self.tree_path),
                    "-f",
                    "X",
                    "-n",
                    "2",
                    "--full",
                ]
            )

    def test_results_save_structured_fit_summary(self):
        """The result bundle should preserve model-fit statistics in typed JSON."""
        _, err = self._run_capture(
            [
                "-i",
                str(self.tree_path),
                "-f",
                "X",
                "-n",
                "2",
                "--results-dir",
                str(self.tmpdir / "results"),
            ]
        )
        from toytree.cli._anc_state_results import decode_value

        payload = decode_value(
            json.loads((self.tmpdir / "results" / "results.json").read_text())[
                "model_fit"
            ]
        )
        self.assertEqual(payload["nobs"], 3)
        self.assertEqual(payload["model"], "ER")
        self.assertEqual(payload["nstates"], 2)
        self.assertIn("AIC", payload["information_criteria"])
        self.assertIn("qmatrix", payload)
        self.assertNotIn("relative_rates", payload)

    def test_warns_when_internal_node_states_are_present(self):
        """CLI should surface the shared API warning for constrained nodes."""
        tree = toytree.tree(self.tree_path)
        tree = tree.set_node_data(
            "X",
            {0: "A", 1: "B", 2: "A", 3: "B"},
            default=None,
            inplace=False,
        )
        internal_path = self.tmpdir / "tree_internal.nwk"
        internal_path.write_text(tree.write(features=["X"]) + "\n", encoding="utf-8")

        out, err = self._run_capture(
            ["-i", str(internal_path), "-f", "X", "-n", "2", "-m", "ER"]
        )
        self.assertIn("warning:", err)
        self.assertIn("1 non-missing internal node state(s)", err)
        self.assertIn("treated as fixed constraints", err)
        self.assertTrue(out.endswith(";"))
