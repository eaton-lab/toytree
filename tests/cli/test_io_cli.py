#!/usr/bin/env python

"""Tests for io CLI tree conversion behavior."""

import io
import tempfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from conftest import PytestCompat, metadata_bytes

import toytree
from toytree.cli._tree_transport import read_tree_auto
from toytree.cli.cli_io import run_io
from toytree.cli.subparsers import get_parser_io
from toytree.utils import ToytreeError


class TestIOCLI(PytestCompat):
    """Validate io command format conversion and metadata handling."""

    def setUp(self):
        """Create parser and temporary Newick input for each test."""
        self.tmpdir = Path(tempfile.mkdtemp(prefix="toytree-cli-io-"))
        self.parser = get_parser_io()
        self.tree_path = self.tmpdir / "tree.nwk"
        self.tree_path.write_text(
            "((a:1[&X=1],b:1[&X=2])90:1,c:1)100:0;\n",
            encoding="utf-8",
        )

    def test_help_uses_short_export_options(self):
        """Keep common export controls short and show accurate pipeline examples."""
        help_text = self.parser.format_help()
        self.assertIn("-m, --no-metadata", help_text)
        self.assertNotIn("--include-metadata", help_text)
        self.assertNotIn("--no-include-metadata", help_text)
        self.assertIn("toytree io -i TRE.nwk -m -o EXTENDED.nhx", help_text)
        self.assertIn("| toytree io -x -o PLAIN.nwk", help_text)

    def test_short_export_modes_and_compatibility_aliases(self):
        """NHX retains comments; plain Newick keeps native support and lengths."""
        def export(*flags):
            return self._run_capture_stdout(["-i", str(self.tree_path), *flags])

        metadata = export()
        self.assertIn("metadata_v2=", metadata)
        self.assertEqual(export("--include-metadata"), metadata)
        extended = export("-m")
        self.assertEqual(export("--no-metadata"), extended)
        self.assertEqual(export("--no-include-metadata"), extended)
        self.assertNotIn("metadata_v2=", extended)
        self.assertIn("[&X=1]", extended)
        self.assertIn(")90:", extended)
        plain = export("-x")
        self.assertNotIn("[", plain)
        self.assertIn(")90", plain)
        self.assertIn(")100", plain)
        self.assertEqual(plain, "((a:1,b:1)90:1,c:1)100;")
        self.assertEqual(export("-m", "-x"), plain)

    def _run_capture_stdout(self, argv):
        args = self.parser.parse_args(argv)
        stream = io.StringIO()
        with redirect_stdout(stream):
            run_io(args)
        return stream.getvalue().strip()

    def _run_capture(self, argv):
        args = self.parser.parse_args(argv)
        out = io.StringIO()
        err = io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            run_io(args)
        return out.getvalue().strip(), err.getvalue()

    def test_skip_missing_tags_exports_partial_feature(self):
        """Omit only missing tags while retaining native support and lengths."""
        out = self._run_capture_stdout([
            "-i", str(self.tree_path), "-x", "--write-single-feature", "X",
        ])
        self.assertEqual(out, "((a{1}:1,b{2}:1)90:1,c:1)100;")

    def test_removed_skip_missing_tags_flag(self):
        """The redundant option is absent from help and rejected by argparse."""
        self.assertNotIn("--skip-missing-tags", self.parser.format_help())
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.parser.parse_args(["--skip-missing-tags"])

    def test_default_newick_roundtrip_keeps_support_and_features(self):
        """Default text mode should keep support labels and metadata features."""
        out = self._run_capture_stdout(["-i", str(self.tree_path)])
        tree = toytree.tree(out)
        self.assertIn("X", tree.features)
        support = tree.get_node_data("support")
        self.assertIn(90.0, set(float(i) for i in support.dropna()))

    def test_metadata_out_writes_transport_tree_payload(self):
        """Metadata mode should serialize a transport payload with features intact."""
        outpath = self.tmpdir / "tree.nwk"
        args = self.parser.parse_args(["-i", str(self.tree_path), "-o", str(outpath)])
        run_io(args)
        tree = read_tree_auto(str(outpath))
        self.assertEqual(tree.ntips, 3)
        self.assertIn("X", tree.features)

    def test_metadata_in_metadata_out_pass_through_preserves_payload(self):
        """Metadata to metadata should pass through identical bytes in io mode."""
        tree = toytree.tree("((a:1,b:1):1,c:1);")
        inpath = self.tmpdir / "in.nwk"
        outpath = self.tmpdir / "out.nwk"
        payload = metadata_bytes(tree)
        inpath.write_bytes(payload)
        args = self.parser.parse_args(["-i", str(inpath), "-o", str(outpath)])
        run_io(args)
        self.assertEqual(outpath.read_bytes(), payload)

    def test_metadata_in_to_newick_roundtrip(self):
        """Metadata input should be converted back to parseable Newick text."""
        tree = toytree.tree("((a:1,b:1):1,c:1);")
        tree = tree.set_node_data("grp", {"a": "A", "b": "B"}, default="C")
        tree_path = self.tmpdir / "input.nwk"
        tree_path.write_bytes(metadata_bytes(tree))
        out = self._run_capture_stdout(["-i", str(tree_path)])
        roundtrip = toytree.tree(out)
        self.assertIn("grp", roundtrip.features)
        self.assertEqual(roundtrip.get_node_data("grp").iloc[0], "A")

    def test_nexus_output_by_flag(self):
        """--nexus should force Nexus output to stdout."""
        out = self._run_capture_stdout(["-i", str(self.tree_path), "--nexus"])
        self.assertTrue(out.startswith("#NEXUS"))

    def test_nexus_output_by_output_suffix(self):
        """Output .nex suffix should auto-enable Nexus serialization."""
        outpath = self.tmpdir / "tree.nex"
        args = self.parser.parse_args(["-i", str(self.tree_path), "-o", str(outpath)])
        run_io(args)
        text = outpath.read_text(encoding="utf-8")
        self.assertTrue(text.startswith("#NEXUS"))

    def test_nexus_output_quotes_special_tip_names(self):
        """Nexus output should quote translated labels that need escaping."""
        tree = toytree.rtree.unittree(3, seed=123)
        tree = tree.set_node_data(
            "name",
            {0: "alpha beta", 1: "x,y", 2: "q'r"},
        )
        tree_path = self.tmpdir / "quoted.nwk"
        tree_path.write_bytes(metadata_bytes(tree))

        out = self._run_capture_stdout(["-i", str(tree_path), "--nexus"])
        self.assertIn("'alpha beta'", out)
        self.assertIn("'x,y'", out)
        self.assertIn("'q''r'", out)
        parsed = toytree.tree(out)
        self.assertEqual(parsed.get_tip_labels(), ["alpha beta", "x,y", "q'r"])

    def test_exclude_features_retains_support_without_comments(self):
        """-x suppresses metadata comments while retaining native support labels."""
        out = self._run_capture_stdout(["-i", str(self.tree_path), "-x"])
        self.assertNotIn("[&", out)
        tree = toytree.tree(out)
        self.assertNotIn("X", tree.features)
        support = tree.get_node_data("support")
        self.assertEqual(set(support.dropna()), {90.0, 100.0})

    def test_custom_input_feature_parse_args(self):
        """Input parse options should ingest non-default NHX formatting."""
        nhx_path = self.tmpdir / "tree.nhx"
        nhx_path.write_text(
            "((a[&&NHX:state=1]:1,b[&&NHX:state=2]:1):1,c:1);\n",
            encoding="utf-8",
        )
        out = self._run_capture_stdout(
            [
                "-i",
                str(nhx_path),
                "--in-feature-prefix",
                "&&NHX:",
                "--in-feature-delim",
                ":",
                "--in-feature-assignment",
                "=",
                "--in-feature-unpack",
                "|",
            ]
        )
        tree = toytree.tree(out)
        self.assertIn("state", tree.features)
        self.assertEqual(float(tree.get_node_data("state").iloc[0]), 1.0)

    def test_custom_input_feature_unpack_parses_list_values(self):
        """Custom input unpack token should split list-like metadata values."""
        nhx_path = self.tmpdir / "tree_list.nhx"
        nhx_path.write_text(
            "((a[&state=0.1;0.9]:1,b[&state=0.2;0.8]:1):1,c:1);\n",
            encoding="utf-8",
        )
        out = self._run_capture_stdout(
            [
                "-i",
                str(nhx_path),
                "--in-feature-unpack",
                ";",
            ]
        )
        tree = toytree.tree(out)
        self.assertEqual(tree.get_node_data("state").iloc[0], [0.1, 0.9])

    def test_write_single_feature_outputs_curly_brace_labels(self):
        """--write-single-feature should emit name{value} labels on all nodes."""
        tree = toytree.tree("((a:1,b:1):1,c:1);")
        tree = tree.set_node_data("state", default=5)
        tree_path = self.tmpdir / "state.nwk"
        tree_path.write_bytes(metadata_bytes(tree))

        out = self._run_capture_stdout(
            [
                "-i",
                str(tree_path),
                "--no-include-metadata",
                "--write-single-feature",
                "state",
            ]
        )
        self.assertIn("{5}", out)
        roundtrip = toytree.tree(out)
        self.assertIn("trait", roundtrip.features)
        values = {float(i) for i in roundtrip.get_node_data("trait")}
        self.assertEqual(values, {5.0})

    def test_write_single_feature_with_exclude_features_still_writes_curly_labels(self):
        """-x should suppress comments, while --write-single-feature remains active."""
        tree = toytree.tree("((a:1,b:1):1,c:1);")
        tree = tree.set_node_data("state", default=5)
        tree_path = self.tmpdir / "state_x.nwk"
        tree_path.write_bytes(metadata_bytes(tree))

        out = self._run_capture_stdout(
            ["-i", str(tree_path), "-x", "--write-single-feature", "state"]
        )
        self.assertNotIn("[&", out)
        self.assertIn("{5}", out)

    def test_features_pack_custom_separator_writes_expected_values(self):
        """--features-pack should customize packed list-like metadata output."""
        tree = toytree.tree("((a:1,b:1):1,c:1);")
        tree = tree.set_node_data("posterior", default=[0.25, 0.75])
        tree_path = self.tmpdir / "packed.nwk"
        tree_path.write_bytes(metadata_bytes(tree))

        out = self._run_capture_stdout(
            ["-i", str(tree_path), "--no-include-metadata", "--features-pack", ";"]
        )
        self.assertIn("[&posterior=0.25;0.75]", out)
        parsed = toytree.tree(out, feature_unpack=";")
        self.assertEqual(parsed.get_node_data("posterior").iloc[0], [0.25, 0.75])

    def test_write_single_feature_rejected_with_nexus_flag(self):
        """--write-single-feature should error when --nexus output is requested."""
        args = self.parser.parse_args(
            ["-i", str(self.tree_path), "--nexus", "--write-single-feature", "X"]
        )
        with self.assertRaisesRegex(
            ToytreeError,
            "--write-single-feature is not supported for Nexus output",
        ):
            run_io(args)

    def test_write_single_feature_rejected_with_nexus_output_suffix(self):
        """--write-single-feature should error for .nex/.nexus output suffixes."""
        outpath = self.tmpdir / "out.nex"
        args = self.parser.parse_args(
            [
                "-i",
                str(self.tree_path),
                "-o",
                str(outpath),
                "--write-single-feature",
                "X",
            ]
        )
        with self.assertRaisesRegex(
            ToytreeError,
            "--write-single-feature is not supported for Nexus output",
        ):
            run_io(args)

    def test_features_pack_conflict_raises(self):
        """Packed-value separator cannot match metadata delimiters."""
        args = self.parser.parse_args(
            [
                "-i",
                str(self.tree_path),
                "--features-pack",
                ",",
            ]
        )
        with self.assertRaisesRegex(
            ToytreeError,
            "--features-pack cannot match --features-delim or --features-assignment",
        ):
            run_io(args)

    def test_multitree_input_warns_and_uses_first_tree_by_default(self):
        """Multitree text input should warn and emit the first tree by default."""
        mtree_path = self.tmpdir / "trees.nwk"
        mtree_path.write_text("((a,b),c);\n((a,c),b);\n", encoding="utf-8")

        out, err = self._run_capture(["-i", str(mtree_path)])

        self.assertIn("Loading only the first tree", err)
        self.assertEqual(toytree.tree(out).write(dist_formatter=None), "((a,b),c);")

    def test_multitree_input_selects_requested_tree_without_warning(self):
        """Explicit --index should select one multitree entry without warning."""
        mtree_path = self.tmpdir / "trees_idx.nwk"
        mtree_path.write_text("((a,b),c);\n((a,c),b);\n", encoding="utf-8")

        out, err = self._run_capture(["-i", str(mtree_path), "--index", "1"])

        self.assertEqual(err, "")
        self.assertEqual(toytree.tree(out).write(dist_formatter=None), "((a,c),b);")

    def test_multitree_input_index_zero_suppresses_default_warning(self):
        """Explicit --index 0 should select the first tree without warning."""
        mtree_path = self.tmpdir / "trees_zero.nwk"
        mtree_path.write_text("((a,b),c);\n((a,c),b);\n", encoding="utf-8")

        out, err = self._run_capture(["-i", str(mtree_path), "--index", "0"])

        self.assertEqual(err, "")
        self.assertEqual(toytree.tree(out).write(dist_formatter=None), "((a,b),c);")

    def test_multitree_input_rejects_negative_index(self):
        """Negative --index values should raise a clear range error."""
        mtree_path = self.tmpdir / "trees_neg.nwk"
        mtree_path.write_text("((a,b),c);\n((a,c),b);\n", encoding="utf-8")
        args = self.parser.parse_args(["-i", str(mtree_path), "--index", "-1"])

        with self.assertRaisesRegex(ToytreeError, "--index -1 is out of range"):
            run_io(args)

    def test_multitree_input_rejects_out_of_range_index(self):
        """Out-of-range --index values should raise a clear range error."""
        mtree_path = self.tmpdir / "trees_oob.nwk"
        mtree_path.write_text("((a,b),c);\n((a,c),b);\n", encoding="utf-8")
        args = self.parser.parse_args(["-i", str(mtree_path), "--index", "2"])

        with self.assertRaisesRegex(ToytreeError, "--index 2 is out of range"):
            run_io(args)

    def test_single_tree_input_accepts_index_zero(self):
        """Single-tree input should allow explicit --index 0."""
        out, err = self._run_capture(["-i", str(self.tree_path), "--index", "0"])

        self.assertEqual(err, "")
        self.assertEqual(toytree.tree(out).ntips, 3)

    def test_single_tree_input_rejects_nonzero_index(self):
        """Single-tree input should reject nonzero indexes."""
        args = self.parser.parse_args(["-i", str(self.tree_path), "--index", "1"])

        with self.assertRaisesRegex(
            ToytreeError,
            "--index 1 is invalid for input containing a single tree",
        ):
            run_io(args)
