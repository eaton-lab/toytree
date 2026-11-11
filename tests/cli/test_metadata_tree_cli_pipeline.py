#!/usr/bin/env python

import tempfile
from pathlib import Path

from conftest import PytestCompat

import toytree
from toytree.cli._tree_transport import read_tree_auto
from toytree.cli.cli_prune import run_prune
from toytree.cli.cli_root import run_root
from toytree.cli.cli_set_node_data import run_set_node_data
from toytree.cli.subparsers import (
    get_parser_prune,
    get_parser_root,
    get_parser_set_node_data,
)
from toytree.core.tree import ToyTree


class TestMetadataTreeCLIPipeline(PytestCompat):
    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp(prefix="toytree-cli-metadata-pipe-"))
        self.tree_path = self.tmpdir / "tree.nwk"
        self.tree_path.write_text("((a:1,b:1):1,c:1);\n", encoding="utf-8")

    def test_root_metadata_out_then_prune_text_out(self):
        root_parser = get_parser_root()
        tree_path = self.tmpdir / "rooted.nwk"
        root_args = root_parser.parse_args(
            ["outgroup", "-i", str(self.tree_path), "-n", "a", "-o", str(tree_path)]
        )
        run_root(root_args)
        self.assertTrue(tree_path.exists())

        prune_parser = get_parser_prune()
        out_path = self.tmpdir / "pruned.nwk"
        prune_args = prune_parser.parse_args(
            ["-i", str(tree_path), "-n", "a", "b", "-o", str(out_path)]
        )
        run_prune(prune_args)
        out_tree = toytree.tree(out_path)
        self.assertEqual(out_tree.ntips, 2)

    def test_set_node_data_metadata_out(self):
        parser = get_parser_set_node_data()
        out_path = self.tmpdir / "setdata.nwk"
        args = parser.parse_args(
            [
                "-i",
                str(self.tree_path),
                "--feature",
                "score",
                "--set",
                "a=1.0",
                "--default",
                "0.0",
                "--output",
                str(out_path),
            ]
        )
        run_set_node_data(args)
        obj = read_tree_auto(str(out_path))
        self.assertIsInstance(obj, ToyTree)
        self.assertIn("score", obj.features)
