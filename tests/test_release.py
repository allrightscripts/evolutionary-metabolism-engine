"""Packaging resources and manuscript pointers used by the public CLI."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import re
import unittest

from eme.cli import main, presets
from eme.config import load_settings


class ReleaseTests(unittest.TestCase):
    def test_every_preset_loads_and_references_the_distributed_paper(self):
        def check_boxes(node, path):
            if isinstance(node, list):
                for item in node:
                    check_boxes(item,path)
            if isinstance(node,dict):
                if "description" in node and "value" in node:
                    match=re.search(r'(\S+\.pdf)#page=(\d+)$', node["description"])
                    self.assertIsNotNone(match, (path,node["description"]))
                    self.assertTrue((path.parent/match[1]).is_file())
                    self.assertGreater(int(match[2]),0)
                for nested in node.values():
                    check_boxes(nested,path)
        for path in presets().rglob("*.json"):
            with self.subTest(file=path.name):
                load_settings(path)
                check_boxes(json.loads(path.read_text(encoding="utf-8")),path)

    def test_article_case_selection_and_cli(self):
        output=StringIO()
        with redirect_stdout(output):
            self.assertEqual(main(["list"]),0)
            self.assertEqual(main(["check","EXPERIMENT_1_TWO_ELLIPSES_SPLIT_TRUE.json"]),0)
        self.assertIn("article_validation_inputs/EXPERIMENT_2_C1_LONG_TERM_EVOLUTION_FALSE.json",output.getvalue())
        self.assertIn("2D, K=16",output.getvalue())
