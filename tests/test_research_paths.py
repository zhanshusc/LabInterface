"""Research paths remain local and independent of the current directory."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import research_paths


class ResearchPathTests(unittest.TestCase):
    def test_local_configuration_and_explicit_overrides(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            repo, research = root / "repo", root / "research"
            repo.mkdir()
            (repo / ".labinterface-local.json").write_text(
                json.dumps(dict(research_directory=str(research))), encoding="utf-8")
            with patch.object(research_paths, "APP_REPO", repo), patch.dict(os.environ, {}, clear=True):
                self.assertEqual(research_paths.data_directory(), research / "datasets")
                self.assertEqual(research_paths.output_directory(), research / "outputs")
                with patch.dict(os.environ, LABINTERFACE_RESEARCH_DIR=str(root / "other")):
                    self.assertEqual(research_paths.data_directory(), root / "other" / "datasets")
                with patch.dict(os.environ, LABINTERFACE_DATA_DIR=str(root / "data"),
                                LABINTERFACE_OUTPUT_DIR=str(root / "exports")):
                    self.assertEqual(research_paths.data_directory(), root / "data")
                    self.assertEqual(research_paths.output_directory(), root / "exports")

    def test_missing_datasets_explain_how_to_configure_them(self):
        with tempfile.TemporaryDirectory() as directory, patch.dict(
                os.environ, LABINTERFACE_DATA_DIR=directory):
            with self.assertRaisesRegex(FileNotFoundError, "LABINTERFACE_DATA_DIR"):
                research_paths.first_data_file("tcspc/*.sdt")
            with self.assertRaisesRegex(FileNotFoundError, "LABINTERFACE_DATA_DIR"):
                research_paths.require_data_file(Path(directory) / "missing.json")


if __name__ == "__main__":
    unittest.main()
