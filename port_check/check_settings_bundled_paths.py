"""Saved GUI profiles keep using bundled files of the checkout they were saved from.

Profiles store absolute paths. After updating or moving the application, a
bundled reference, model or NanoTel script saved from another checkout must
resolve to this installation's copy; user-chosen files elsewhere stay.
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "dorado_gui")]

from core.settings_store import bundled_here, local_paths, SettingsStore  # noqa: E402

PACKAGE = ROOT / "dorado_workflow"
HUMAN = "references/Human/T2T-CHM13-150KchrHeadTail-Yincluded-telo-trimmed.fasta"


class BundledPathChecks(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.old = Path(self.temp.name) / "Old_checkout" / "dorado_workflow"
        (self.old / "data" / HUMAN).parent.mkdir(parents=True)
        (self.old / "data" / HUMAN).write_text(">chr1\nACGT\n")
        (self.old / "data" / "NanoTel.R").write_text("# old\n")

    def test_other_checkout_resolves_to_this_installation(self):
        old_reference = self.old / "data" / HUMAN
        self.assertEqual(bundled_here(old_reference, PACKAGE), PACKAGE / "data" / HUMAN)
        self.assertEqual(bundled_here(self.old / "data" / "NanoTel.R", PACKAGE), PACKAGE / "data" / "NanoTel.R")

    def test_files_this_installation_lacks_or_user_files_are_kept(self):
        missing_here = self.old / "data" / "references" / "Custom" / "mine.fasta"
        self.assertEqual(bundled_here(missing_here, PACKAGE), missing_here)
        user_file = Path(self.temp.name) / "my_refs" / "genome.fasta"
        self.assertEqual(bundled_here(user_file, PACKAGE), user_file)
        here = PACKAGE / "data" / HUMAN
        self.assertEqual(bundled_here(here, PACKAGE), here)

    def test_local_paths_rewrites_saved_profile_paths(self):
        from copy import deepcopy
        from dorado_workflow.managers.config_manager import ConfigManager
        base = deepcopy(ConfigManager().config["paths"])
        base = local_paths(base, base)
        saved = deepcopy(base)
        saved["references"]["human"] = str(self.old / "data" / HUMAN)
        saved["nanotel_script"] = str(self.old / "data" / "NanoTel.R")
        result = local_paths(saved, base)
        self.assertEqual(result["references"]["human"], str((PACKAGE / "data" / HUMAN).resolve()))
        self.assertEqual(result["nanotel_script"], str((PACKAGE / "data" / "NanoTel.R").resolve()))

    def test_real_profiles_file_loads_with_this_installation_paths(self):
        real = Path.home() / "Library/Preferences/TelomereAnalyzer/profiles.json"
        if not real.is_file():
            self.skipTest("no saved GUI profiles on this machine")
        copy = Path(self.temp.name) / "profiles.json"
        copy.write_bytes(real.read_bytes())          # never touch the user's file
        store = SettingsStore(copy)
        self.assertIsNone(store.load_error)
        for paths in [store.app_paths] + [c["paths"] for c in store.profiles.values()]:
            for key in ("human", "mouse"):
                self.assertTrue(paths["references"][key].startswith(str(PACKAGE.resolve())), paths["references"][key])
            self.assertTrue(paths["nanotel_script"].startswith(str(PACKAGE.resolve())))
            self.assertTrue(paths["dorado_model"].startswith(str(PACKAGE.resolve())))


if __name__ == "__main__":
    unittest.main()
