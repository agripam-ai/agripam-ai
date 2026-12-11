"""The reproducibility contract is checked, not merely asserted.

The window stated six reproducibility promises in markdown and nothing tested
any of them. One was already false -- it claimed every table downloads as
plain-text TSV while two download as .xlsx workbooks -- and a seed change, a
dropped grouping or a new binary export would have left the contract happily
asserting itself. Each test below reads the contract text out of the app and
checks the claim against the code it describes.
"""

import re
import unittest
from pathlib import Path

from agripam import __version__, provenance

ROOT = Path(__file__).resolve().parents[1]
APP = (ROOT / "app" / "streamlit_app.py").read_text()


def contract_text() -> str:
    match = re.search(r'st\.expander\("Reproducibility contract".*?st\.code\(', APP, re.DOTALL)
    assert match, "the reproducibility contract block was not found in the application"
    return match.group(0)


class ReproducibilityContractTests(unittest.TestCase):
    def test_the_declared_version_matches_pyproject(self):
        declared = re.search(r'^version = "([^"]+)"', (ROOT / "pyproject.toml").read_text(),
                             re.MULTILINE)
        self.assertIsNotNone(declared)
        self.assertEqual(__version__, declared.group(1))

    def test_the_seed_is_declared_once_and_every_script_uses_that_value(self):
        declared = provenance.declared_seed(ROOT)
        self.assertEqual(declared, provenance.RANDOM_SEED)
        self.assertIn("config/project.yaml", contract_text())
        disagreeing = []
        for script in sorted((ROOT / "scripts").glob("*.py")):
            for value in re.findall(r"^SEED\s*=\s*(\d+)", script.read_text(), re.MULTILINE):
                if int(value) != declared:
                    disagreeing.append(f"{script.name} uses SEED = {value}")
        self.assertEqual(disagreeing, [], "; ".join(disagreeing))

    def test_the_type_ic_models_really_group_their_folds(self):
        source = (ROOT / "scripts" / "train_type_ic_models.py").read_text()
        self.assertIn("GroupKFold", source)
        self.assertRegex(source, r"groups\s*=")
        self.assertIn("grouped five-fold cross-validation", contract_text())

    def test_every_run_report_carries_version_commit_and_seed(self):
        keys = provenance.run_provenance(ROOT)
        self.assertEqual(set(keys), {"agripam_version", "git_commit", "random_seed"})
        self.assertEqual(keys["agripam_version"], __version__)
        self.assertEqual(keys["random_seed"], provenance.declared_seed(ROOT))
        # The manifest and the downloadable report must both carry it.
        self.assertEqual(APP.count('"provenance": run_provenance'), 2)

    def test_a_missing_git_history_is_reported_not_guessed(self):
        self.assertIsNone(provenance.git_commit(Path("/")))
        self.assertEqual(provenance.run_provenance(Path("/"))["git_commit"], "not a git checkout")

    def test_the_contract_names_every_download_format_the_app_offers(self):
        mimes = set(re.findall(r'mime="([^"]+)"', APP))
        text = contract_text()
        spoken = {
            "text/tab-separated-values": "TSV",
            "application/json": "JSON",
            "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet": ".xlsx",
        }
        for mime, word in spoken.items():
            if mime in mimes:
                self.assertIn(word, text,
                              f"the app offers {mime} downloads but the contract does not say so")

    def test_the_contract_claims_nothing_the_tests_do_not_check(self):
        text = contract_text()
        self.assertNotIn("plain-text TSV files", text)  # the claim that was false
        self.assertIn("asserted by tests/test_reproducibility_contract.py", text)


if __name__ == "__main__":
    unittest.main()
