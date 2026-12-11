"""The 64-triplet score table is checked against the evidence it came from.

The window scored all 64 triplets and labelled each figure a "Model
probability" with a rank out of 64. Both halves of that were wrong in the same
direction. The model is fit with balanced class weights on a set where 15 of
1515 contexts are positive, so 81.3% stood against 1 observed positive in 19
contexts; and every positive example in the whole set is TTC, so the 63 other
triplets were ranked by position coefficients with no observed success behind
them. Neither fact was on screen.

These tests pin the two numbers the window now shows -- the observed counts and
the score -- to their sources, and recompute the shipped table from its own
dataset so it cannot drift from the model it claims to come from.
"""

import hashlib
import importlib.util
import subprocess
import sys
import tempfile
import pandas as pd
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from agripam import reference_pam_model  # noqa: E402
from agripam.core import read_pam_scores, score_pam  # noqa: E402

ML = ROOT / "machine_learning"
SCORES = ML / "type_ic_all_64_pam_scores.tsv"
DATASET = ML / "type_ic_context_model_dataset.tsv"
GENERATOR = ROOT / "scripts" / "score_type_ic_pam_library.py"


class SupportTests(unittest.TestCase):
    def test_counts_are_split_by_mobile_context(self):
        support = reference_pam_model.observed_support([
            {"pam3": "TTC", "mobile_nearby": "1", "label": "1"},
            {"pam3": "TTC", "mobile_nearby": "1", "label": "0"},
            {"pam3": "TTC", "mobile_nearby": "0", "label": "0"},
            {"pam3": "TAC", "mobile_nearby": "1", "label": "0"},
        ])
        self.assertEqual(reference_pam_model.support_for(support, "TTC", True),
                         {"contexts": 2, "positives": 1})
        self.assertEqual(reference_pam_model.support_for(support, "TTC", False),
                         {"contexts": 1, "positives": 0})
        # A triplet absent from the evidence is not a triplet with no successes.
        self.assertEqual(reference_pam_model.support_for(support, "CGC", True),
                         {"contexts": 0, "positives": 0})

    def test_a_triplet_with_no_observed_success_is_named_as_extrapolated(self):
        no_success = {"contexts": 17, "positives": 0}
        self.assertTrue(reference_pam_model.is_extrapolated(no_success))
        self.assertIn("No positive example", reference_pam_model.describe_support(no_success))
        self.assertIn("extrapolated", reference_pam_model.describe_support(no_success))

        unseen = {"contexts": 0, "positives": 0}
        self.assertTrue(reference_pam_model.is_extrapolated(unseen))
        self.assertIn("does not appear", reference_pam_model.describe_support(unseen))

        measured = {"contexts": 22, "positives": 14}
        self.assertFalse(reference_pam_model.is_extrapolated(measured))
        self.assertIn("14 of 22", reference_pam_model.describe_support(measured))

    def test_the_score_is_never_labelled_a_probability(self):
        self.assertNotIn("probabilit", reference_pam_model.SCORE_LABEL.lower())
        shown = (ROOT / "app" / "streamlit_app.py").read_text()
        self.assertFalse('metric("Model probability"' in shown,
                         "the reference score is displayed as a probability again; it is fit with "
                         "balanced class weights on 15 positives in 1515 contexts")


@unittest.skipUnless(DATASET.exists() and SCORES.exists(),
                     "the reference PAM model tables are not in this checkout")
class ShippedEvidenceTests(unittest.TestCase):
    def setUp(self):
        self.support = reference_pam_model.observed_support(
            reference_pam_model.read_training_contexts(DATASET))
        self.scores = read_pam_scores(SCORES)

    def test_ttc_is_the_only_triplet_with_an_observed_positive(self):
        with_positives = sorted({pam for (pam, _), entry in self.support.items()
                                 if entry["positives"]})
        self.assertEqual(with_positives, ["TTC"],
                         "another triplet now has an observed positive; the window's caption "
                         "says every positive example is TTC")
        self.assertEqual(sum(entry["positives"] for entry in self.support.values()), 15)
        self.assertEqual(sum(entry["contexts"] for entry in self.support.values()), 1515)

    def test_the_displayed_score_is_far_from_the_observed_rate(self):
        """The reason the figure is not presented as a probability."""
        for mobile, positives, contexts in ((False, 1, 19), (True, 14, 22)):
            with self.subTest(mobile=mobile):
                entry = reference_pam_model.support_for(self.support, "TTC", mobile)
                self.assertEqual(entry, {"contexts": contexts, "positives": positives})
                score = score_pam("TTC", mobile, self.scores)["percent"]
                observed = 100 * positives / contexts
                self.assertGreater(score, observed,
                                   "if the score has become calibrated to the observed rate, "
                                   "the window's wording should be revisited")

    def test_every_scored_triplet_carries_its_observed_counts(self):
        annotated = reference_pam_model.annotate_ranking(self.scores, self.support)
        self.assertEqual(len(annotated), 128)
        extrapolated = [row for row in annotated if row["evidence"] == "extrapolated"]
        # 64 triplets in two contexts; only TTC in either context is positive.
        self.assertEqual(len(extrapolated), 126)
        for row in annotated:
            with self.subTest(pam=row["pam3"], mobile=row["mobile_nearby"]):
                self.assertIn(row["evidence"], {"extrapolated", "observed positive"})
                self.assertGreaterEqual(row["observed_contexts"], row["observed_positives"])


_HAS_SKLEARN = importlib.util.find_spec("sklearn") is not None


@unittest.skipUnless(GENERATOR.exists() and DATASET.exists(),
                     "the reference PAM model generator is not in this checkout")
@unittest.skipUnless(_HAS_SKLEARN, "scikit-learn is not installed")
class RegenerationTests(unittest.TestCase):
    def test_the_shipped_score_table_regenerates_from_its_dataset(self):
        """Nothing read the table twice, so nothing would have noticed a drift.

        The generator is deterministic -- liblinear with a fixed seed -- so the
        table it writes from the shipped dataset must be the shipped table.
        """
        source = GENERATOR.read_text()
        with tempfile.TemporaryDirectory() as tmp:
            regenerated = Path(tmp) / "scores.tsv"
            patched = Path(tmp) / "generate.py"
            patched.write_text(
                source
                .replace('PROJECT = Path(__file__).resolve().parents[1]', f'PROJECT = Path({str(ROOT)!r})')
                .replace('OUTPUT = PROJECT / "machine_learning/type_ic_all_64_pam_scores.tsv"',
                         f'OUTPUT = Path({str(regenerated)!r})'))
            self.assertIn(str(regenerated), patched.read_text(),
                          "the generator no longer writes to the path this test redirects")
            run = subprocess.run([sys.executable, str(patched)], capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stderr[-2000:])
            fresh = pd.read_csv(regenerated, sep="\t")
            shipped = pd.read_csv(SCORES, sep="\t")

        # Compared column by column rather than by digest. The shipped table was
        # written under scikit-learn 1.9.1 and the version this package pins
        # (>=1.3,<1.4) writes the same model out with different last digits:
        # 101 of the 128 rows differ in float formatting while agreeing to
        # 1.6e-15, with identical ranks and row order. A byte-exact assertion
        # therefore failed on Python 3.9, which is the lowest interpreter the
        # package declares and one of the two the suite runs on in CI. What a
        # drift check has to catch is a changed model, seed, feature set or
        # dataset; none of those hide in the fifteenth decimal place.
        self.assertEqual(list(fresh.columns), list(shipped.columns))
        self.assertEqual(len(fresh), len(shipped))
        for column in ("pam3", "mobile_nearby", "rank_within_context"):
            with self.subTest(column=column):
                self.assertEqual(list(fresh[column]), list(shipped[column]),
                                 f"the regenerated table's {column} no longer matches the shipped one")
        for column in ("predicted_probability", "predicted_percent"):
            with self.subTest(column=column):
                largest = (fresh[column] - shipped[column]).abs().max()
                self.assertLess(largest, 1e-9,
                                f"{column} drifted by {largest:g}, far beyond floating-point "
                                "formatting: the model, seed, features or dataset changed")


if __name__ == "__main__":
    unittest.main()
