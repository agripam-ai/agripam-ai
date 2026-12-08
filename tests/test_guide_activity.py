"""Tests for the guide-activity model and the way it is reported.

Two things are checked here, and the second matters more than the first. One:
the featurizer and the model behave as described. Two: the model's limits are
enforced in code rather than only written in a caption -- an unscorable route
or an unreadable context must come back as *not scored*, never as a number and
never as a low activity.
"""
import importlib.util
import unittest
from pathlib import Path

from agripam import guide_activity

ROOT = Path(__file__).resolve().parents[1]
_HAS_SKLEARN = importlib.util.find_spec("sklearn") is not None

# A context with the training layout: 3 nt + 20-nt spacer + NGG + 11 nt.
VALID = "ACG" + "TTTACCTTCGTCACCCCATT" + "GGG" + "TGCCCAGTACG"


class ContextTests(unittest.TestCase):
    def test_valid_context_shape(self):
        self.assertEqual(len(VALID), guide_activity.CONTEXT_LENGTH)
        self.assertTrue(guide_activity.is_valid_context(VALID))

    def test_rejects_wrong_length_alphabet_and_type(self):
        for value in (VALID[:-1], VALID + "A", VALID[:-1] + "N", "", None, 42):
            self.assertFalse(guide_activity.is_valid_context(value), value)

    def test_featurize_refuses_rather_than_guessing(self):
        with self.assertRaises(ValueError):
            guide_activity.featurize([VALID[:-1]])

    def test_feature_matrix_matches_declared_names(self):
        matrix = guide_activity.featurize([VALID])
        self.assertEqual(matrix.shape, (1, len(guide_activity.feature_names())))

    def test_only_the_training_geometry_is_scorable(self):
        self.assertTrue(guide_activity.is_scorable_route("NGG", "3prime", 20))
        self.assertFalse(guide_activity.is_scorable_route("TTC", "5prime", 35))
        self.assertFalse(guide_activity.is_scorable_route("TTTV", "5prime", 23))
        self.assertFalse(guide_activity.is_scorable_route("NGG", "3prime", 24))


class ContextFromGenomeTests(unittest.TestCase):
    def setUp(self):
        spacer, pam = "TTTACCTTCGTCACCCCATT", "GGG"
        self.flank_left, self.flank_right = "AAACG", "TGCCCAGTACGAA"
        self.forward = self.flank_left + spacer + pam + self.flank_right
        self.sequences = {"contig1": self.forward}
        # start is 1-based over the protospacer-plus-PAM span
        self.row = {"contig": "contig1", "start": len(self.flank_left) + 1, "strand": "+"}

    def test_cuts_the_training_layout(self):
        context = guide_activity.context_for_candidate(self.sequences, self.row)
        self.assertIsNotNone(context)
        self.assertEqual(len(context), guide_activity.CONTEXT_LENGTH)
        # GG of the NGG sits where the training data puts it
        self.assertEqual(context[24], "G")

    def test_edge_and_unknown_contig_are_not_scored(self):
        self.assertIsNone(guide_activity.context_for_candidate(
            self.sequences, {"contig": "absent", "start": 6, "strand": "+"}))
        self.assertIsNone(guide_activity.context_for_candidate(
            self.sequences, {"contig": "contig1", "start": 1, "strand": "+"}))
        self.assertIsNone(guide_activity.context_for_candidate(
            self.sequences, {"contig": "contig1", "start": "not a number", "strand": "+"}))

    def test_ambiguous_base_is_not_scored(self):
        sequences = {"contig1": self.forward.replace("TTTACC", "TTTANC", 1)}
        self.assertIsNone(guide_activity.context_for_candidate(sequences, self.row))


class SpearmanTests(unittest.TestCase):
    def test_perfect_and_inverted_agreement(self):
        self.assertAlmostEqual(guide_activity.spearman([1, 2, 3, 4], [10, 20, 30, 40]), 1.0)
        self.assertAlmostEqual(guide_activity.spearman([1, 2, 3, 4], [40, 30, 20, 10]), -1.0)

    def test_constant_input_is_zero_not_an_error(self):
        self.assertEqual(guide_activity.spearman([1, 1, 1, 1], [1, 2, 3, 4]), 0.0)

    def test_ties_are_averaged(self):
        self.assertAlmostEqual(
            guide_activity.spearman([1, 2, 2, 3], [1, 2, 2, 3]), 1.0)


@unittest.skipUnless(_HAS_SKLEARN, "scikit-learn is not installed")
class ModelTests(unittest.TestCase):
    def test_training_is_deterministic_and_predicts(self):
        contexts = [VALID, VALID[:10] + "AAAA" + VALID[14:], VALID[:5] + "TTTT" + VALID[9:]]
        activities = [1.0, -1.0, 0.5]
        first = guide_activity.train(contexts, activities, training_dataset="unit test")
        second = guide_activity.train(contexts, activities, training_dataset="unit test")
        self.assertEqual(first.predict(contexts), second.predict(contexts))
        self.assertEqual(len(first.predict(contexts)), 3)

    def test_unscorable_rows_come_back_as_none(self):
        model = guide_activity.train([VALID, VALID[:10] + "AAAA" + VALID[14:]], [1.0, -1.0])
        scores = model.predict_or_none([VALID, "", "ACGT", VALID])
        self.assertIsNone(scores[1])
        self.assertIsNone(scores[2])
        self.assertIsNotNone(scores[0])
        self.assertEqual(scores[0], scores[3])

    def test_refuses_mismatched_training_input(self):
        with self.assertRaises(ValueError):
            guide_activity.train([VALID], [1.0, 2.0])
        with self.assertRaises(ValueError):
            guide_activity.train([], [])


class ShippedModelTests(unittest.TestCase):
    """The benchmark the model is advertised on must be the one on disk."""

    def test_recorded_benchmark_matches_the_claim(self):
        import json

        path = ROOT / "machine_learning/guide_activity_benchmark.json"
        if not path.is_file():
            self.skipTest("the model has not been trained in this checkout")
        report = json.loads(path.read_text())
        held_out = next(row for row in report["evaluations"]
                        if row["evaluation"].startswith("crisprHAL"))
        # The model is only worth shipping if it beats the GC baseline on the
        # authors' own held-out split. The caption in the application quotes
        # this number, so a retrained model that no longer clears the bar
        # fails here instead of silently changing what the interface claims.
        self.assertGreater(held_out["spearman_model"], 0.5)
        self.assertGreater(held_out["spearman_model"],
                           abs(held_out["spearman_gc_baseline"]))
        transfer = next(row for row in report["evaluations"]
                        if row["evaluation"].startswith("Yu 2024"))
        # Transfer is weak, and the paper says so. This asserts the weakness is
        # still reported rather than quietly improved away by a change of data.
        self.assertIsNotNone(transfer["spearman_model"])


if __name__ == "__main__":
    unittest.main()
