"""Strain-specific PAM inference: the background model and the undefined cases.

Three correct pieces of statistics sat on one wrong denominator. The triplet
background was counted on the forward strand of each reference while the
observations are collected from both orientations, so a PAM read off the
reverse strand was tested against the frequency of a different triplet. In a
skewed reference AAC occurred 40 times forward and never in reverse.

Where that left a triplet with a background of zero, the consequences were not
conservative. Fold enrichment over nothing was reported as 0.0, the smallest
value where the truth is unbounded; the binomial tail against p=0 returned an
exact zero p-value; Benjamini-Hochberg turned that into q=0; and
supported_pams() passes anything with three observations and q below 0.10, so
the motif entered the annotated target list on the strength of a background
nobody could estimate. Ambiguity codes were deleted rather than split on,
which fabricated background triplets across the gap, and with no observations
at all every one of the 64 triplets carried a 95% interval of 0.0 to 0.0%.
"""

import importlib.util
import math
import random
import sys
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from agripam.core import reverse_complement  # noqa: E402
from agripam.pam_discovery import (_bh_adjust, _binomial_tail, _count_background_triplets,  # noqa: E402
                                   _wilson, infer_pams_from_mobile_references, supported_pams)

_HAS_SCIPY = importlib.util.find_spec("scipy") is not None


def spacer(index: int, sequence: str) -> dict:
    return {"spacer_id": f"sp{index}", "array_id": "a1", "spacer": sequence,
            "subtype": "I-C", "trusted": True}


def reference(*records: str) -> str:
    return "".join(f">ref{i} evidence_tier=2 scope=same_species\n{seq}\n"
                   for i, seq in enumerate(records, 1))


class BackgroundTests(unittest.TestCase):
    def test_the_background_counts_both_strands(self):
        counts: Counter = Counter()
        total = _count_background_triplets("AAAC" * 40, 3, counts)
        self.assertGreater(total, 0)
        self.assertEqual(counts["AAC"], counts["GTT"],
                         "a PAM read off the reverse strand is tested against this count")
        for triplet in counts:
            with self.subTest(triplet=triplet):
                self.assertEqual(counts[triplet], counts[reverse_complement(triplet)])

    def test_a_triplet_is_never_counted_across_an_ambiguity_code(self):
        counts: Counter = Counter()
        _count_background_triplets("GGGGTTNCGGGG", 3, counts)
        self.assertEqual(counts["TTC"], 0, "deleting the N fabricates a TTC that is not there")
        # Two runs of GGGG, two GGG windows each on the forward strand; the
        # reverse complement of each run contributes CCC, not GGG.
        self.assertEqual(counts["GGG"], 4, "the runs on either side are still counted")
        self.assertEqual(counts["CCC"], 4, "and their reverse complements too")

    def test_a_run_shorter_than_the_motif_contributes_nothing(self):
        counts: Counter = Counter()
        self.assertEqual(_count_background_triplets("AN C NN GN", 3, counts), 0)
        self.assertEqual(counts, Counter())


class UndefinedTests(unittest.TestCase):
    def test_no_observations_give_the_whole_range_not_zero(self):
        self.assertEqual(_wilson(0, 0), (0.0, 1.0))
        # Unchanged where there is data: 0 of 10 still allows about a quarter.
        lower, upper = _wilson(0, 10)
        self.assertEqual(lower, 0.0)
        self.assertAlmostEqual(upper, 0.2775, places=4)

    def test_benjamini_hochberg_corrects_over_the_tested_rows_only(self):
        rows = [{"p_value": 0.01}, {"p_value": float("nan")},
                {"p_value": 0.04}, {"p_value": float("nan")}]
        _bh_adjust(rows)
        self.assertTrue(math.isnan(rows[1]["bh_q_value"]))
        self.assertTrue(math.isnan(rows[3]["bh_q_value"]))
        # Two hypotheses were tested, so m is 2 and not 4.
        self.assertAlmostEqual(rows[0]["bh_q_value"], 0.02, places=12)
        self.assertAlmostEqual(rows[2]["bh_q_value"], 0.04, places=12)

    @unittest.skipUnless(_HAS_SCIPY, "scipy is not installed")
    def test_the_corrections_match_reference_implementations(self):
        from scipy.stats import binom, false_discovery_control

        random.seed(5)
        for trial in range(50):
            size = random.randint(1, 30)
            values = [round(random.random(), 3) for _ in range(size)]
            if trial % 3 == 0:
                values = [random.choice(values) for _ in values]
            rows = [{"p_value": value} for value in values]
            _bh_adjust(rows)
            expected = list(false_discovery_control(values, method="bh"))
            for mine, theirs in zip(rows, expected):
                with self.subTest(trial=trial):
                    self.assertAlmostEqual(mine["bh_q_value"], theirs, places=12)
        for n in (1, 10, 41):
            for k in range(1, n + 1):
                with self.subTest(k=k, n=n):
                    self.assertAlmostEqual(_binomial_tail(k, n, 0.25),
                                           binom.sf(k - 1, n, 0.25), places=12)


class RankingTests(unittest.TestCase):
    def test_nothing_observed_is_reported_as_nothing_measured(self):
        summary, observations, ranking, logo = infer_pams_from_mobile_references(
            [spacer(1, "ACGT" * 8)], reference("TTTT" * 9))
        self.assertEqual(summary["exact_protospacer_matches"], 0)
        self.assertEqual(len(ranking), 64)
        for row in ranking:
            with self.subTest(pam=row["pam3"]):
                self.assertEqual(row["wilson_95ci_lower_percent"], 0.0)
                self.assertEqual(row["wilson_95ci_upper_percent"], 100.0,
                                 "a 95% interval of zero width at zero, from no data")
                for field in ("observed_percent", "fold_enrichment", "p_value", "bh_q_value"):
                    self.assertTrue(math.isnan(float(row[field])), f"{field} is reported as a number")
                self.assertEqual(row["confidence"], "not observed")
        self.assertEqual(supported_pams(ranking), [])
        self.assertTrue(all(math.isnan(float(row["frequency"])) for row in logo))

    def test_a_reverse_strand_motif_is_tested_against_a_real_background(self):
        """The case that produced p=0, q=0 and a motif in the target list."""
        random.seed(0)
        for _ in range(4000):
            protospacers = ["".join(random.choice("ACGT") for _ in range(30)) for _ in range(3)]
            forward = "TTAT".join(reverse_complement("CGC" + p) for p in protospacers)
            if "CGC" not in forward and len(set(protospacers)) == 3:
                break
        else:                                     # pragma: no cover
            self.skipTest("no construction without a forward-strand CGC was found")

        summary, observations, ranking, logo = infer_pams_from_mobile_references(
            [spacer(i, p) for i, p in enumerate(protospacers, 1)], reference(forward))
        self.assertEqual(summary["exact_protospacer_matches"], 3)
        self.assertEqual({row["reference_strand"] for row in observations}, {"-"})
        found = next(row for row in ranking if row["pam3"] == "CGC")
        self.assertEqual(found["observations"], 3)
        self.assertGreater(found["reference_background_percent"], 0.0,
                           "the reverse strand carries this triplet; the background must see it")
        self.assertGreater(found["p_value"], 0.0, "an exact zero p-value against a degenerate null")
        self.assertGreater(found["bh_q_value"], 0.0)
        self.assertTrue(math.isfinite(found["fold_enrichment"]))

    def test_an_observed_motif_always_has_a_measured_background(self):
        """The invariant the both-strand count buys: a PAM is three ACGT bases
        inside a run of the reference, so the background cannot be blind to it."""
        random.seed(4)
        for trial in range(25):
            protospacers = ["".join(random.choice("ACGT") for _ in range(30)) for _ in range(2)]
            noise = "".join(random.choice("ACGTN") for _ in range(300))
            records = noise + "".join(
                reverse_complement("".join(random.choice("ACGT") for _ in range(3)) + p)
                for p in protospacers)
            summary, observations, ranking, logo = infer_pams_from_mobile_references(
                [spacer(i, p) for i, p in enumerate(protospacers, 1)], reference(records))
            for row in ranking:
                if row["observations"]:
                    with self.subTest(trial=trial, pam=row["pam3"]):
                        self.assertGreater(row["reference_background_percent"], 0.0)
                        self.assertFalse(math.isnan(float(row["p_value"])))

    def test_an_undefined_q_can_never_make_a_motif_supported(self):
        ranking = [{"pam3": "CGC", "observations": 9, "bh_q_value": float("nan")},
                   {"pam3": "TTC", "observations": 9, "bh_q_value": 0.01}]
        self.assertEqual(supported_pams(ranking), ["TTC"])


if __name__ == "__main__":
    unittest.main()
