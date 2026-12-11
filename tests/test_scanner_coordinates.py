"""The coordinates every candidate count rests on, and what the score is made of.

The suite checked exactly one coordinate -- a plus-strand ``start_1based`` --
and never a minus-strand one, never ``end_1based``, and never the boundary.
The reverse-strand mapping is the part most likely to be wrong: it has to turn
an offset in the reverse complement back into a forward coordinate, and it was
held in place by nothing.

The design score is checked here too. Its PAM term is evaluated once per run,
because the scanner finds only TTC, so 0.60 of the score is a constant offset
and the ranking is decided entirely by the 0.40 that varies. The window drew
that on a bar labelled 0 to 100, where no score could fall below the offset.
"""

import random
import re
import unittest
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from agripam.core import (PAM_SCORE_WEIGHT, SEQUENCE_SCORE_WEIGHT, analyze_ttc_genome,  # noqa: E402
                          parse_fasta, read_pam_scores, reverse_complement,
                          scan_pam_targets_with_ambiguity, scan_ttc_targets,
                          scan_ttc_targets_with_ambiguity)

SCORES = ROOT / "machine_learning" / "type_ic_all_64_pam_scores.tsv"
HOW_IT_WORKS = ROOT / "docs" / "HOW_IT_WORKS.md"
LENGTH = 35


class CoordinateTests(unittest.TestCase):
    def test_a_minus_strand_hit_reports_forward_coordinates(self):
        """The one case the suite never covered."""
        protospacer = "ACGT" * 8 + "TTG"
        # Planted so that the TTC-protospacer exists on the reverse strand only.
        reverse_site = reverse_complement("TTC" + protospacer)
        sequence = "AAAAAA" + reverse_site + "AAAAAA"
        hits = [hit for hit in scan_ttc_targets(sequence, LENGTH) if hit["strand"] == "-"]
        self.assertEqual(len(hits), 1)
        hit = hits[0]
        start, end = int(hit["start_1based"]), int(hit["end_1based"])
        self.assertEqual(end - start + 1, LENGTH)
        self.assertEqual(reverse_complement(sequence[start - 1:end]), protospacer)
        # The PAM sits immediately 5' of the protospacer on the minus strand,
        # which is immediately 3' of its end in forward coordinates.
        self.assertEqual(reverse_complement(sequence[end:end + 3]), "TTC")
        self.assertEqual(hit["protospacer"], protospacer)

    def test_every_hit_of_a_random_sequence_re_extracts_itself(self):
        random.seed(7)
        sequence = "".join(random.choice("ACGT") for _ in range(2000))
        # Every entry point, because the coordinate arithmetic used to be
        # written out separately behind each one.
        for name, hits in (("scan_ttc_targets", scan_ttc_targets(sequence, LENGTH)),
                           ("scan_ttc_targets_with_ambiguity",
                            scan_ttc_targets_with_ambiguity(sequence, LENGTH)),
                           ("scan_pam_targets_with_ambiguity",
                            scan_pam_targets_with_ambiguity(sequence, ["TTC"], LENGTH))):
            self.assertGreater(len(hits), 20, f"{name} found too few sites to be meaningful")
            for hit in hits:
                start, end = int(hit["start_1based"]), int(hit["end_1based"])
                with self.subTest(entry_point=name, strand=hit["strand"], start=start):
                    self.assertEqual(end - start + 1, LENGTH)
                    window = sequence[start - 1:end]
                    if hit["strand"] == "+":
                        self.assertEqual(window, hit["protospacer"])
                        self.assertEqual(sequence[start - 4:start - 1], "TTC")
                    else:
                        self.assertEqual(reverse_complement(window), hit["protospacer"])
                        self.assertEqual(reverse_complement(sequence[end:end + 3]), "TTC")

    def test_the_three_entry_points_return_the_same_hits(self):
        """They share one scanner; nothing should be able to drift them apart."""
        random.seed(13)
        sequence = "".join(random.choice("ACGT") for _ in range(3000))
        strict = scan_ttc_targets(sequence, LENGTH)
        self.assertGreater(len(strict), 20)
        self.assertEqual(strict, scan_ttc_targets_with_ambiguity(sequence, LENGTH))
        self.assertEqual(strict, scan_pam_targets_with_ambiguity(sequence, ["TTC"], LENGTH))

    def test_an_ambiguous_window_is_skipped_rather_than_guessed(self):
        protospacer = ("ACGT" * 9)[:LENGTH]
        clean = "A" * 6 + "TTC" + protospacer + "A" * 6
        self.assertEqual(len([h for h in scan_ttc_targets_with_ambiguity(clean, LENGTH)
                              if h["strand"] == "+" and h["protospacer"] == protospacer]), 1)
        # One ambiguity code inside the protospacer removes that site, and the
        # strict entry point refuses the sequence outright.
        spoiled = clean.replace(protospacer, protospacer[:10] + "N" + protospacer[11:])
        self.assertEqual([h for h in scan_ttc_targets_with_ambiguity(spoiled, LENGTH)
                          if h["strand"] == "+"], [])
        with self.assertRaises(ValueError):
            scan_ttc_targets(spoiled, LENGTH)

    def test_a_protospacer_ending_on_the_last_base_is_found_and_a_short_one_is_not(self):
        protospacer = ("ACGT" * 9)[:LENGTH]
        complete = "A" * 50 + "TTC" + protospacer
        found = [hit for hit in scan_ttc_targets_with_ambiguity(complete, LENGTH)
                 if hit["strand"] == "+"]
        self.assertEqual(len(found), 1, "the last scannable position is skipped")
        self.assertEqual(int(found[0]["end_1based"]), len(complete))

        truncated = "A" * 50 + "TTC" + protospacer[:-1]
        self.assertEqual([hit for hit in scan_ttc_targets_with_ambiguity(truncated, LENGTH)
                          if hit["strand"] == "+"], [],
                         "a site without room for a full protospacer was reported")


@unittest.skipUnless(SCORES.exists(), "the reference PAM score table is not in this checkout")
class DesignScoreCompositionTests(unittest.TestCase):
    def setUp(self):
        random.seed(7)
        self.sequence = "".join(random.choice("ACGT") for _ in range(2000))
        self.scores = read_pam_scores(SCORES)

    def run_scan(self, mobile):
        return analyze_ttc_genome([("c1", self.sequence)], LENGTH, self.scores, mobile)

    def test_the_pam_term_is_one_constant_for_the_whole_run(self):
        summary, candidates = self.run_scan(False)
        self.assertGreater(len(candidates), 20)
        self.assertEqual(len({row["pam_contribution"] for row in candidates}), 1,
                         "the PAM term now varies between candidates; the window's wording "
                         "says it is the same for all of them")
        offset, ceiling = summary["design_score_offset"], summary["design_score_ceiling"]
        self.assertAlmostEqual(ceiling - offset, 100 * SEQUENCE_SCORE_WEIGHT, places=6)
        for row in candidates:
            with self.subTest(candidate=row["candidate_id"]):
                self.assertGreaterEqual(row["design_score"], offset)
                self.assertLessEqual(row["design_score"], ceiling)

    def test_asserting_a_mobile_context_shifts_every_score_and_reorders_nothing(self):
        off_summary, off = self.run_scan(False)
        on_summary, on = self.run_scan(True)
        self.assertEqual([row["candidate_id"] for row in off], [row["candidate_id"] for row in on],
                         "the ranking changed; the window says the assumption reorders nothing")
        shift = on_summary["design_score_offset"] - off_summary["design_score_offset"]
        self.assertGreater(shift, 0)
        for before, after in zip(off, on):
            with self.subTest(candidate=before["candidate_id"]):
                self.assertAlmostEqual(after["design_score"] - before["design_score"], shift, places=2)
                # The part that orders the table does not depend on the assumption.
                self.assertEqual(before["sequence_score"], after["sequence_score"])

    def test_the_bar_is_not_drawn_from_zero(self):
        shown = (ROOT / "app" / "streamlit_app.py").read_text()
        self.assertFalse('"Design score", min_value=0, max_value=100' in shown,
                         "the design-score bar runs from zero again, where no score can reach "
                         "the lower half of it")


@unittest.skipUnless(HOW_IT_WORKS.exists() and SCORES.exists(),
                     "the documentation or the score table is not in this checkout")
class WorkedExampleTests(unittest.TestCase):
    def test_the_documented_worked_example_still_reproduces(self):
        """The published figures, recomputed rather than trusted."""
        text = HOW_IT_WORKS.read_text()
        section = text.split("### Worked example: the 5′-TTC design score", 1)[1].split("##", 1)[0]
        protospacer = re.search(r"protospacer `([ACGT]+)`", section).group(1)
        start, end = (int(value) for value in
                      re.search(r"at positions (\d+) to (\d+)", section).groups())
        documented_score = float(re.search(r"\*\*Design score\*\* \| \*\*([\d.]+)\*\*", section).group(1))

        sequence = "G" * (start - 4) + "TTC" + protospacer + "CCC"
        summary, candidates = analyze_ttc_genome(
            parse_fasta(">demo\n" + sequence), len(protospacer), read_pam_scores(SCORES), False)
        match = [row for row in candidates if row["protospacer"] == protospacer]
        self.assertEqual(len(match), 1)
        row = match[0]
        self.assertEqual((int(row["start_1based"]), int(row["end_1based"])), (start, end))
        self.assertAlmostEqual(row["design_score"], documented_score, places=2,
                               msg=f"{HOW_IT_WORKS.name} documents a design score of "
                                   f"{documented_score} for this candidate")
        self.assertAlmostEqual(row["pam_contribution"], 100 * PAM_SCORE_WEIGHT * 0.8126650733084303,
                               places=2)
        # The section must not call the PAM term a probability again.
        self.assertNotIn("PAM model probability", section)


if __name__ == "__main__":
    unittest.main()
