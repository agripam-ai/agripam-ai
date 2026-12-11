"""A characteristic is reported with the evidence behind it, or reported as untested.

The detector exists to answer "which features of this strain are worth
editing", and the one answer it must never give is a confident one where
nothing was measured. Four behaviours are held here:

* a characteristic with real evidence is ranked, and the row names the hit, the
  screen or the bench score it came from;
* a characteristic nobody has looked for is reported as untested with an
  undefined score, not scored zero -- zero is the smallest value on a scale
  where the truth is "not on the scale at all", and it sorts an unexamined
  trait below one that was examined and found absent;
* a call resting only on a gene-name match is flagged as extrapolated beyond
  any assay, the way ``reference_pam_model`` flags a triplet with no observed
  positive;
* a locus with no supported-PAM site is marked not editable, while a genome
  where no PAM scan ran is marked unknown rather than not editable.
"""

import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from agripam import trait_detection  # noqa: E402


def hit(category, feature_id="F1", product="chitinase ChiA", terms="chitinase",
        contig="contig_1", start=100, end=900):
    return {"category": category, "contig": contig, "start": start, "end": end,
            "strand": "+", "feature_id": feature_id, "product": product,
            "matched_terms": terms, "evidence_level": "annotation-keyword screen"}


def pam_row(feature_id, contig="contig_1"):
    return {"candidate_id": "RFS0000001", "contig": contig, "pam": "TTC",
            "feature_id": feature_id, "gene_relation": "within CDS"}


def row_for(rows, characteristic, found_in=None):
    for row in rows:
        if row["characteristic"] == characteristic and (found_in is None or found_in in row["found_in"]):
            return row
    raise AssertionError(f"no row for {characteristic!r} / {found_in!r} in "
                         f"{[(r['characteristic'], r['found_in']) for r in rows]}")


class EvidenceIsReportedTests(unittest.TestCase):
    def test_a_characteristic_with_evidence_is_ranked_and_names_its_evidence(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")],
            pam_context=[pam_row("F1")],
            defence_hits=[], defence_screen_status="complete",
            bank_scores={"B12": {"chitinase": 4}},
            catalogue=["chitinase", "siderophore_production"],
        )
        found = row_for(rows, "chitinase")
        self.assertEqual(found["rank"], 1, "a measured, editable characteristic must lead the table")
        self.assertFalse(trait_detection.is_undefined(found["priority_score"]),
                         "a characteristic with evidence must carry a score")
        for fragment in ("chitinase", "chitinase ChiA", "B12 scored 4/5"):
            with self.subTest(fragment=fragment):
                self.assertIn(fragment, found["evidence"],
                              "the evidence column must name what was actually found")
        self.assertEqual(found["found_in"], "contig_1:100-900 (F1)",
                         "the row must name the locus the hit was in")
        self.assertEqual(found["evidence_kind"], trait_detection.OBSERVED)
        self.assertEqual(found["measured_assays"], 1)
        self.assertEqual(found["support_count"], 1)

    def test_support_count_counts_the_loci_the_screen_hit(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase", feature_id="F1"),
                             hit("chitinase", feature_id="F2", start=2000, end=2800)],
            catalogue=["chitinase"],
        )
        for row in rows:
            with self.subTest(locus=row["found_in"]):
                self.assertEqual(row["support_count"], 2)
        self.assertEqual({row["found_in"] for row in rows},
                         {"contig_1:100-900 (F1)", "contig_1:2000-2800 (F2)"})

    def test_a_measured_score_outranks_a_gene_name_match(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")],
            bank_scores={"B12": {"protease": 5}},
            catalogue=["chitinase", "protease"],
        )
        self.assertEqual(row_for(rows, "protease")["rank"], 1,
                         "a recorded bench assay must outrank an annotation keyword")
        self.assertEqual(row_for(rows, "protease")["evidence_kind"], trait_detection.OBSERVED)
        self.assertEqual(row_for(rows, "chitinase")["evidence_kind"], trait_detection.HYPOTHESIS)


class AbsentEvidenceIsNotAResultTests(unittest.TestCase):
    def test_a_characteristic_with_no_evidence_is_untested_not_scored_zero(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")],
            catalogue=["chitinase", "siderophore_production"],
        )
        absent = row_for(rows, "siderophore_production")
        self.assertEqual(absent["evidence_kind"], trait_detection.UNTESTED)
        self.assertTrue(trait_detection.is_undefined(absent["priority_score"]),
                        "a characteristic nobody looked for must carry no score, not 0.0")
        self.assertNotEqual(absent["priority_score"], 0.0)
        self.assertEqual(absent["support_count"], 0)
        self.assertEqual(absent["score_components_used"], "0 of %d" % len(trait_detection.WEIGHTS))

    def test_an_unscored_row_sorts_last_rather_than_wherever_nan_lands(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")],
            catalogue=["aaa_untested", "chitinase", "zzz_untested"],
        )
        self.assertEqual(rows[0]["characteristic"], "chitinase")
        self.assertTrue(all(trait_detection.is_undefined(row["priority_score"]) for row in rows[1:]),
                        "a scored row must not sort below an unscored one")

    def test_a_blank_workbook_cell_is_not_a_measured_zero(self):
        rows = trait_detection.detect_traits(
            bank_scores={"B12": {"catalase": None}},
            catalogue=["catalase"],
        )
        self.assertEqual(row_for(rows, "catalase")["evidence_kind"], trait_detection.UNTESTED,
                         "a blank cell means not tested, never a score of zero")
        self.assertEqual(row_for(rows, "catalase")["measured_assays"], 0)

    def test_a_tested_zero_is_a_measurement_and_a_blank_is_not(self):
        scored = trait_detection.detect_traits(bank_scores={"B12": {"catalase": 0}},
                                               catalogue=["catalase"])
        self.assertEqual(row_for(scored, "catalase")["evidence_kind"], trait_detection.OBSERVED,
                         "a strain scored 0/5 was tested; that must stay distinguishable from a blank")
        self.assertFalse(trait_detection.is_undefined(row_for(scored, "catalase")["priority_score"]))

    def test_a_missing_component_is_dropped_from_the_score_not_zeroed(self):
        """A genome with no PAM scan must not be scored as a locus with no PAM site."""
        without_scan = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")], defence_screen_status="complete",
            catalogue=["chitinase"],
        )[0]
        self.assertTrue(trait_detection.is_undefined(without_scan["pam_target_sites"]))
        self.assertEqual(without_scan["score_components_used"],
                         "%d of %d" % (len(trait_detection.WEIGHTS) - 2, len(trait_detection.WEIGHTS)),
                         "the measured-function and target-site components are undefined here")
        scanned_and_empty = row_for(trait_detection.detect_traits(
            functional_hits=[hit("chitinase")], pam_context=[pam_row("OTHER")],
            defence_screen_status="complete", catalogue=["chitinase"],
        ), "chitinase")
        self.assertLess(scanned_and_empty["priority_score"], without_scan["priority_score"],
                        "a locus scanned and found to have no PAM site must score below one "
                        "that was never scanned; otherwise the absent scan is read as a negative")


class ExtrapolationIsFlaggedTests(unittest.TestCase):
    def test_a_call_resting_only_on_a_gene_name_is_flagged_extrapolated(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")], catalogue=["chitinase"],
        )
        found = row_for(rows, "chitinase")
        self.assertTrue(found["extrapolated"],
                        "an annotation hit with no assay behind it is an extrapolation")
        self.assertEqual(found["evidence_kind"], trait_detection.HYPOTHESIS)
        self.assertIn("not a measured function", found["evidence_basis"])
        self.assertIn("hypothesis", trait_detection.describe_row(found))

    def test_an_assay_removes_the_extrapolation_flag(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")],
            bank_scores={"B12": {"chitinase": 3}}, catalogue=["chitinase"],
        )
        self.assertFalse(row_for(rows, "chitinase")["extrapolated"])

    def test_an_untested_row_is_not_called_an_extrapolation(self):
        rows = trait_detection.detect_traits(catalogue=["chitinase"])
        self.assertFalse(row_for(rows, "chitinase")["extrapolated"],
                         "nothing was extrapolated from: the row is untested, a different claim")
        self.assertIn("untested", trait_detection.describe_row(row_for(rows, "chitinase")))


class EditabilityTests(unittest.TestCase):
    def test_a_locus_with_no_supported_pam_site_is_marked_not_editable(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase", feature_id="F1")],
            pam_context=[pam_row("F9")],
            defence_hits=[], defence_screen_status="complete",
            catalogue=["chitinase"],
        )
        found = row_for(rows, "chitinase")
        self.assertEqual(found["editable"], "no")
        self.assertEqual(found["pam_target_sites"], 0)
        self.assertIn("no target site in this locus", found["editability_basis"])
        self.assertIn("introduced editor", found["editability_basis"],
                      "'not editable at the native PAM' must not read as 'cannot be edited'")

    def test_a_genome_with_no_pam_scan_is_unknown_not_not_editable(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")], defence_screen_status="complete",
            catalogue=["chitinase"],
        )
        found = row_for(rows, "chitinase")
        self.assertEqual(found["editable"], "unknown",
                         "an absent scan is not evidence that the locus cannot be edited")
        self.assertTrue(trait_detection.is_undefined(found["pam_target_sites"]))

    def test_a_defence_hit_is_reported_as_a_barrier_on_an_editable_locus(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")], pam_context=[pam_row("F1")],
            defence_hits=[{"category": "restriction_modification", "feature_id": "RM1"}],
            defence_screen_status="complete", catalogue=["chitinase"],
        )
        found = row_for(rows, "chitinase")
        self.assertEqual(found["editable"], "yes, with a delivery barrier")
        self.assertIn("1 restriction-modification", found["defence_evidence"])

    def test_an_unavailable_defence_screen_is_not_an_absence_of_barriers(self):
        for status in ("", "unavailable", "not_run", "failed", "timeout"):
            with self.subTest(status=status):
                rows = trait_detection.detect_traits(
                    functional_hits=[hit("chitinase")], pam_context=[pam_row("F1")],
                    defence_hits=[], defence_screen_status=status, catalogue=["chitinase"],
                )
                found = row_for(rows, "chitinase")
                self.assertEqual(found["editable"], "yes, barrier unknown")
                self.assertIn("did not run", found["defence_evidence"])
                self.assertNotIn("no defence hit from a completed screen", found["defence_evidence"])

    def test_a_completed_screen_with_no_hit_is_a_measured_absence(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")], pam_context=[pam_row("F1")],
            defence_hits=[], defence_screen_status="complete", catalogue=["chitinase"],
        )
        found = row_for(rows, "chitinase")
        self.assertEqual(found["editable"], "yes")
        self.assertEqual(found["defence_evidence"], "no defence hit from a completed screen")


class ScoreIsNotAProbabilityTests(unittest.TestCase):
    def test_the_label_never_claims_to_be_a_probability(self):
        self.assertNotIn("probab", trait_detection.SCORE_LABEL.lower())

    def test_the_docstring_states_what_the_detector_is(self):
        text = trait_detection.__doc__.lower()
        for claim in ("no learned parameters", "no training set", "hypothesis", "untested"):
            with self.subTest(claim=claim):
                self.assertIn(claim, text)

    def test_the_weighted_mean_is_taken_over_defined_components_only(self):
        rows = trait_detection.detect_traits(
            bank_scores={"B12": {"protease": 5}}, annotation_available=False,
            catalogue=["protease"],
        )
        found = row_for(rows, "protease")
        self.assertEqual(found["score_components_used"], "1 of %d" % len(trait_detection.WEIGHTS))
        self.assertEqual(found["priority_score"], 1.0,
                         "with one component defined at its maximum the score is that component, "
                         "not that component diluted by three absent ones")

    def test_summarise_counts_rows_and_never_derives_a_rate(self):
        rows = trait_detection.detect_traits(
            functional_hits=[hit("chitinase")], bank_scores={"B12": {"protease": 2}},
            catalogue=["chitinase", "protease", "catalase"],
        )
        counts = trait_detection.summarise(rows)
        self.assertEqual(counts["candidates"], len(rows))
        self.assertEqual(counts["measurement_backed"], 1)
        self.assertEqual(counts["hypotheses"], 1)
        self.assertEqual(counts["untested"], 1)
        self.assertEqual(counts["unscored"], 1)
        self.assertTrue(all(isinstance(value, int) and not math.isnan(value)
                            for value in counts.values()))


if __name__ == "__main__":
    unittest.main()
