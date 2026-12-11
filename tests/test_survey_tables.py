"""Cells of the survey tables that hold lists are split before they are used.

Two columns hold comma-separated lists: ``isolate`` can name several submitted
isolates sent in under one public genome, and ``predicted_subtypes`` holds
every subtype found in one genome. Both were read as single values.

The cost of the first was a measured negative reported as an absent one. Two
Pseudomonas knackmussii references were screened for B58 and B59 and came back
with no complete locus, but the cell reads "B59, B58", so an equality test
matched neither isolate and the decision table advised screening references
that had already been screened. The cost of the second was a type cell that
repeated I-E and I-F once per combination they appeared in, and that gave a
subtype seen in one genome of five the same weight as one seen in all five.
"""

import sys
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from agripam import survey_tables  # noqa: E402

SURVEY = ROOT / "results" / "public_native_system_survey"
COHORT = ROOT / "data" / "agricultural_isolate_native_system_cohort.tsv"
ARCHITECTURE = ROOT / "results" / "discovery_operon_architecture_summary.tsv"
PANEL = ROOT / "results" / "defense_atlas_genome_by_system.tsv"


def survey_rows() -> pd.DataFrame:
    """The combined corrected survey, loaded as the application loads it."""
    priority = sorted(SURVEY.glob("priority_results_*.tsv"))
    waves = sorted(SURVEY.glob("wave*.tsv"))
    frames = []
    for paths, rename in ((priority, False), (waves, True)):
        if not paths:
            continue
        frame = pd.concat([pd.read_csv(path, sep="\t", keep_default_na=False) for path in paths],
                          ignore_index=True).drop_duplicates("canonical_assembly", keep="last")
        if rename and "related_submitted_isolates" in frame.columns:
            frame = frame.rename(columns={"related_submitted_isolates": "isolate"})
        frames.append(frame)
    combined = pd.concat(frames, ignore_index=True).drop_duplicates("canonical_assembly", keep="last")
    return combined[combined["parser_revision"].eq("confirmed_cas_operons_tab_v2")]


class SplittingTests(unittest.TestCase):
    def test_an_isolate_matches_its_own_entry_and_not_a_longer_id(self):
        self.assertTrue(survey_tables.mentions("B59, B58", "B58"))
        self.assertTrue(survey_tables.mentions("B59, B58", "B59"))
        self.assertTrue(survey_tables.mentions("B55", "B55"))
        # Substring matching is what made this column wrong in the first place.
        self.assertFalse(survey_tables.mentions("B55", "B5"))
        self.assertFalse(survey_tables.mentions("B59, B58", "B5"))
        self.assertFalse(survey_tables.mentions("", "B58"))

    def test_every_subtype_in_a_cell_is_named_and_counted_by_genome(self):
        cells = ["I-E, I-F", "I-E, I-F, II-D, III-B", "I-E, I-F, IV-A1", "I-F", "I-F"]
        self.assertEqual(
            survey_tables.format_subtypes(cells, 5),
            "Type I-F (5/5), Type I-E (3/5), Type II-D (1/5), Type III-B (1/5), Type IV-A1 (1/5)")
        # Without a denominator the counts are left to an adjacent column.
        self.assertEqual(survey_tables.format_subtypes(["I-A, I-C"]), "Type I-A, Type I-C")

    def test_nothing_found_is_never_rendered_as_a_subtype(self):
        for placeholder in ("Not detected", "not detected", "", "-", "None", "unknown"):
            with self.subTest(cell=placeholder):
                self.assertEqual(survey_tables.format_subtypes([placeholder], 1), "")
                self.assertEqual(survey_tables.split_subtypes(placeholder), [])


# The survey tables are not part of the published repository's curated subset,
# so the checks that read them are skipped there rather than failing. The
# splitting itself is covered above on fixed cells, which run everywhere.
_HAS_SURVEY = bool(list(SURVEY.glob("*.tsv"))) and COHORT.exists()


@unittest.skipUnless(_HAS_SURVEY, "the public-reference survey tables are not in this checkout")
class SurveyDataTests(unittest.TestCase):
    """The defects as they stood in the shipped tables."""

    def test_isolates_sharing_one_survey_row_still_count_as_screened(self):
        rows = survey_rows()
        shared = sorted({cell for cell in rows["isolate"].astype(str) if "," in cell})
        self.assertTrue(shared, "no survey row names several isolates; this guard has nothing to protect")
        cohort = set(pd.read_csv(COHORT, sep="\t", keep_default_na=False)["strain"].astype(str))
        for cell in shared:
            for isolate in survey_tables.split_cell(cell):
                with self.subTest(isolate=isolate):
                    self.assertIn(isolate, cohort,
                                  f"{isolate} shares a survey row but is not a bank strain")
                    screened = rows[rows["isolate"].apply(survey_tables.mentions, args=(isolate,))]
                    self.assertFalse(screened.empty,
                                     f"{isolate} is listed in the cell {cell!r} but matches no survey row, "
                                     "so its screen would be reported as pending")

    def test_no_rendered_type_cell_repeats_a_subtype(self):
        rows = survey_rows().copy()
        for column in ("complete_interference_operons", "trusted_arrays"):
            rows[column] = pd.to_numeric(rows[column], errors="coerce").fillna(0)
        positives = rows[(rows["complete_interference_operons"] > 0) & (rows["trusted_arrays"] > 0)]
        self.assertFalse(positives.empty)
        for isolate, group in positives.groupby("isolate"):
            with self.subTest(isolate=isolate):
                cell = survey_tables.format_subtypes(group["predicted_subtypes"],
                                                     group["canonical_assembly"].nunique())
                named = [part.split(" (")[0] for part in cell.split(", ")]
                self.assertEqual(len(named), len(set(named)), f"{isolate} names a subtype twice: {cell}")
                self.assertTrue(all(part.startswith("Type ") for part in cell.split(", ")),
                                f"{isolate} has an entry with no Type prefix: {cell}")


@unittest.skipUnless(ARCHITECTURE.exists() and PANEL.exists(),
                     "the defence-atlas result tables are not in this checkout")
class PanelFigureTests(unittest.TestCase):
    """The hand-written B34 panel figure is recomputed from its own tables.

    "Type I-C: 7/24; Type III-B: 5/24" is written out twice in the application
    and read from nothing. It is correct today. Nothing would have said so if
    the panel were ever rescanned.
    """

    def test_the_b34_panel_counts_match_the_operon_architecture_summary(self):
        architecture = pd.read_csv(ARCHITECTURE, sep="\t").set_index("subtype")["genomes"].to_dict()
        panel = pd.read_csv(PANEL, sep="\t")
        total = panel[panel["species"].str.contains("polymyxa")]["accession"].nunique()
        self.assertEqual(total, 24)
        self.assertEqual(architecture.get("I-C"), 7)
        self.assertEqual(architecture.get("III-B"), 5)

        # Both places the figure is written out, in the wording each uses.
        i_c, iii_b = architecture["I-C"], architecture["III-B"]
        shown = (ROOT / "app" / "streamlit_app.py").read_text()
        for phrase in (f"Type I-C: {i_c}/{total}; Type III-B: {iii_b}/{total}",
                       f"Reference evidence: Type I-C {i_c}/{total}; Type III-B {iii_b}/{total}"):
            with self.subTest(phrase=phrase):
                # assertIn would print the whole application source on failure.
                self.assertTrue(phrase in shown,
                                f"{phrase!r} is not displayed; the panel figure no longer "
                                f"matches {ARCHITECTURE.name}")


if __name__ == "__main__":
    unittest.main()
