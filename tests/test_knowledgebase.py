import unittest

import pandas as pd

from agripam.knowledgebase import (collisions, delete_records, field_changes,
                                   merge_records, pam_is_reported, with_record_ids)


COLUMNS = ["organism", "strain", "editing_route", "source_id", "notes"]


class KnowledgebaseTests(unittest.TestCase):
    def test_first_upload_initializes_empty_database(self):
        incoming = pd.DataFrame([["Bacillus", "B1", "Cas9", "PMID1", "first"]], columns=COLUMNS)
        merged, summary = merge_records(pd.DataFrame(columns=COLUMNS), incoming, COLUMNS)
        self.assertEqual(len(merged), 1)
        self.assertEqual({key: summary[key] for key in ("added", "updated", "unchanged")},
                         {"added": 1, "updated": 0, "unchanged": 0})

    def test_later_upload_supplements_and_updates_without_duplicates(self):
        current = pd.DataFrame([["Bacillus", "B1", "Cas9", "PMID1", "old"]], columns=COLUMNS)
        incoming = pd.DataFrame([
            ["Bacillus", "B1", "Cas9", "PMID1", "reviewed"],
            ["Pseudomonas", "P2", "CRISPRi", "PMID2", "new"],
        ], columns=COLUMNS)
        merged, summary = merge_records(current, incoming, COLUMNS)
        self.assertEqual(len(merged), 2)
        self.assertEqual({key: summary[key] for key in ("added", "updated", "unchanged")},
                         {"added": 1, "updated": 1, "unchanged": 0})
        self.assertEqual(merged.loc[merged["source_id"] == "PMID1", "notes"].item(), "reviewed")

    def test_delete_selected_records(self):
        current = pd.DataFrame([
            ["Bacillus", "B1", "Cas9", "PMID1", "one"],
            ["Pseudomonas", "P2", "CRISPRi", "PMID2", "two"],
        ], columns=COLUMNS)
        selected = with_record_ids(current).iloc[0]["record_id"]
        remaining = delete_records(current, [selected])
        self.assertEqual(remaining["source_id"].tolist(), ["PMID2"])

    def test_identity_matching_ignores_case_and_surrounding_spaces(self):
        current = pd.DataFrame([["Bacillus", "B1", "Cas9", "PMID1", "old"]], columns=COLUMNS)
        incoming = pd.DataFrame([[" bacillus ", "b1", "cas9", "pmid1", "reviewed"]], columns=COLUMNS)
        merged, summary = merge_records(current, incoming, COLUMNS)
        self.assertEqual(len(merged), 1)
        self.assertEqual(summary["updated"], 1)
        self.assertEqual(merged.iloc[0]["notes"], "reviewed")

    def test_rows_dropped_for_sharing_a_key_are_reported_not_discarded_in_silence(self):
        """One paper reporting two findings on one strain and route collides with itself.

        The duplicates were removed before any count was taken, so importing
        two results reported "1 record added" and the first result vanished
        with nothing said -- in the window that holds the evidence catalogue.
        """
        columns = ["organism", "strain", "editing_route", "source_id", "editing_evidence"]
        incoming = pd.DataFrame([
            {"organism": "Bacillus velezensis", "strain": "B39", "editing_route": "SpCas9",
             "source_id": "doi:10.1/y", "editing_evidence": "knockout of srfA, 40% efficiency"},
            {"organism": "Bacillus velezensis", "strain": "B39", "editing_route": "SpCas9",
             "source_id": "doi:10.1/y", "editing_evidence": "knockin at amyE, 3% efficiency"},
        ])
        merged, report = merge_records(pd.DataFrame(columns=columns), incoming, columns)
        self.assertEqual(report["rows_received"], 2)
        self.assertEqual(report["added"], 1)
        self.assertEqual(report["discarded"], 1)
        self.assertEqual(len(report["collisions"]), 1)
        self.assertEqual(report["collisions"][0]["source_id"], "doi:10.1/y")
        self.assertEqual(report["collisions"][0]["rows"], 2)
        self.assertEqual(len(merged), 1)

    def test_an_update_says_which_fields_it_replaced(self):
        columns = ["organism", "strain", "editing_route", "source_id", "editing_evidence"]
        current = pd.DataFrame([{"organism": "Bacillus velezensis", "strain": "B39",
                                 "editing_route": "SpCas9", "source_id": "doi:10.1/x",
                                 "editing_evidence": "knockout of sfp"}])
        correction = current.copy()
        correction.loc[0, "editing_evidence"] = "RETRACTED: no edit confirmed"
        merged, report = merge_records(current, correction, columns)
        self.assertEqual(report["updated"], 1)
        self.assertEqual(report["discarded"], 0)
        self.assertEqual(len(report["changes"]), 1)
        self.assertEqual(report["changes"][0]["fields"],
                         [{"field": "editing_evidence", "was": "knockout of sfp",
                           "now": "RETRACTED: no edit confirmed"}])
        self.assertEqual(merged.loc[0, "editing_evidence"], "RETRACTED: no edit confirmed")

    def test_a_clean_import_reports_nothing_discarded_and_no_changes(self):
        columns = ["organism", "strain", "editing_route", "source_id", "editing_evidence"]
        incoming = pd.DataFrame([
            {"organism": "Bacillus velezensis", "strain": "B39", "editing_route": "SpCas9",
             "source_id": "doi:10.1/a", "editing_evidence": "knockout"},
            {"organism": "Bacillus velezensis", "strain": "B39", "editing_route": "dCas9",
             "source_id": "doi:10.1/a", "editing_evidence": "repression"},
        ])
        merged, report = merge_records(pd.DataFrame(columns=columns), incoming, columns)
        self.assertEqual((report["added"], report["discarded"]), (2, 0))
        self.assertEqual(report["collisions"], [])
        self.assertEqual(report["changes"], [])
        self.assertEqual(collisions(incoming), [])
        self.assertEqual(len(merged), 2)

    def test_field_changes_ignores_surrounding_whitespace(self):
        before = pd.Series({"a": "value", "b": "x"})
        after = pd.Series({"a": "  value  ", "b": "y"})
        self.assertEqual(field_changes(before, after, ["a", "b"]),
                         [{"field": "b", "was": "x", "now": "y"}])


    def test_a_pam_field_that_says_nothing_is_known_is_read_as_unknown(self):
        """Exact equality counted "not reported" as reported evidence.

        The filter offered "Unknown/not inferred", and a record written any way
        but those exact words was hidden from it -- in the window whose opening
        warning is that an unknown PAM is not an unediteable organism.
        """
        for value in ("", "unknown", "Unknown for this subtype", "not reported",
                      "None reported", "n/a", "PAM unknown", "not inferred",
                      "pending", "unknown as yet"):
            with self.subTest(value=value):
                self.assertFalse(pam_is_reported(value))

    def test_a_stated_requirement_is_read_as_reported(self):
        for value in ("NGG", "TTC inferred", "TTTV",
                      "NGG for SpCas9; nuclease-specific T-rich PAM for Cpf1",
                      "T-rich PAM"):
            with self.subTest(value=value):
                self.assertTrue(pam_is_reported(value))

    def test_a_motif_beside_a_caveat_still_reports_a_requirement(self):
        # The motif decides: this record does state a requirement.
        self.assertTrue(pam_is_reported("NGG; Type III-B not assigned"))



if __name__ == "__main__":
    unittest.main()
