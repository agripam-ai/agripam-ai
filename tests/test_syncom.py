import unittest
from pathlib import Path

from agripam import syncom

ROOT = Path(__file__).resolve().parents[1]


class SynComTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bank = syncom.load_bank(ROOT / "data/syncom")

    def test_biosafety_hold_never_ranked_as_chassis(self):
        ranking = syncom.rank_chassis(["B1", "B39", "B56"], ["FI20"], self.bank)
        b1 = next(r for r in ranking if r["strain"] == "B1")
        self.assertFalse(b1["safety_eligible"])
        self.assertEqual(b1["rank"], "")
        self.assertEqual(b1["composite"], 0.0)

    def test_redundant_member_is_preferred_over_sole_provider(self):
        ranking = syncom.rank_chassis(["B1", "B39", "B56"], ["FI20"], self.bank)
        self.assertEqual(ranking[0]["strain"], "B56")
        b39 = next(r for r in ranking if r["strain"] == "B39")
        self.assertIn("chitinase", b39["functions_lost_if_removed"])

    def test_blank_cells_are_not_zero(self):
        self.assertIsNone(self.bank["traits"]["54"]["catalase"])

    def test_incompatible_strains_are_not_assembled(self):
        community = syncom.assemble(self.bank, ["FI20"], size=4)
        self.assertNotIn("B34", community)
        self.assertNotIn("54", community)

    def test_weight_sensitivity_is_deterministic(self):
        a = syncom.weight_sensitivity(["B39", "B56"], ["FI20"], self.bank)
        b = syncom.weight_sensitivity(["B39", "B56"], ["FI20"], self.bank)
        self.assertEqual(a, b)

    def test_absent_evidence_is_not_scored_as_a_bad_result(self):
        """Untested compatibility must not be ranked as measured antagonism.

        A missing fit was read as 0.0, so a member with no compatibility test
        scored exactly the same composite as one measured as inhibiting every
        partner. The rule held in one direction only: untested was never read
        as compatible, but it was read as incompatible.
        """
        from agripam import syncom

        members = ["A1", "A2", "A3"]
        base = {
            "traits": {m: {"catalase": 4, "chitinase": 3} for m in members},
            "functions": {"catalase": "catalase", "chitinase": "chitinase"},
            "kind": {m: "bacterium" for m in members},
            "fungi": {m: {} for m in members},
            "meta": {m: {"biosafety_hold": "no", "biosafety_reason": "",
                         "editing_precedent_tier": "none", "editing_precedent_note": ""}
                     for m in members},
            "pairs": {frozenset(("A2", "A3")): "mixes"},
        }
        untested = {bank_row["strain"]: bank_row for bank_row in syncom.rank_chassis(members, [], base)}["A1"]
        self.assertFalse(untested["rankable"])
        self.assertEqual(untested["rank"], "")
        self.assertIn("no compatibility test", untested["not_ranked_reason"])
        self.assertNotEqual(untested["composite"], untested["composite"])  # NaN, not a score

        antagonist = {**base, "pairs": {**base["pairs"],
                                        frozenset(("A1", "A2")): "inhibits",
                                        frozenset(("A1", "A3")): "inhibits"}}
        measured = {row["strain"]: row for row in syncom.rank_chassis(members, [], antagonist)}["A1"]
        self.assertTrue(measured["rankable"], "a measured result must still be ranked")
        self.assertEqual(measured["fit_score"], 0.0)
        # The two cases must no longer be indistinguishable in the ranking.
        self.assertNotEqual(str(untested["composite"]), str(measured["composite"]))

    def test_nothing_delivered_means_no_dispensability_marks(self):
        """With no function delivered, every member used to score 100 for dispensability.

        That silently turned 35% of the composite into a constant whenever a
        bank's scores topped out below the chosen threshold.
        """
        from agripam import syncom

        members = ["A1", "A2"]
        bank = {
            "traits": {m: {"catalase": 4} for m in members},
            "functions": {"catalase": "catalase"},
            "kind": {m: "bacterium" for m in members},
            "fungi": {m: {} for m in members},
            "meta": {m: {"biosafety_hold": "no", "biosafety_reason": "",
                         "editing_precedent_tier": "none", "editing_precedent_note": ""}
                     for m in members},
            "pairs": {frozenset(members): "mixes"},
            "threshold": 5,  # above every score in the bank
        }
        score, lost = syncom.dispensability("A1", members, bank)
        self.assertNotEqual(score, score, "dispensability must be NaN, not full marks")
        self.assertEqual(lost, [])
        rows = syncom.rank_chassis(members, [], bank)
        self.assertTrue(all(not row["rankable"] for row in rows))
        self.assertTrue(all("no function is delivered" in row["not_ranked_reason"] for row in rows))
        self.assertEqual(syncom.weight_sensitivity(members, [], bank), {})

class UntestedPairReportingTests(unittest.TestCase):
    """A community may rest on pairs nobody measured, and must say so.

    The assembler keeps a strain that is untested against a chosen bacterium,
    because absent evidence must not read as incompatible, and a hand-picked
    community is under no constraint at all. The only sign used to be a member
    sitting unranked further down the page.
    """

    @staticmethod
    def _bank(pairs):
        members = ["A1", "A2", "A3"]
        return {
            "traits": {m: {"catalase": 4} for m in members},
            "functions": {"catalase": "catalase"},
            "kind": {m: "bacterium" for m in members},
            "fungi": {m: {} for m in members},
            "meta": {m: {"biosafety_hold": "no", "biosafety_reason": "",
                         "editing_precedent_tier": "none", "editing_precedent_note": ""}
                     for m in members},
            "pairs": pairs,
            "threshold": 2,
        }

    def test_an_untested_pair_in_the_community_is_listed(self):
        bank = self._bank({frozenset(["A1", "A2"]): "mixes"})
        self.assertEqual(syncom.untested_pairs(["A1", "A2", "A3"], bank),
                         [("A1", "A3"), ("A2", "A3")])

    def test_a_fully_tested_community_reports_nothing(self):
        bank = self._bank({frozenset(["A1", "A2"]): "mixes",
                           frozenset(["A1", "A3"]): "mixes",
                           frozenset(["A2", "A3"]): "mixes"})
        self.assertEqual(syncom.untested_pairs(["A1", "A2", "A3"], bank), [])

    def test_the_analysis_warns_and_the_member_is_unranked_for_the_same_reason(self):
        from agripam import syncom_io

        bank = self._bank({frozenset(["A1", "A2"]): "mixes"})
        result = syncom_io.analyze(bank, members=["A1", "A3"], fungi=[])
        self.assertEqual(result["untested_pairs"], [["A1", "A3"]])
        self.assertTrue(any("never been tested against each other" in w
                            for w in result["warnings"]))
        # The warning and the unranked reason must agree: the same missing
        # measurement explains both.
        self.assertTrue(all(not row["rankable"] for row in result["ranking"]))
        self.assertTrue(all("no compatibility test" in row["not_ranked_reason"]
                            for row in result["ranking"]))


if __name__ == "__main__":
    unittest.main()
