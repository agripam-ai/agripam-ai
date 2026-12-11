"""The functions a user asks to protect must actually be protected.

Window 2 promises that a candidate whose annotation overlaps a protected
function is set aside in window 3. The first implementation split the function
name into tokens of four or more characters and asked whether each appeared
anywhere inside the annotated product, which failed in both directions at once
on the project's own default function names.
"""
import unittest

from agripam import protected_functions as pf


class ProtectedFunctionTests(unittest.TestCase):
    def test_bare_generic_token_no_longer_excludes_unrelated_genes(self):
        """'N_free_growth' once reduced to the single token 'free'."""
        keywords = pf.keywords_for("N_free_growth")
        for unrelated in ("free methionine-R-sulfoxide reductase",
                          "iron-free hydrogenase",
                          "free-living nitrogen regulator"):
            self.assertFalse(pf.matches(unrelated, keywords),
                             "'free' must not set aside %r" % unrelated)
        self.assertTrue(pf.matches("nitrogenase iron protein NifH", keywords))

    def test_phosphate_solubilization_protects_the_gene_that_does_it(self):
        """'solubilization' appears in no annotation, so nothing was protected."""
        keywords = pf.keywords_for("P_solubilization")
        self.assertNotIn("solubilization", keywords)
        self.assertTrue(pf.matches("alkaline phosphatase PhoD", keywords))
        self.assertTrue(pf.matches("PQQ-dependent glucose dehydrogenase", keywords)
                        or pf.matches("pqq biosynthesis protein PqqB", keywords))

    def test_whole_words_only(self):
        """A keyword must not match inside a longer unrelated word."""
        self.assertFalse(pf.matches("chitinase-like regulator of katalaseless growth",
                                    {"kate"}))
        self.assertTrue(pf.matches("catalase-peroxidase KatG", {"katg"}))
        self.assertFalse(pf.matches("ribosomal protein S12", pf.keywords_for("chitinase")))
        self.assertTrue(pf.matches("endo-1,3-beta-glucanase", pf.keywords_for("glucanase")))

    def test_a_function_with_no_vocabulary_is_reported_not_silently_ignored(self):
        """An unenforceable protection must be declared, never treated as applied."""
        enforceable, unenforceable = pf.resolve(
            ["K_solubilization", "catalase", "  ", "chitinase"])
        self.assertIn("K_solubilization", unenforceable)
        self.assertEqual(sorted(enforceable), ["catalase", "chitinase"])

    def test_matched_functions_reports_each_protection_separately(self):
        enforceable, _ = pf.resolve(["catalase", "chitinase"])
        self.assertEqual(pf.matched_functions("catalase-peroxidase KatG", enforceable),
                         ["catalase"])
        self.assertEqual(pf.matched_functions("ribosomal protein S12", enforceable), [])


if __name__ == "__main__":
    unittest.main()
