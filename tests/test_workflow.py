"""Annotation keyword screening."""

import unittest


class AnnotationKeywordMatchingTests(unittest.TestCase):
    """A three-letter gene symbol inside an unrelated word is not a function.

    _keyword_hits required short symbols to match whole tokens; _classify_feature
    did not, and the agronomic screen shown beside the genes a target would
    interrupt therefore called "putative defense-associated protein" a
    lipopeptide-synthesis gene, because "defense" contains the fengycin symbol
    "fen". Both screens now share one matcher.
    """

    def test_a_short_symbol_inside_another_word_is_not_a_hit(self):
        from agripam.workflow import _classify_feature
        for product in ("putative defense-associated protein",
                        "constitutive membrane protein",
                        "binary toxin component",
                        "site-specific recombinase"):
            with self.subTest(product=product):
                self.assertEqual(_classify_feature({"gene": "", "product": product}),
                                 ("not flagged", "not flagged"))

    def test_a_gene_symbol_and_its_locus_suffix_still_match(self):
        from agripam.workflow import _classify_feature
        expected = {"ituD synthetase": "lipopeptide_synthesis",
                    "srfAA surfactin synthetase": "lipopeptide_synthesis",
                    "nifH nitrogenase component": "nitrogen_metabolism",
                    "pqqB biosynthesis protein": "phosphate_solubilization"}
        for product, category in expected.items():
            with self.subTest(product=product):
                self.assertIn(category, _classify_feature({"gene": "", "product": product})[1])

    def test_descriptive_terms_and_growth_labels_are_unchanged(self):
        from agripam.workflow import _classify_feature
        self.assertIn("hydrolytic_enzymes",
                      _classify_feature({"gene": "", "product": "chitinase ChiA"})[1])
        self.assertIn("ribosomal protein",
                      _classify_feature({"gene": "", "product": "50S ribosomal protein L2"})[0])


if __name__ == "__main__":
    unittest.main()
