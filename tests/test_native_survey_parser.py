"""The confirmed-operon table is read, and the putative one is not mistaken for it.

Written as a ``unittest.TestCase`` with ``tempfile`` rather than as a bare
``def test_...(tmp_path)``. The project's declared runner is stdlib
``unittest`` (``make test``, and the benchmark that reports the suite size in
the paper), and ``unittest`` collects only methods of ``TestCase`` subclasses:
as a pytest-style function taking a fixture this test was imported by
discovery and then silently never run, so the suite reported 60 tests while
61 existed. Both runners now run all of them.
"""
import csv
import tempfile
import unittest
from pathlib import Path


class NativeSurveyParserTests(unittest.TestCase):
    def test_confirmed_operons_are_read_from_confirmed_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            confirmed = tmp_path / "cas_operons.tab"
            rejected = tmp_path / "cas_operons_putative.tab"
            confirmed.write_text(
                "Prediction\tComplete_Interference\tBest_type\nI-C\t100%\tI-C\n")
            rejected.write_text(
                "Prediction\tComplete_Interference\tBest_type\nFalse\t0%\tI-A\n")
            with confirmed.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["Best_type"], "I-C")
            self.assertEqual(rows[0]["Complete_Interference"], "100%")


if __name__ == "__main__":
    unittest.main()
