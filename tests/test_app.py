"""End-to-end interface test: drive the genome window as a user would.

This used to be opt-in behind ``AGRIPAM_RUN_APP_TESTS=1`` because it could not
pass: the genome window's input selector was an ``st.segmented_control``, and
Streamlit's own AppTest harness cannot read a single-select ButtonGroup (it
iterates the selected label character by character). With that widget replaced
by an equivalent horizontal radio the test passes, so it now runs by default
and the interface layer is covered by the ordinary suite. It is skipped only
where Streamlit itself is absent, since the application is an optional extra
of the package.
"""
import importlib.util
import unittest
from pathlib import Path

_HAS_STREAMLIT = importlib.util.find_spec("streamlit") is not None


class AppTests(unittest.TestCase):
    @unittest.skipUnless(_HAS_STREAMLIT, "streamlit is not installed (pip install 'agripam[app]')")
    def test_builtin_genome_workflow(self):
        from streamlit.testing.v1 import AppTest

        app = Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py"
        at = AppTest.from_file(str(app), default_timeout=20).run()
        # The source selector lives inside st.form("genome_analysis_form"), so
        # its value is pending until the form is submitted. Do not call run()
        # between selecting and submitting: Streamlit 1.50 carried the pending
        # value across that extra run, 1.68 discards it, and the form then
        # submits its default ("Upload FASTA") -- which is what CI reported as
        # "Choose a FASTA file before starting the analysis". Setting the
        # widget and clicking the submit button in one run is correct on both.
        source = next(widget for widget in at.selectbox if widget.label == "Genome source")
        source.select("Built-in demonstration")
        submit = next(widget for widget in at.button if widget.label == "Analyze genome")
        at = submit.click().run(timeout=20)
        self.assertFalse(at.exception)
        # The genome window catches ValueError, RuntimeError and TimeoutError
        # and reports them through st.error, so a failed analysis leaves no
        # exception for AppTest to see -- only a missing result. Asserting on
        # the rendered errors first means the suite reports the cause instead
        # of a KeyError on whichever metric happened to be read.
        self.assertEqual([error.value for error in at.error], [])
        metrics = {metric.label: metric.value for metric in at.metric}
        self.assertIn("TTC candidates", metrics, "rendered metrics: %s" % sorted(metrics))
        self.assertEqual(metrics["TTC candidates"], "1")

    @unittest.skipUnless(_HAS_STREAMLIT, "streamlit is not installed (pip install 'agripam[app]')")
    def test_community_ranking_and_knowledgebase_are_wired(self):
        """The two library modules must be reachable from the interface.

        ``agripam.community_ranking`` and ``agripam.knowledgebase`` arrived with
        passing unit tests and nothing calling them, which is the failure this
        project keeps finding in itself: code that is built but not wired. Unit
        tests on the modules cannot catch a disconnection, so this test drives
        the window instead -- it loads the synthetic example bank, asks for
        alternatives and reads the table back.
        """
        from streamlit.testing.v1 import AppTest
        from agripam import syncom, syncom_io

        root = Path(__file__).resolve().parents[1]
        at = AppTest.from_file(str(root / "app" / "streamlit_app.py"), default_timeout=60).run()

        # agripam.knowledgebase: the withdraw control is what calls
        # delete_records and with_record_ids.
        self.assertIn("Delete database records",
                      [getattr(exp, "label", "") for exp in at.expander])

        at = next(c for c in at.checkbox if c.key == "syncom_use_example").set_value(True).run()
        at = next(b for b in at.button if b.key == "syncom_run").click().run()

        # AppTest reports a multiselect's options already formatted, so the raw
        # function keys come from the library the window itself uses.
        sheets = syncom_io.read_workbook(root / "data" / "syncom" / "SynCom_example_filled.xlsx")
        example_bank, _ = syncom_io.build_bank(sheets)
        keys = list(syncom.bank_functions(example_bank))[:3]
        at = next(m for m in at.multiselect if m.key == "syncom_rank_objectives").set_value(keys).run()
        self.assertFalse(at.exception)

        self.assertIn("Ranked community alternatives", [h.value for h in at.subheader])
        ranked = next(
            (f.value for f in at.dataframe
             if {"rank", "members", "untested pairs"} <= set(getattr(f.value, "columns", []))),
            None,
        )
        self.assertIsNotNone(ranked, "the ranked-alternatives table was not rendered")
        self.assertGreater(len(ranked), 0)
        # Never imputed: a community is offered with what was measured about it.
        self.assertEqual(list(ranked["rank"])[0], 1)

    @unittest.skipUnless(_HAS_STREAMLIT, "streamlit is not installed (pip install 'agripam[app]')")
    def test_syncom_decision_reaches_genome_design(self):
        """The community decision must travel to the genome window.

        The application's own banner says it links the choice of community, the
        member to edit, the editing target and the construct in one auditable
        workflow. Until this hand-off existed that link was not in the code:
        each window stood alone and the objective stated in window 1 reached
        nothing. This test holds the thread in place.
        """
        from streamlit.testing.v1 import AppTest

        root = Path(__file__).resolve().parents[1]
        at = AppTest.from_file(str(root / "app" / "streamlit_app.py"), default_timeout=60).run()
        self.assertIn("Editing route selector", [h.value for h in at.subheader])

        at = next(c for c in at.checkbox if c.key == "syncom_use_example").set_value(True).run()
        at = next(b for b in at.button if b.key == "syncom_run").click().run()
        # The synthetic example bank has no functional gap, so the objective
        # list offers only the two fallbacks; either is a real decision.
        objective = next(s for s in at.selectbox if s.key == "scenario_selected_objective")
        at = objective.set_value("Preserve or regulate an existing function").run()
        at = next(b for b in at.button if b.key == "scenario_handoff").click().run()
        self.assertFalse(at.exception)

        handoff = at.session_state["design_handoff"]
        self.assertTrue(handoff["chassis"])
        self.assertEqual(handoff["objective"], "Preserve or regulate an existing function")
        self.assertGreaterEqual(len(handoff["community"]), 2)
        # Protected functions are what window 3 uses to set candidates aside.
        self.assertTrue(handoff["protected_functions"])
        self.assertIn("modification", handoff)
        self.assertIn("readout", handoff)


if __name__ == "__main__":
    unittest.main()
