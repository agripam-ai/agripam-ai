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

import pandas as pd

_HAS_STREAMLIT = importlib.util.find_spec("streamlit") is not None
# The survey tables the decision table reads are not published with the
# curated subset, so the test that reads the rendered table skips there.
_HAS_SURVEY = bool(list((Path(__file__).resolve().parents[1]
                         / "results" / "public_native_system_survey").glob("*.tsv")))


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

        # The example is one of four workbook sources now, not a checkbox.
        at = next(r for r in at.radio if r.key == "syncom_source_kind").set_value("Synthetic example").run()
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
        # Window 1 rendered. Its sections are collapsible panels now, so this
        # checks the window's own heading rather than a subheader that became
        # an expander label.
        self.assertIn("From target organism to validated edit",
                      [h.value for h in at.header])

        # The example is one of four workbook sources now, not a checkbox.
        at = next(r for r in at.radio if r.key == "syncom_source_kind").set_value("Synthetic example").run()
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

    @unittest.skipUnless(_HAS_STREAMLIT, "streamlit is not installed (pip install 'agripam[app]')")
    def test_start_here_shows_the_pipeline_from_isolation(self):
        """The first window must show the pipeline it claims to support.

        Its header reads "From target organism to validated edit", but the
        roadmap began at "define the objective" with an assembled genome
        already in hand: isolation, conservation, maintenance, identification,
        antagonism, compatibility and the beneficial-trait assays -- all of
        which the bank is built from -- appeared nowhere. A reader could not
        tell which stages the software serves and which it only records.
        """
        from streamlit.testing.v1 import AppTest

        app = Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py"
        at = AppTest.from_file(str(app), default_timeout=60).run()
        self.assertFalse(at.exception)

        stages = next(
            (f.value for f in at.dataframe
             if {"Stage", "At the bench", "What AgriPAM does with it"}
             <= set(getattr(f.value, "columns", []))),
            None,
        )
        self.assertIsNotNone(stages, "the pipeline table was not rendered")
        joined = " ".join(stages["Stage"]).lower()
        for stage in ("isolation", "conservation", "maintenance", "identification",
                      "antagonism", "compatibility", "beneficial", "biosafety",
                      "syncom design", "which member to edit"):
            self.assertIn(stage, joined, "pipeline stage missing: %s" % stage)

        # Every stage has to say what the software refuses to conclude there;
        # an empty cell would turn the column into decoration.
        refusals = [str(value).strip() for value in stages["What it never does"]]
        self.assertTrue(all(refusals), "a stage has no stated refusal")

        # The two load-bearing numbers in the chassis weighting are quoted in
        # the table, so they cannot drift from agripam.syncom.WEIGHTS unnoticed.
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from agripam import syncom

        editing_row = next(row for row in stages.to_dict("records")
                           if "edit" in row["Stage"].lower())
        for weight in (syncom.WEIGHTS["fit"], syncom.WEIGHTS["dispensability"],
                       syncom.WEIGHTS["editability"]):
            self.assertIn("%.2f" % weight, editing_row["What AgriPAM does with it"],
                          "the stated chassis weights do not match agripam.syncom.WEIGHTS")



    @unittest.skipUnless(_HAS_STREAMLIT, "streamlit is not installed (pip install 'agripam[app]')")
    def test_the_reference_pam_panel_shows_what_was_observed(self):
        """A rank out of 64 is not evidence that the triplet has ever worked.

        Every positive example in the training set is TTC, and the panel
        presented all 64 triplets as a "Model probability" with a rank, so
        TAC at rank 2 looked like the second best measured context. It has no
        observed positive at all. The mobile-element toggle also defaulted to
        on, which asserted context nobody had evidenced and raised the figure
        for TTC from 81.3 to 97.2.
        """
        from streamlit.testing.v1 import AppTest

        app = Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py"
        at = AppTest.from_file(str(app), default_timeout=60).run(timeout=60)
        self.assertFalse(at.exception)

        toggle = next(w for w in at.toggle
                      if w.label == "Target lies near mobile-element features")
        self.assertFalse(toggle.value, "the mobile-element context is asserted by default again")

        labels = {metric.label for metric in at.metric}
        self.assertIn("Prioritization score", labels)
        self.assertIn("Observed positives", labels)
        self.assertNotIn("Model probability", labels)
        observed = next(m.value for m in at.metric if m.label == "Observed positives")
        self.assertEqual(observed, "1 / 19", "TTC without mobile context: 1 positive in 19")

        box = next(w for w in at.text_input if w.label == "Candidate 3-nt PAM")
        at = box.set_value("TAC").run(timeout=60)
        self.assertFalse(at.exception)
        self.assertEqual(next(m.value for m in at.metric if m.label == "Rank in context"), "2 / 64")
        self.assertEqual(next(m.value for m in at.metric if m.label == "Observed positives"), "0 / 14")
        self.assertTrue(any("No positive example" in w.value for w in at.warning),
                        "a triplet with no observed success is ranked second with no warning")

    @unittest.skipUnless(_HAS_STREAMLIT, "streamlit is not installed (pip install 'agripam[app]')")
    def test_the_trait_panel_reports_evidence_and_refuses_to_score_absent_evidence(self):
        """The candidate-characteristics panel, driven through the window.

        A unit test on ``agripam.trait_detection`` cannot catch the panel being
        wired to the wrong table, dropping the evidence column, or rendering an
        undefined score as a zero -- and an undefined score shown as 0.0 in the
        rendered table is precisely the defect this module exists to avoid.

        The genome window takes its input through a file uploader, which
        AppTest cannot drive, so the workflow is run here and its own output
        seeded into the session state exactly as the window stores it. One
        annotation hit and one bank score are added to that output: the
        checkout has no database-backed annotator installed, so the real run
        names no gene products and every characteristic would be untested,
        which would leave the populated half of the panel untested too. Both
        added rows carry the schema the workflow writes.
        """
        import math

        from streamlit.testing.v1 import AppTest

        from agripam import trait_detection
        from agripam.workflow import run_genome_workflow, zip_results

        root = Path(__file__).resolve().parents[1]
        fasta = ">contig_1\n" + ("ATGCGATTCGGATCCGAAATTCGCTAGCATCGGATCGGATCGAACTTTAGCGC" * 40) + "\n"
        work, manifest = run_genome_workflow(fasta, "panel probe", root, include_heavy=False)
        tables = {path.name: pd.read_csv(path, sep="\t").to_dict(orient="records")
                  for path in sorted(work.glob("*.tsv"))}
        context = tables.get("pam_gene_context.tsv", [])
        self.assertTrue(context, "the workflow produced no PAM-to-gene context to attach a locus to")
        editable_feature = str(context[0]["feature_id"])

        tables["agricultural_function_genes.tsv"] = [
            {"category": "chitinase", "contig": "contig_1", "start": 100, "end": 900,
             "strand": "+", "feature_id": editable_feature, "product": "chitinase ChiA",
             "matched_terms": "chitinase", "evidence_level": "annotation-keyword screen"},
            {"category": "siderophore_production", "contig": "contig_1", "start": 5000,
             "end": 5600, "strand": "+", "feature_id": "ABSENT_FROM_SCAN",
             "product": "siderophore biosynthesis protein", "matched_terms": "siderophore",
             "evidence_level": "annotation-keyword screen"},
        ]

        at = AppTest.from_file(str(root / "app" / "streamlit_app.py"), default_timeout=90)
        at.session_state["full_workflow"] = {
            "manifest": manifest, "tables": tables, "result_dir": str(work),
            "bundle": zip_results(work), "source": "panel probe",
            "identity": {"organism": "Probe organism", "strain": "P1"},
            "mobile_reference": "none", "mobile_reference_metadata": {},
        }
        # A measured 0-5 score for one characteristic and a blank cell for
        # another: the bank workbook's own shape, read by the SynCom window.
        at.session_state["syncom_bank"] = {
            "traits": {"B12": {"chitinase": 4, "catalase": None}},
            "functions": {"chitinase": "chitinase", "catalase": "catalase"},
        }
        at = at.run(timeout=90)
        self.assertFalse(at.exception)
        self.assertEqual([error.value for error in at.error], [])

        self.assertIn("Valuable editing targets: what the evidence actually supports",
                      [getattr(exp, "label", "") for exp in at.expander],
                      "the candidate-characteristics panel was not rendered")
        traits = next(
            (frame.value for frame in at.dataframe
             if {"Characteristic", "What the evidence was", trait_detection.SCORE_LABEL}
             <= set(getattr(frame.value, "columns", []))),
            None,
        )
        self.assertIsNotNone(traits, "the ranked characteristics table was not rendered")
        rows = {row["Characteristic"]: row for row in traits.to_dict("records")}

        # A characteristic with real evidence is ranked, and the row says what
        # the evidence was -- the hit, the product and the bench score.
        self.assertEqual(rows["chitinase"]["Rank"], 1)
        self.assertEqual(rows["chitinase"]["Evidence kind"], trait_detection.OBSERVED)
        for fragment in ("chitinase ChiA", "B12 scored 4/5"):
            with self.subTest(fragment=fragment):
                self.assertIn(fragment, rows["chitinase"]["What the evidence was"])
        self.assertFalse(math.isnan(float(rows["chitinase"][trait_detection.SCORE_LABEL])))
        self.assertTrue(str(rows["chitinase"]["Editable"]).startswith("yes"))

        # A hit at a locus the PAM scan did not reach is flagged as an
        # extrapolation and marked not editable at the supported PAMs.
        self.assertEqual(rows["siderophore_production"]["Evidence kind"], trait_detection.HYPOTHESIS)
        self.assertTrue(rows["siderophore_production"]["Extrapolated beyond any assay"])
        self.assertEqual(rows["siderophore_production"]["Editable"], "no")
        self.assertIn("introduced editor", rows["siderophore_production"]["Why"])

        # A characteristic nobody looked for keeps no score at all, and the
        # blank workbook cell is not rendered as a measured zero.
        untested = [row for row in traits.to_dict("records")
                    if row["Evidence kind"] == trait_detection.UNTESTED]
        self.assertTrue(untested, "no untested characteristic was listed")
        for row in untested:
            with self.subTest(characteristic=row["Characteristic"]):
                self.assertTrue(math.isnan(float(row[trait_detection.SCORE_LABEL])),
                                "an untested characteristic was given a score")
                self.assertTrue(str(row["What the evidence was"]).strip())
        self.assertEqual(rows["catalase"]["Evidence kind"], trait_detection.UNTESTED,
                         "a blank 0-5 cell was read as a measurement")

        metrics = {metric.label: metric.value for metric in at.metric}
        self.assertEqual(metrics["Backed by a measurement"], "1")
        self.assertEqual(metrics["Untested"], str(len(untested)))
        self.assertNotIn("probability", trait_detection.SCORE_LABEL.lower())
        self.assertTrue(any("not: a probability" in caption.value for caption in at.caption),
                        "the caption must state that the ranking is not a probability")

    @unittest.skipUnless(_HAS_STREAMLIT, "streamlit is not installed (pip install 'agripam[app]')")
    @unittest.skipUnless(_HAS_SURVEY, "the public-reference survey tables are not in this checkout")
    def test_shared_survey_rows_and_subtype_cells_render_per_isolate(self):
        """The rendered tables, not the helper, are what a reader sees.

        B58 and B59 share one survey row ("B59, B58"), and before the cell was
        split the decision table told the reader their public-reference screen
        was still pending -- two references had been screened and had come back
        with no complete locus. B55's atlas cell listed I-E and I-F once per
        combination they appeared in.
        """
        from streamlit.testing.v1 import AppTest

        app = Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py"
        at = AppTest.from_file(str(app), default_timeout=40).run(timeout=40)
        self.assertFalse(at.exception)

        show = next(widget for widget in at.selectbox if widget.label == "Show strains")
        at = show.select("All native-bank strains").run(timeout=40)
        self.assertFalse(at.exception)

        frames = [element.value for element in at.dataframe]
        decisions = next(frame for frame in frames
                         if "Native-system reference evidence" in getattr(frame, "columns", []))
        rows = decisions.set_index("Bank isolate")
        for isolate in ("B58", "B59"):
            with self.subTest(isolate=isolate):
                self.assertIn(isolate, rows.index)
                evidence = rows.loc[isolate, "Native-system reference evidence"]
                self.assertEqual(evidence, "0/2 complete references",
                                 f"{isolate} shares a survey row with the other isolate and was screened "
                                 f"against two references; the table says {evidence!r}")

        atlas = next(frame for frame in frames
                     if "Positive public-reference evidence" in getattr(frame, "columns", []))
        atlas_rows = atlas.set_index("Bank isolate")
        self.assertIn("B55", atlas_rows.index)
        cell = atlas_rows.loc["B55", "Native system type(s)"]
        named = [entry.split(" (")[0] for entry in cell.split(", ")]
        self.assertEqual(len(named), len(set(named)), f"B55 names a subtype more than once: {cell}")
        self.assertEqual(named[0], "Type I-F", f"the best-supported subtype should lead: {cell}")
        self.assertIn("(1/5)", cell, "a subtype seen in one genome of five should say so")


if __name__ == "__main__":
    unittest.main()

