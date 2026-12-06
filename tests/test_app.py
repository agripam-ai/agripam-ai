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
        source = next(widget for widget in at.selectbox if widget.label == "Genome source")
        source.select("Built-in demonstration").run()
        submit = next(widget for widget in at.button if widget.label == "Analyze genome")
        submit.click().run(timeout=20)
        self.assertFalse(at.exception)
        metrics = {metric.label: metric.value for metric in at.metric}
        self.assertEqual(metrics["TTC candidates"], "1")


if __name__ == "__main__":
    unittest.main()
