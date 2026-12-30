import importlib.util
import io
import shutil
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

import pandas as pd
from streamlit.testing.v1 import AppTest


PAGE = Path(__file__).resolve().parents[1] / "content/rcode/7_enrichplot.py"
spec = importlib.util.spec_from_file_location("enrichment_barplot_page", PAGE)
page = importlib.util.module_from_spec(spec)
spec.loader.exec_module(page)


class EnrichmentBarplotTest(unittest.TestCase):
    def test_selects_top_terms_by_adjusted_p_value(self):
        results = pd.DataFrame({
            "Description": [f"Pathway {number}" for number in range(12)] + ["Missing"],
            "p.adjust": [number / 100 for number in range(12, 0, -1)] + [None],
        })

        figure, available_count = page.enrichment_barplot(results, 10)

        self.assertEqual(available_count, 12)
        self.assertEqual(len(figure.data[0].x), 10)
        self.assertEqual(figure.layout.yaxis.ticktext[0], "Pathway 11")
        self.assertNotIn("Missing", figure.layout.yaxis.ticktext)
        self.assertEqual(figure.layout.paper_bgcolor, "white")
        svg = page.enrichment_barplot_svg(figure)
        self.assertIn(b"<svg", svg)
        self.assertIn(b"#ffffff", svg)
        colored, _ = page.enrichment_barplot(results, 3, "#B54D6A")
        self.assertEqual(colored.data[0].marker.color, "#B54D6A")
        self.assertIn(b"#b54d6a", page.enrichment_barplot_svg(colored))
        self.assertEqual(page.enrichment_barplot(results.iloc[[-1]], 10), (None, 0))

    def test_result_slider_and_zip_include_interactive_plot(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            workspace = Path(temp_dir)
            deg_dir = workspace / "csv-files/output/wald_A_B/deg"
            result_dir = deg_dir / "FC2/BP"
            result_dir.mkdir(parents=True)
            (deg_dir / "combo_names.csv").write_text("combo\nFC2\n", encoding="utf-8")
            pd.DataFrame({
                "Description": [f"Pathway {number}" for number in range(25)],
                "p.adjust": [(number + 1) / 100 for number in range(25)],
            }).to_csv(result_dir / "wald_A_B_FC2_GO_BP_result.csv", index=False)

            runner = AppTest.from_string(
                "import importlib.util\n"
                f"spec = importlib.util.spec_from_file_location('enrichment_page', {str(PAGE)!r})\n"
                "module = importlib.util.module_from_spec(spec)\n"
                "spec.loader.exec_module(module)\n"
                "module.render_enrichplot({})\n",
                default_timeout=15,
            )
            runner.session_state["workspace_analysis"] = str(workspace)
            runner.session_state["pathway_enrichment_method"] = "wald_A_B"

            archived = []
            original_make_archive = shutil.make_archive

            def capture_archive(*args, **kwargs):
                path = original_make_archive(*args, **kwargs)
                archived.append(Path(path).read_bytes())
                return path

            with patch.object(shutil, "make_archive", side_effect=capture_archive):
                runner.run()
                self.assertFalse(runner.exception)
                self.assertEqual(len(runner.get("plotly_chart")), 1)
                self.assertEqual(runner.slider[0].max, 20)
                runner.slider[0].set_value(2).run()
                self.assertFalse(runner.exception)
                runner.color_picker[0].set_value("#B54D6A").run()
                self.assertFalse(runner.exception)

            self.assertEqual(runner.slider[0].value, 2)
            self.assertEqual(len(runner.get("download_button")), 2)
            with zipfile.ZipFile(io.BytesIO(archived[-1])) as archive:
                svg_name = "FC2/BP/wald_A_B_FC2_GO_BP_top2_barplot.svg"
                self.assertIn(svg_name, archive.namelist())
                self.assertFalse(any(name.endswith(".html") for name in archive.namelist()))
                self.assertIn(b"<svg", archive.read(svg_name))
                self.assertIn(b"#b54d6a", archive.read(svg_name))


if __name__ == "__main__":
    unittest.main()
