"""Regression tests for diagnostic edge cases added after audit review."""
import math, os, sys, unittest
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,os.path.join(ROOT,"scripts"))
from analyze import gate
from plot import svg_line_chart
class DiagnosticsTest(unittest.TestCase):
    def test_margin_scales_with_se(self):
        a=gate(100,.5,.5,se=.5,estimate=2)
        b=gate(100,.5,.5,se=.25,estimate=2)
        self.assertEqual(a["sensitivity_flip_margin_se"],4)
        self.assertEqual(b["sensitivity_flip_margin_se"],8)
    def test_margin_undefined_without_se(self):
        out=gate(100,.5,.5,se=float("nan"),estimate=2)
        self.assertTrue(math.isnan(out["sensitivity_flip_margin_se"]))
        self.assertEqual(out["status"],"FRAGILE_UNDER_ASSUMPTIONS")
    def test_zero_estimate_zero_se_margin_nan(self):
        out=gate(100,.5,.5,se=0,estimate=0)
        self.assertTrue(math.isnan(out["sensitivity_flip_margin_se"]))
    def test_figure_annotations_and_gridlines(self):
        svg=svg_line_chart([(0,0),(1,1)],"T","x","y",annotations=[(1,1,"peak",-20,-10)])
        self.assertIn("peak",svg); self.assertIn("#dddddd",svg); self.assertIn("<circle",svg)
if __name__=="__main__": unittest.main()
