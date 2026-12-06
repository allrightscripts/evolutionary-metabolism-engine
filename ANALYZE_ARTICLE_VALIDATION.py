"""Reanalyse existing article validation runs WITHOUT solving any PDE.

Set INPUT_RESULTS_DIR to any folder laid out as
  <experiment case>/K16_seed2718_h0.08_t100/segments/...
The generated CSVs and plots are independent of the simulation runner.
"""
from pathlib import Path
from eme.article_validation_analysis import analyze_validation_tree

# ========================== USER SETTINGS ==========================
INPUT_RESULTS_DIR = Path(__file__).resolve().parent/'results/article_validation'
OUTPUT_SUMMARY_DIR = Path(__file__).resolve().parent/'results/article_validation_summary'
EXPECTED_T_END = 100.0
# ================================================================


def analyze(input_dir=INPUT_RESULTS_DIR, output_dir=OUTPUT_SUMMARY_DIR,expected_t_end=EXPECTED_T_END):
    return analyze_validation_tree(Path(input_dir),Path(output_dir),float(expected_t_end))


if __name__=='__main__':
    analyze()
