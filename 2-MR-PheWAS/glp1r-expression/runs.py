"""Folders of the MR-PheWAS runs, for the figure scripts. The run ids are those of functions.R."""
import os
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIGURES = HERE.parents[1] / "3-output" / "glp1r-expression" / "figures"
OUTPUT = Path(os.environ.get("ARDMR_CACHE_DIR", r"C:\Users\Robert\Downloads\ardmr")) / "output"

_ids = re.search(r"run_ids <- c\((.*?)\)", (HERE / "functions.R").read_text(encoding="utf-8")).group(1)
RUN_IDS = dict(re.findall(r'(\w+) = "(\w+)"', _ids))
_EXPOSURES = {"expression": "glp1r-expression", "t2d": "0_revision_results/glp1r-t2d-path", "bmi": "0_revision_results/glp1r-bmi-path"}


def run_folder(group, exposure="expression"):
    """group: both, female or male; exposure: expression, t2d or bmi"""
    return OUTPUT / _EXPOSURES[exposure] / group / "EUR" / RUN_IDS[exposure]
