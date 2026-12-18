"""Make elmech_params_T1a_examples.mat from T1a-examples-parameters.json.

The book's worked examples use this frozen parameter set. MATLAB loads the
file as elmech_params_T1a.mat: load(filename) gives the structures p and p_doc.
Run with: python3 make_examples.py (it needs SciPy).
"""

import json
from pathlib import Path

from scipy.io import savemat

here = Path(__file__).resolve().parent
data = json.loads((here / "T1a-examples-parameters.json").read_text(encoding="utf-8"))
# MATLAB field names can't contain "-".
doc = {key.replace("-", "_"): text for key, text in data["p_doc"].items()}
savemat(here / "elmech_params_T1a_examples.mat", {"p": data["p"], "p_doc": doc}, format="5")
