"""Runs every check, prints the results, and writes them to output.txt. Takes about half a minute.

    python run_all.py              checks only
    python run_all.py --figures    checks and figures (needs LaTeX)
"""
import pathlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
CHECKS = ["two_vectors", "asymmetry", "exact_solutions", "extreme_horizons", "flux_bound", "flux_bound_sharp", "flux_bound_smooth", "field_strength", "stability_needed", "spin_shares",
          "equality_family_exact", "equality_family_stability", "equality_family_closed_form", "outside_unit_circle", "initial_data", "horizons_without_charge", "largest_asymmetry"]
if "--figures" in sys.argv:
    CHECKS += ["make_figure_1", "make_figure_s1"]


def run(name):
    r = subprocess.run([sys.executable, name + ".py"], cwd=HERE, capture_output=True, text=True)
    return name, r.returncode, r.stdout + r.stderr


with ThreadPoolExecutor(4) as pool:
    results = list(pool.map(run, CHECKS))
text = "\n".join("== %s.py\n%s" % (n, out) for n, _, out in results)
(HERE / "output.txt").write_text(text)
print(text)
failed = [n for n, code, _ in results if code]
print("failed:", failed if failed else "none")
sys.exit(bool(failed))
