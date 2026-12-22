# Limit on the spin and charge of black holes in anti-de Sitter space

A black hole of a given size cannot spin arbitrarily fast or carry an arbitrarily large charge. This repository contains a
Letter that proves this limit for stable axisymmetric horizons of spherical topology and for any cosmological constant, its
Supplemental Material, and the programs that check the formulas.

For a horizon with area A, angular momentum J, charge Q, and polar asymmetry P of the electromagnetic field, the result is

$$
\Bigl(\frac{8\pi J}{A}\Bigr)^2+(4P)^2+\Bigl(\frac{4\pi Q^2}{A}+\frac{\Lambda A}{12\pi}\Bigr)^2\le\Bigl(1-\frac{\Lambda A}{6\pi}\Bigr)^2 .
$$

The Letter also bounds the electric and magnetic fields normal to an uncharged horizon.

**Web page:** https://neovand.github.io/black-hole-spin-limit/

## Contents

| | |
|---|---|
| `paper/letter.tex` | the Letter, with the proof |
| `paper/supplement.tex` | the Supplemental Material |
| `code/` | the checks and the programs that draw the figures |
| `code/output.txt` | the output of all checks |
| `site/` | the web page; `make_cloud.mjs` computes the horizons in its picture, `check_cloud.mjs` checks them, `formulas.py` typesets the formulas, `build.py` assembles `index.html`; `field.js` has the formulas of the black hole in a magnetic field, `check_field.mjs` checks them against known results, `hole.js` draws it |

## Run the checks

Python 3.11 or later.

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python code/run_all.py
```

With `--figures` the figures are drawn again, which needs a LaTeX installation.

| Result | Program |
|---|---|
| The norms and the scalar product of the two vectors on random horizons, with an eigenfunction that depends on the angle | `two_vectors.py`, `asymmetry.py` |
| The definition of the angular momentum and the inequality on exact Kerr-Newman-(anti-)de Sitter horizons | `exact_solutions.py` |
| The bound on the flux; every polar cap, charged horizons, and how it is approached | `flux_bound.py`, `flux_bound_sharp.py`, `flux_bound_smooth.py` |
| The normal fields on the whole horizon, and why the horizon must be stable | `field_strength.py`, `stability_needed.py` |
| The two parts of the angular momentum | `spin_shares.py` |
| The extreme black holes (symbolic) | `extreme_horizons.py` |
| The horizons with polar asymmetry that reach the limit | `equality_family_exact.py`, `equality_family_closed_form.py`, `equality_family_stability.py`, `outside_unit_circle.py`, `fam.py` |
| The initial data | `initial_data.py` |
| The horizons without charge and spin, and the largest asymmetry | `horizons_without_charge.py`, `largest_asymmetry.py` |
| Figures 1 and S1 | `make_figure_1.py`, `make_figure_s1.py` |

## Build the paper

```bash
./build.sh
```

`./build.sh review` also makes `review/review.pdf`, one file with the Letter and the supplement in large type with line numbers.

## License

The programs and the source of the web page are available under the MIT license. The license does not cover the paper: the
Letter, the Supplemental Material, and their figures, © 2026 Mostafa Mohsenvand, all rights reserved. The typeface of the web
page has [its own license](site/fonts/OFL.txt), and so do [the icons](site/icons/LICENSE.md), which are from Hugeicons. See [LICENSE](LICENSE).
