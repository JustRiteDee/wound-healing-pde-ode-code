# Hybrid PDE-ODE model of diabetic wound healing under topical *Chromolaena odorata* extract

Code and data accompanying the manuscript

> Daramola D., Ephraim E. D., Ogedegbe P. O., Adebayo K. O., Oladipo G. O., Adoghe O. B., Jimoh S. A., Sojobi J. W., Abodunrin O. D., Oyejide A. J.
> *A Hybrid Partial Differential Equation-Ordinary Differential Equation (PDE-ODE) Model of Diabetic Wound Healing under Topical Chromolaena odorata Extract.* Submitted to *Mathematical Biosciences* (Elsevier), 2026.

A single command recomputes every number, table and figure in the manuscript from the group-mean data in `data/`.

## Quick start

Python 3.10 or later (tested with 3.12 and 3.13) on Windows, macOS or Linux.

### Plain Python (any terminal)

```bash
python -m venv .venv
# Windows:  .venv\Scripts\activate      macOS/Linux:  source .venv/bin/activate
python -m pip install -e ".[dev]"     # installs the woundmodel package and its dependencies
python scripts/run_all.py             # full run, about 30-60 s (400 bootstrap resamples)
python scripts/run_all.py --quick     # 100 bootstrap resamples (a few interval bounds differ slightly)
python -m pytest                      # regression tests
```

Without installing the package, `python -m pip install -r requirements.txt` followed by the same commands also works: the scripts and tests add `src/` to the import path themselves.

With conda: `conda env create -f environment.yml`, then `conda activate woundmodel`.

### VS Code

1. Open the `wound-healing-pde-ode` folder (File > Open Folder) and accept the recommended extensions (Python, Pylance, Jupyter).
2. Terminal > Run Task > **Set up environment (.venv + install)**, then select the `.venv` interpreter when prompted (or Ctrl+Shift+P > Python: Select Interpreter).
3. Run and Debug panel: **Reproduce all results (full, B = 400)**, **(quick, B = 100)** or **Run regression tests**. Ctrl+Shift+B runs the full reproduction; the Testing panel discovers the pytest tests.
4. `notebooks/quickstart.ipynb` calibrates the model and plots the fitted closure and the dose-response interactively (choose the `.venv` kernel).

Import paths for `src/` and `scripts/` are set in `.vscode/settings.json`, so Pylance resolves `woundmodel` without warnings.

## Repository layout

| Path | Content |
|---|---|
| `data/table1_wound_qpcr.csv` | Group means: percentage wound-area reduction (days 0-28) and day-28 relative mRNA expression of COL5A1, CTGF and FAP (manuscript Table 1) |
| `src/woundmodel/data.py` | Data loading; groups, observation days, relative doses |
| `src/woundmodel/model.py` | Model equations: exposure (Eqs 3-4), gene module (Eq. 5), area law and its closed form (Eqs 6-7) |
| `src/woundmodel/calibration.py` | Three-stage calibration (Section 5.1); predictions; information criteria |
| `src/woundmodel/selection.py` | Six closure laws, AICc/BIC, leave-one-group-out cross-validation (Table 4) |
| `src/woundmodel/uncertainty.py` | Residual bootstrap and profile likelihood (Table 5, Fig. 6) |
| `src/woundmodel/fisher.py` | 1-D Fisher-KPP repopulation (Eq. 1), motility calibration (Section 6.5, Fig. 7) |
| `src/woundmodel/fisher2d.py` | 2-D check of the repopulation model (Supplementary Fig. S11) |
| `src/woundmodel/conc.py` | Bioactive field (Eq. 2), steady state (Eq. 10), critical widths (Eq. 11, Table 6) |
| `src/woundmodel/gsa.py` | Latin-hypercube global sensitivity analysis with PRCC (Fig. 8) |
| `src/woundmodel/local_mc.py` | Local sensitivity indices and Monte Carlo propagation (Supplementary Fig. S12) |
| `src/woundmodel/figures.py` | Figures 1-10 and Supplementary Figs S9-S12 |
| `scripts/run_all.py` | Runs everything and writes all outputs |
| `scripts/reported.py` | Values reported in the manuscript, used to build `results/reproduction_report.md` |
| `tests/` | Regression tests (pytest) |
| `notebooks/quickstart.ipynb` | Interactive walkthrough of calibration and dose-response |
| `pyproject.toml`, `environment.yml` | pip and conda environment definitions |
| `.vscode/` | VS Code settings, launch (Run and Debug) configurations and tasks |

## Data provenance

The group means come from the in vivo study described in P. O. Ogedegbe, *Synthesis and characterization of freeze-dried Chromolaena odorata (Awolowo weed) scaffold for wound healing*, B.Eng. project, Department of Biomedical Engineering, Bells University of Technology, Ota, Nigeria (2025). Animal procedures followed the guidelines of the Centre for Research and Development, Federal University of Technology, Akure (FUTA/SLS/2024/112). Section 3.8.1 of the source describes the extract as applied topically once daily; the authors confirm that no scaffold or dressing matrix was used in the in vivo experiment analysed here, although other parts of the source report describe scaffold fabrication and characterisation. Five groups: NBDT (non-diabetic), DBT (diabetic, untreated), DBT1000COL and DBT2000COL (topical extract at 1000 and 2000 mg kg⁻¹ per daily application), DBT100GLYB (oral glibenclamide, 100 mg kg⁻¹). Only group means are available; the qPCR chart carried uniform ±5% error bars that are not measured dispersions. Expression is normalised to NBDT in the code.

## Model summary

* Exposure: `c_hat(t) = d`, with `d = D / (1000 mg/kg)` (quasi-constant under daily application).
* Gene module: `dσ_i/dt = λ_g (σ_i* − σ_i) + η_i ĉ/(κ + ĉ)`, solved exactly; λ_g = 1 day⁻¹ (profiled).
* Area module: `da/dt = −k(t) a^α`, `k = k0 + Σ b_i σ_i`, closed-form solution with trapezoidal integral of k.
* DBT100GLYB set-points are shifted so that trajectories reach the measured day-28 expression; its area data are held out of calibration.
* Fisher-KPP repopulation and wound-area reduction are parallel outputs of the gene module; they are compared, not coupled.

## Reproduction status

`results/reproduction_report.md` compares 94 numbers reported in the submitted manuscript and its Supplementary Material with the output of this code; all are reproduced within rounding. They include Tables 3-6, Supplementary Tables S5-S6, the calibrated closure law (b_CTGF = 0.114 day⁻¹, α = 2.30), the held-out DBT100GLYB RMSE (0.032), the dose-response, the bootstrap (400 resamples, seed 2026) and profile-likelihood intervals, the λ_g profile, the Fisher-KPP calibration and repopulation, the 2-D check, the bioactive-field results, the PRCC values and the local and Monte Carlo sensitivities (Fig. S12). Bootstrap and Monte Carlo intervals depend on the random seed; another seed changes the last digit of some bounds.

Figures 2, 4, 5 and 7 of the article were produced with the authors' original scripts and are reproduced here as `figures/fig02`-`fig07`; all other article figures and Supplementary Figs S9-S12 are the outputs of this code. Supplementary Figs S1-S8 are experimental images and data plots from the source study and are not generated here.

## Licence

Code: MIT licence (see `LICENSE`). Data: CC BY 4.0. The authors may change either licence before deposit.

## Citation

See `CITATION.cff`. Please cite the article and this repository.
