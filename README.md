# Soil-enzyme spectroscopy (RRSEL) — analysis code

R and Python code for the analytical workflow (Sections 2.3–2.9) of the manuscript
(Computers and Electronics in Agriculture; paper DOI to be added on acceptance).
This archive contains code only; the data files are available from the
corresponding author on reasonable request.

## Contents
- `Code/BG_analysis.R`, `Code/ACP_analysis.R`, `Code/ARS_analysis.R` — full pipeline per enzyme (models M1–M5): preprocessing, Kennard–Stone split, LOOCV model selection, RRSEL meta-learner trained on out-of-fold LOOCV predictions; writes predictions and ridge coefficients to `Results/`.
- `Code/RF_benchmark.py` — random-forest benchmark (Section 2.6.2; separate split of the 92 common samples, seed 125).
- `Code/compute_validation_statistics.R` — validation metrics with bootstrap 95% CIs and Friedman/Holm tests (Tables 3–5).
- `Code/sensitivity/*_nested_LV_sensitivity.R` — Supplementary Table S3 (latent variables re-selected inside each LOOCV fold).
- `Code/sensitivity/*_fully_nested_selection.R` — Supplementary Table S4 (preprocessing pipeline and latent variables re-selected inside each fold).

## Requirements
R ≥ 4.3 with `zoo`, `clusterSim`, `prospectr`, `pls`, `caret`, `glmnet`, `ggplot2`, `dplyr` (verified with R 4.5.1).
Python ≥ 3.10 with `numpy`, `pandas`, `scipy`, `scikit-learn` (verified with scikit-learn 1.9).

## Input data (not included)
Create `Data/` in the archive root with: `vis-NIR_enzyme.csv` and `MIR_Enzyme.csv` (spectra and enzyme activities of the 92 samples common to BG, ACP and ARS) and `vis-NIR_enzyme_with_QB.csv` and `MIR_Enzyme_with_QB.csv` (the 111-sample versions used for BG). Activities are in µg PNP g⁻¹ dry soil h⁻¹.

## How to run (from the archive root)
```
Rscript Code/BG_analysis.R            # likewise ACP_analysis.R, ARS_analysis.R (~30–60 min each)
python Code/RF_benchmark.py --vis Data/vis-NIR_enzyme.csv --mir Data/MIR_Enzyme.csv --enzyme BG
Rscript Code/compute_validation_statistics.R CORRECTED
ENZ=ACP Rscript Code/sensitivity/ACP_nested_LV_sensitivity.R
ENZ=ACP NCORES=2 Rscript Code/sensitivity/ACP_fully_nested_selection.R    # ~1–2 h per enzyme
```

## Citation
Please cite the paper and this archive's DOI.
