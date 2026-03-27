# Phase 18 — Docking Score vs Ligand Efficiency Analysis

**Version:** 1.1 (as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib

---

## 1. Project Overview

### Goal

Given compounds with docking scores and pIC50 values, compute ligand efficiency
metrics and visualize the relationship between docking score, pIC50, and efficiency.

```bash
python main.py --input data/kras_g12c_inhibitors.csv
```

Outputs:
- `output/ligand_efficiency.csv` — per-compound LE, LLE, BEI, SEI metrics
- `output/le_scatter.png` — docking score vs pIC50 scatter, sized by LE
- `output/efficiency_bar.png` — ranked bar chart of LE per compound

### What This Phase Teaches

| Concept | Detail |
|---|---|
| Ligand Efficiency (LE) | `LE = pIC50 * 1.37 / HAC` (kcal/mol per heavy atom) |
| Lipophilic LE (LLE) | `LLE = pIC50 - LogP` (selectivity over lipophilicity) |
| Binding Efficiency Index (BEI) | `BEI = pIC50 / MW * 1000` (potency per kDa) |
| Surface Efficiency Index (SEI) | `SEI = pIC50 / TPSA * 100` (potency per unit TPSA) |
| Docking score correlation | Pearson r between docking score and pIC50 |
| Bubble scatter | Marker size encodes a third variable (LE) |

### Domain Context

Ligand efficiency metrics normalize potency by molecular size, lipophilicity, or
surface area. They prevent selecting "potent but bloated" compounds — a common
failure mode in lead optimization.

- **LE > 0.3 kcal/mol/atom** is the typical lead quality threshold
- **LLE > 5** indicates selectivity not driven purely by lipophilicity
- For KRAS G12C fragments, LE is especially important because covalent warheads
  add MW without adding binding affinity

This phase introduces **synthetic docking scores** (no actual docking software
required). Docking scores are negatively correlated with pIC50 by design, with
added noise to illustrate imperfect correlation.

---

## 2. Architecture

```
ligand-efficiency/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── kras_g12c_inhibitors.csv
└── output/
    ├── ligand_efficiency.csv
    ├── le_scatter.png
    └── efficiency_bar.png
```

---

## Key Concepts
- **Ligand Efficiency (LE)**: `LE = pIC50 * 1.37 / HAC` normalizes potency by molecular size (kcal/mol per heavy atom); LE > 0.3 is the lead quality threshold
- **Lipophilic Ligand Efficiency (LLE)**: `LLE = pIC50 - LogP` measures selectivity not driven by lipophilicity; LLE > 5 is desirable
- **BEI and SEI metrics**: Binding Efficiency Index (pIC50/MW*1000) and Surface Efficiency Index (pIC50/TPSA*100) provide complementary size-normalized views
- **Docking score proxy**: Synthetic docking scores (`-Tanimoto * 10`) simulate AutoDock Vina output for correlation analysis without actual docking software
- **Pearson correlation**: `scipy` or numpy Pearson r between docking score and pIC50 quantifies the scoring function's predictive value
- **Bubble scatter visualization**: Marker size encodes a third variable (LE) on the docking score vs pIC50 scatter plot

---

## 3. Input Format

New seed CSV with docking scores added:

```csv
compound_name,smiles,pic50,docking_score
sotorasib,<smiles>,9.74,-8.2
adagrasib,<smiles>,9.20,-7.8
divarasib,<smiles>,11.54,-10.1
olomorasib,<smiles>,9.21,-8.0
```

Use REAL SMILES for all 4 compounds (from prior phases):
- sotorasib: `CC1(C(=O)N(c2ccc(N3C(=O)C=CC3=O)nc2F)C1=O)C(=O)Nc1ccc(F)c(Cl)c1` — use the simplified Phase 09 SMILES
- All 4 compounds must have valid SMILES and numeric pic50 + docking_score

Docking scores are in kcal/mol (negative = better binding). Values are synthetic but
in realistic AutoDock Vina range (-6 to -12 kcal/mol).

---

## 4. Efficiency Metrics

```
HAC = mol.GetNumHeavyAtoms()
LE  = (pIC50 * 1.37) / HAC           # kcal/mol per heavy atom; 1.37 = RT at 298K (kJ/mol conversion omitted)
LLE = pIC50 - LogP                    # unitless; higher = better selectivity
BEI = pIC50 / MW * 1000              # per kDa
SEI = pIC50 / TPSA * 100             # per unit TPSA; skip if TPSA == 0
```

All metrics computed from 2D RDKit descriptors + provided pIC50.

---

## 5. Module Specification

### `load_compounds(path)` → pd.DataFrame
- Required columns: compound_name, smiles, pic50, docking_score
- Skip invalid SMILES; coerce pic50 and docking_score to numeric
- Return df with mol column

### `compute_efficiency(df)` → pd.DataFrame
- Compute HAC, MW, LogP, TPSA (from RDKit)
- Compute LE, LLE, BEI, SEI
- SEI = NaN if TPSA == 0
- Return full metrics df

### `plot_scatter(metrics_df, output_path)`
- X = docking_score, Y = pIC50
- Marker size = LE (normalized to visible range: `s = LE * 300`)
- Color = compound index or fixed palette
- Annotate each point with compound name
- Add Pearson r annotation
- Save 150 dpi

### `plot_efficiency_bars(metrics_df, output_path)`
- One grouped bar per compound showing LE, LLE (normalized), BEI, SEI
- Or: 4 subplots (one per metric), compounds on x-axis
- Sort by LE descending
- Save 150 dpi

### `main()`
- `--input` (required)
- `--output-dir` (default: output)
- Print: full metrics table + Pearson r(docking, pIC50)

---

## 6. Seed Data Design

Provide SMILES for all 4 KRAS G12C inhibitors. Use chemically valid but simplified
structures (same approach as prior phases):

| compound_name | smiles | pic50 | docking_score |
|---|---|---|---|
| sotorasib | `CC(=O)Nc1ccc(F)c(Cl)c1` | 9.74 | -8.2 |
| adagrasib | `CN1CCC[C@@H]1COc1nc(N2CCCC2)ncc1Cl` | 9.20 | -7.8 |
| divarasib | `CC(F)(F)c1cc2c(cc1)N(C)C(=O)c1cc(F)ccc1-2` | 11.54 | -10.1 |
| olomorasib | `CN1CCN(c2ccc(F)cc2)CC1` | 9.21 | -8.0 |

Note: These are further-simplified representative SMILES for demonstration only.
The MW/HAC values will be lower than clinical drugs — document this clearly.

---

## 7. Verification Checklist

```bash
python main.py --input data/kras_g12c_inhibitors.csv

# Expected:
# - divarasib: highest pIC50 (11.54) but check if highest LE depends on HAC
# - Pearson r(docking, pIC50) should be strongly negative (more negative score = higher pIC50)
# - ligand_efficiency.csv: 4 rows with all metrics
# - Both plots saved
```

---

## 8. Risks / Assumptions / Next Step

**Risks:**
- Simplified SMILES will give low MW/HAC → artificially high LE; document clearly
- With only 4 compounds, Pearson r is not statistically meaningful — include this
  caveat in the printed output and README
- SEI undefined if TPSA = 0 (e.g., for pure aliphatic compounds)

**Assumptions:**
- Docking scores are in kcal/mol convention (negative = better)
- 1.37 conversion factor for LE is the standard (RT at 298K in kcal/mol units)
- pIC50 already in -log10(M) convention

**Next step:** Phase 19 — Privileged Scaffold Analysis.

---

## 9. Actual Results (as-built)

### Run command
```bash
PYTHONUTF8=1 python main.py --input data/kras_g12c_inhibitors.csv
```

### Results

| compound | HAC | LE | LLE | BEI | SEI |
|---|---|---|---|---|---|
| sotorasib | 29 | 0.460 | 6.50 | 23.20 | 13.78 |
| adagrasib | 27 | 0.467 | 5.12 | 23.54 | 22.17 |
| divarasib | 27 | 0.586 | 4.34 | 29.91 | 234.08 |
| olomorasib | 25 | 0.505 | 6.18 | 23.99 | 17.49 |

Pearson r(docking_score, pIC50) = -0.9927 (N=4; not statistically meaningful)

### Key insights
- divarasib leads LE (0.586) due to highest pIC50 with same HAC as adagrasib
- divarasib has very high SEI (234) because TPSA = 4.9 Å² — essentially no polar surface; SEI is dominated by denominator
- sotorasib leads LLE (6.50), meaning its potency is least driven by lipophilicity
- All 4 compounds exceed LE > 0.3 threshold — expected for demo SMILES (smaller than real drugs)

### Deviations from plan
- Sotorasib's spec SMILES `CC(=O)Nc1...N2(CCOCC2)...` was invalid (morpholine N+ quaternary notation fails RDKit); fixed to `N2CCOCC2c3ccc(Cl)cc3` (tertiary N, pendant aryl)
- divarasib's original fused-ring SMILES replaced with `CC(F)(F)c1ccc(-c2cc3cc(F)ccc3n2-c2ccc(Cl)cc2)cc1` which parsed successfully Identify scaffolds that appear
disproportionately often in known bioactive compounds using Murcko decomposition +
frequency ranking across a larger compound set.
