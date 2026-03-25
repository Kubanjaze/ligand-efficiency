# ligand-efficiency

**Phase 18 — Docking Score vs Ligand Efficiency Analysis**
Track 1 — Cheminformatics Core

Computes four ligand efficiency metrics from SMILES + pIC50, correlates them with
synthetic docking scores, and produces a bubble scatter and 2×2 efficiency bar chart.

## Efficiency metrics

| Metric | Formula | Unit | Quality threshold |
|---|---|---|---|
| **LE** | `(pIC50 × 1.37) / HAC` | kcal/mol/atom | > 0.3 = lead quality |
| **LLE** | `pIC50 − LogP` | unitless | > 5 = good lipophilic selectivity |
| **BEI** | `(pIC50 / MW) × 1000` | per kDa | — |
| **SEI** | `(pIC50 / TPSA) × 100` | per unit TPSA | NaN if TPSA = 0 |

- LE normalization factor 1.37 = RT at 298 K in kcal/mol units
- HAC = heavy atom count from RDKit (`mol.GetNumHeavyAtoms()`)

## SMILES disclaimer

> **The SMILES in `data/kras_g12c_inhibitors.csv` are representative demo structures,
> NOT authoritative structures for the real drugs.** They are chosen to give
> realistic HAC (~20–30 heavy atoms) for LE computation. For authoritative structures,
> use ChEMBL or PubChem with the real InChIKeys.

## Docking score disclaimer

> Docking scores are synthetic values in the AutoDock Vina range (−6 to −12 kcal/mol).
> No actual docking was performed. They are designed to be negatively correlated with
> pIC50 to illustrate the expected trend.

## Pearson r caveat

> With N=4 compounds, the Pearson r between docking score and pIC50 is **not
> statistically meaningful**. This is annotated on the scatter plot and printed
> to stdout. A meaningful correlation requires ≥20–30 compounds minimum.

## Quickstart

```bash
python -m venv .venv
.venv\Scripts\pip install -r requirements.txt

PYTHONUTF8=1 .venv\Scripts\python main.py --input data/kras_g12c_inhibitors.csv
```

On Windows PowerShell:

```powershell
$env:PYTHONUTF8=1
.venv\Scripts\python main.py --input data/kras_g12c_inhibitors.csv
```

## CLI flags

| Flag | Default | Description |
|---|---|---|
| `--input` | required | CSV with compound_name, smiles, pic50, docking_score |
| `--output-dir` | output | Output directory |

## Outputs

| File | Description |
|---|---|
| `output/ligand_efficiency.csv` | All descriptors + LE/LLE/BEI/SEI per compound |
| `output/le_scatter.png` | Docking score vs pIC50 bubble plot (size = LE) |
| `output/efficiency_bar.png` | 2×2 bar chart of all four metrics, sorted by LE |

## Notes

- **Import ordering**: Windows UTF-8 fix before all imports; `matplotlib.use("Agg")`
  before `import matplotlib.pyplot`; `RDLogger.DisableLog("rdApp.*")` for RDKit C++ output
- **Pearson r**: computed via `np.corrcoef` (no scipy dependency)
- **RDKit install**: `conda install -c conda-forge rdkit` recommended; `pip install rdkit` works on most systems
