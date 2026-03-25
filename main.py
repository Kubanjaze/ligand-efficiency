import sys

if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import matplotlib
matplotlib.use("Agg")

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")


# ---------------------------------------------------------------------------
# 1. Data loading
# ---------------------------------------------------------------------------

def load_compounds(path: str) -> "pd.DataFrame":
    """
    Required columns: compound_name, smiles, pic50, docking_score.
    Skips rows with invalid/empty SMILES or non-numeric pic50/docking_score.
    Returns df with columns: compound_name, smiles, pic50, docking_score, mol.
    """
    df = pd.read_csv(path)

    for col in ("compound_name", "smiles", "pic50", "docking_score"):
        if col not in df.columns:
            print(f"ERROR: CSV missing required column: {col}")
            sys.exit(1)

    n_total = len(df)
    df["pic50"]        = pd.to_numeric(df["pic50"],        errors="coerce")
    df["docking_score"] = pd.to_numeric(df["docking_score"], errors="coerce")
    missing_numeric = (df["pic50"].isna() | df["docking_score"].isna()).sum()

    def _parse(row):
        smi = str(row["smiles"]) if pd.notna(row["smiles"]) else ""
        return Chem.MolFromSmiles(smi.strip()) if smi.strip() else None

    df["mol"] = df.apply(_parse, axis=1)
    invalid_smiles = df["mol"].isna().sum()

    for _, row in df[df["mol"].isna()].iterrows():
        reason = ("empty/blank SMILES"
                  if (pd.isna(row["smiles"]) or not str(row["smiles"]).strip())
                  else "invalid SMILES")
        print(f"  [SKIP] '{row['compound_name']}': {reason}")

    df = df[df["mol"].notna() & df["pic50"].notna() & df["docking_score"].notna()].reset_index(drop=True)
    print(
        f"Loaded {n_total} rows — {len(df)} valid, "
        f"{invalid_smiles} invalid/blank SMILES, "
        f"{missing_numeric} missing numeric values."
    )
    return df[["compound_name", "smiles", "pic50", "docking_score", "mol"]]


# ---------------------------------------------------------------------------
# 2. Efficiency metrics
# ---------------------------------------------------------------------------

def compute_efficiency(df: "pd.DataFrame") -> "pd.DataFrame":
    """
    Compute HAC, MW, LogP, TPSA and derived efficiency metrics:
      LE  = (pic50 * 1.37) / HAC
      LLE = pic50 - LogP
      BEI = (pic50 / MW) * 1000
      SEI = (pic50 / TPSA) * 100  (NaN if TPSA == 0)
    """
    rows = []
    for _, row in df.iterrows():
        mol  = row["mol"]
        hac  = mol.GetNumHeavyAtoms()
        mw   = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        tpsa = Descriptors.TPSA(mol)

        pic50 = float(row["pic50"])
        le    = (pic50 * 1.37) / hac if hac > 0 else float("nan")
        lle   = pic50 - logp
        bei   = (pic50 / mw) * 1000 if mw > 0 else float("nan")
        sei   = (pic50 / tpsa) * 100 if tpsa > 0 else float("nan")

        rows.append({
            "compound_name": row["compound_name"],
            "smiles":        row["smiles"],
            "pic50":         round(pic50, 3),
            "docking_score": round(float(row["docking_score"]), 2),
            "hac":           int(hac),
            "mw":            round(mw, 1),
            "logp":          round(logp, 2),
            "tpsa":          round(tpsa, 1),
            "le":            round(le, 3) if not np.isnan(le) else float("nan"),
            "lle":           round(lle, 2),
            "bei":           round(bei, 2) if not np.isnan(bei) else float("nan"),
            "sei":           round(sei, 2) if not np.isnan(sei) else float("nan"),
        })

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 3. Pearson r (numpy only)
# ---------------------------------------------------------------------------

def pearson_r(x: "np.ndarray", y: "np.ndarray") -> float:
    """Compute Pearson r via np.corrcoef; guard against NaNs and length < 2."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    if len(x) < 2:
        print("  [WARN] Fewer than 2 finite data points — Pearson r set to NaN.")
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


# ---------------------------------------------------------------------------
# 4. Scatter plot
# ---------------------------------------------------------------------------

def plot_scatter(
    metrics_df: "pd.DataFrame",
    r_value: float,
    output_path: str,
) -> None:
    """
    Scatter: docking_score (x) vs pIC50 (y).
    Marker size encodes LE: s = 50 + 400 * (LE / LE_max).
    Annotate compound names; show Pearson r and N=4 caveat.
    """
    df = metrics_df.copy()
    le_max = df["le"].max()
    if np.isnan(le_max) or le_max == 0:
        le_max = 1.0
    sizes = (50 + 400 * (df["le"] / le_max)).fillna(50).tolist()

    colors = ["#2196F3", "#4CAF50", "#F44336", "#FF9800"]

    fig, ax = plt.subplots(figsize=(8, 6))

    for i, (_, row) in enumerate(df.iterrows()):
        ax.scatter(row["docking_score"], row["pic50"],
                   s=sizes[i], color=colors[i % len(colors)],
                   zorder=3, edgecolors="#333", linewidths=0.5,
                   label=row["compound_name"])
        ax.annotate(
            row["compound_name"],
            (row["docking_score"], row["pic50"]),
            textcoords="offset points", xytext=(8, 4),
            fontsize=8.5,
        )

    # Pearson r annotation
    r_str = f"r = {r_value:.3f}" if not np.isnan(r_value) else "r = N/A"
    ax.text(
        0.05, 0.95,
        f"{r_str}\n(N=4; not statistically meaningful)",
        transform=ax.transAxes, fontsize=8, va="top",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                  edgecolor="#ccc", alpha=0.85),
    )

    # Size legend — representative LE values
    for le_ref, label in [(0.3, "LE=0.3"), (0.5, "LE=0.5")]:
        s_ref = 50 + 400 * (le_ref / le_max)
        ax.scatter([], [], s=s_ref, color="#aaa", edgecolors="#333",
                   linewidths=0.5, label=label)

    ax.set_xlabel("Docking Score (kcal/mol)", fontsize=10)
    ax.set_ylabel("pIC50", fontsize=10)
    ax.set_title("Docking Score vs pIC50\n(bubble size = Ligand Efficiency)",
                 fontsize=11, fontweight="bold")
    ax.legend(fontsize=8, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(True, linestyle="--", alpha=0.3)

    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


# ---------------------------------------------------------------------------
# 5. Efficiency bar charts (2x2)
# ---------------------------------------------------------------------------

def plot_efficiency_bars(
    metrics_df: "pd.DataFrame",
    output_path: str,
) -> None:
    """
    2x2 subplots: LE, LLE, BEI, SEI.
    Compounds sorted by LE descending; same order in all panels.
    """
    df = metrics_df.sort_values("le", ascending=False).reset_index(drop=True)
    names = df["compound_name"].tolist()
    metrics = [
        ("le",  "LE (kcal/mol/atom)",    "#2196F3", "LE > 0.3 = lead quality"),
        ("lle", "LLE (pIC50 - LogP)",     "#4CAF50", "LLE > 5 = good selectivity"),
        ("bei", "BEI (per kDa)",          "#FF9800", None),
        ("sei", "SEI (per unit TPSA)",    "#9C27B0", None),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(10, 8), squeeze=False)
    axes_flat = axes.flatten().tolist()

    for ax, (col, ylabel, color, threshold_label) in zip(axes_flat, metrics):
        vals = df[col].tolist()
        x    = range(len(names))

        bars = ax.bar(list(x), vals, color=color, edgecolor="#333",
                      linewidth=0.5, alpha=0.85)

        # Threshold line for LE
        if col == "le":
            ax.axhline(0.3, color="#e53935", linestyle="--",
                       linewidth=1.0, label=threshold_label)
            ax.legend(fontsize=7)

        # Value labels on bars
        for bar, v in zip(bars, vals):
            if not np.isnan(v):
                ax.text(bar.get_x() + bar.get_width() / 2,
                        bar.get_height() + 0.01 * max(abs(v) for v in vals if not np.isnan(v)),
                        f"{v:.2f}", ha="center", va="bottom", fontsize=8)

        ax.set_xticks(list(x))
        ax.set_xticklabels(names, rotation=20, ha="right", fontsize=8)
        ax.set_ylabel(ylabel, fontsize=9)
        ax.set_title(ylabel, fontsize=10, fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", linestyle="--", alpha=0.3)

    plt.suptitle("Ligand Efficiency Metrics", fontsize=12, fontweight="bold")
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


# ---------------------------------------------------------------------------
# 6. Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Docking Score vs Ligand Efficiency Analysis",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input",      required=True,
                        help="Path to compound CSV (compound_name, smiles, pic50, docking_score)")
    parser.add_argument("--output-dir", default="output",
                        help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    csv_path  = os.path.join(args.output_dir, "ligand_efficiency.csv")
    scat_path = os.path.join(args.output_dir, "le_scatter.png")
    bar_path  = os.path.join(args.output_dir, "efficiency_bar.png")

    # --- Load ---
    df = load_compounds(args.input)
    if df.empty:
        print("No valid compounds — exiting.")
        sys.exit(0)

    # --- Compute ---
    metrics_df = compute_efficiency(df)

    # --- Print summary ---
    print("\nLigand Efficiency Summary:")
    print(
        metrics_df[["compound_name", "hac", "mw", "logp", "tpsa",
                     "le", "lle", "bei", "sei",
                     "pic50", "docking_score"]].to_string(index=False)
    )

    # --- Pearson r ---
    r = pearson_r(metrics_df["docking_score"].values,
                  metrics_df["pic50"].values)
    r_str = f"{r:.4f}" if not np.isnan(r) else "N/A"
    print(f"\nPearson r(docking_score, pIC50) = {r_str}")
    print("  [NOTE] N=4; Pearson r is not statistically meaningful at this sample size.")

    # --- Save CSV ---
    metrics_df.to_csv(csv_path, index=False)
    print(f"\nSaved: {csv_path}")

    # --- Plots ---
    print("\nGenerating plots...")
    plot_scatter(metrics_df, r, scat_path)
    plot_efficiency_bars(metrics_df, bar_path)

    print("\nDone.")


if __name__ == "__main__":
    main()
