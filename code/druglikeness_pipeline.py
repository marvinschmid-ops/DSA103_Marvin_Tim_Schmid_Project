"""
DSA103 project – Drug-likeness of tropical leaf metabolite families
=====================================================================
Author: Marvin Schmid (DSA103, UZH, HS2026)

Question
    Which metabolite families in tropical leaves (Walker et al. 2023) are most
    drug-like, i.e. best suited as starting points for drug discovery?

Pipeline (run from the project root:  `uv run python code/druglikeness_pipeline.py`)
    1. Load raw annotations + GNPS network table (Dryad, read-only).
    2. Rebuild Walker's metabolite table in Python, following their R code
       (load_pf_anns.R -> compile_mtbs.R -> derive_chemistry.R):
         a) consensus annotation per MS feature
         b) consensus per molecular-network component (CI)
         c) family label ("my_class") from NPClassifier pathway/superclass
         d) collapse to one row per unique SMILES, keep Walker's 8 families
    3. Compute drug-likeness with RDKit: Lipinski rule of five (Ro5) and QED.
    4. Statistics: Kruskal-Wallis test of QED across families (+ effect size),
       bootstrap 95% CI of the median QED per family.
    5. Save processed table, summary statistics and the data-story figure.

Inputs   data/raw/dryad_walker2023/mtbs_tropical_annotations.tsv
         data/raw/dryad_walker2023/mtbs_tropical_gnps.tsv
Outputs  data/processed/tropical_metabolites_druglikeness.csv
         data/processed/family_summary.csv, data/processed/results.json
         figures/fig1_druglikeness.pdf / .png
"""

from pathlib import Path
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")          # silence RDKit parser warnings (failures are counted below)

# ------------------------------------------------------------------ paths & constants
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "dryad_walker2023"
OUT_DATA = ROOT / "data" / "processed"
OUT_FIG = ROOT / "figures"
OUT_DATA.mkdir(parents=True, exist_ok=True)
OUT_FIG.mkdir(parents=True, exist_ok=True)

# the 8 metabolite families analysed by Walker et al. (main_chemical_properties.R)
FAMILIES = ["Amino acids and Peptides", "Carbohydrates", "Fatty acids", "Lignans",
            "Alkaloids", "Coumarins", "Flavonoids", "Terpenoids"]
SEED = 103
N_BOOT = 2000


# ------------------------------------------------------------------ 1. load raw data
def load_raw():
    """Read the two Dryad tables exactly as Walker's load_pf_anns.R does."""
    ann = pd.read_csv(RAW / "mtbs_tropical_annotations.tsv", sep="\t",
                      na_values=["nan"], low_memory=False)   # unnamed row-index column is read as index (R: drop = 1)
    ann = ann.rename(columns={
        "structure_inchikey": "inchikey",
        "structure_smiles": "smiles",
        "structure_taxonomy_npclassifier_03class": "class",
        "structure_taxonomy_npclassifier_02superclass": "superclass",
        "structure_taxonomy_npclassifier_01pathway": "pathway",
    })[["feature_id", "inchikey", "smiles", "class", "superclass", "pathway"]]
    gnps = pd.read_csv(RAW / "mtbs_tropical_gnps.tsv", sep="\t", low_memory=False)
    gnps = gnps.rename(columns={"cluster index": "feature_id", "componentindex": "CI"})[["feature_id", "CI"]]
    return ann, gnps


# ------------------------------------------------------------------ 2. rebuild Walker's table
def take_most_common(values: pd.Series):
    """Python version of Walker's take_most_common.R.

    Most frequent non-missing value; NA if all values are missing or if all
    distinct values are equally frequent (a full tie). For partial ties R's
    choice is implementation-dependent; we take the alphabetically first
    winner so the result is deterministic.
    """
    counts = values.dropna().value_counts()
    if counts.empty:
        return np.nan
    if len(counts) > 1 and counts.nunique() == 1:     # all options equally common -> no consensus
        return np.nan
    winners = counts[counts == counts.max()].index
    return sorted(winners)[0]


def consensus(df: pd.DataFrame, by: str, cols: list[str]) -> pd.DataFrame:
    """Apply take_most_common to every column in `cols` within groups of `by`."""
    return df.groupby(by)[cols].agg(take_most_common).reset_index()


def assign_family(row) -> str:
    """Custom family label, same order of overrides as compile_mtbs.R."""
    label = row["pathway"]
    sc = str(row["superclass"]).lower() if pd.notna(row["superclass"]) else ""
    for key, fam in [("alkal", "Alkaloids"), ("terpen", "Terpenoids"), ("flavon", "Flavonoids"),
                     ("coumar", "Coumarins"), ("lign", "Lignans")]:
        if key in sc:
            label = fam
    return label


def build_metabolite_table(ann, gnps):
    cols = ["inchikey", "smiles", "class", "superclass", "pathway"]
    # a) feature level: several candidate annotations per MS feature -> one consensus
    feat = consensus(ann, "feature_id", cols)
    # b) attach network component; unclustered features (CI = -1) are dropped as in compile_mtbs.R
    feat = gnps.merge(feat, on="feature_id", how="left")
    feat = feat[feat["CI"] != -1]
    comp = consensus(feat, "CI", cols)
    # c) family label
    comp["my_class"] = comp.apply(assign_family, axis=1)
    # d) drop components without structure, collapse identical SMILES (derive_chemistry.R)
    comp = comp[comp["smiles"].notna() & (comp["smiles"].str.strip() != "")]
    mets = consensus(comp, "smiles", ["class", "superclass", "pathway", "my_class"])
    counts = {"features_annotated": int(ann["feature_id"].nunique()),
              "components_with_smiles": int(len(comp)),
              "unique_smiles": int(len(mets))}
    mets = mets[mets["my_class"].isin(FAMILIES)].reset_index(drop=True)
    counts["in_8_families"] = int(len(mets))
    return mets, counts


# ------------------------------------------------------------------ 3. drug-likeness
def druglikeness(smiles: str) -> dict:
    """RDKit descriptors for Lipinski's rule of five (Lipinski et al. 1997) and QED (Bickerton et al. 2012)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"parsed": False}
    d = {
        "parsed": True,
        "MW": Descriptors.MolWt(mol),
        "LogP": Crippen.MolLogP(mol),
        "HBD": Lipinski.NumHDonors(mol),
        "HBA": Lipinski.NumHAcceptors(mol),
        "TPSA": rdMolDescriptors.CalcTPSA(mol),
        "QED": QED.qed(mol),
    }
    d["Ro5_violations"] = int(d["MW"] > 500) + int(d["LogP"] > 5) + int(d["HBD"] > 5) + int(d["HBA"] > 10)
    d["Ro5_pass"] = d["Ro5_violations"] <= 1          # Lipinski: poor absorption likely if >1 violation
    return d


# ------------------------------------------------------------------ 4. statistics
def bootstrap_median_ci(x, rng, n=N_BOOT):
    meds = np.median(rng.choice(x, size=(n, len(x)), replace=True), axis=1)
    return np.percentile(meds, [2.5, 97.5])


def summarise(df):
    rng = np.random.default_rng(SEED)
    rows = []
    for fam, g in df.groupby("my_class"):
        lo, hi = bootstrap_median_ci(g["QED"].to_numpy(), rng)
        rows.append({"family": fam, "n": len(g), "QED_median": g["QED"].median(),
                     "QED_CI_low": lo, "QED_CI_high": hi,
                     "Ro5_pass_pct": 100 * g["Ro5_pass"].mean(),
                     "MW_median": g["MW"].median(), "LogP_median": g["LogP"].median()})
    summary = pd.DataFrame(rows).sort_values("QED_median", ascending=False).reset_index(drop=True)

    groups = [g["QED"].to_numpy() for _, g in df.groupby("my_class")]
    H, p = stats.kruskal(*groups)
    k, n = len(groups), len(df)
    eps2 = (H - k + 1) / (n - k)                     # epsilon-squared effect size for Kruskal-Wallis
    tests = {"kruskal_H": H, "kruskal_p": p, "epsilon_squared": eps2,
             "overall_QED_median": df["QED"].median(), "overall_Ro5_pass_pct": 100 * df["Ro5_pass"].mean()}
    return summary, tests


# ------------------------------------------------------------------ 5. figure
def make_figure(df, summary):
    order = summary["family"].tolist()
    colors = plt.cm.tab10(np.arange(len(order)))
    cmap = dict(zip(order, colors))
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.35), gridspec_kw={"width_ratios": [1.35, 1, 1.15]})

    # A: QED distribution per family, sorted by median
    ax = axes[0]
    data = [df.loc[df["my_class"] == f, "QED"] for f in order]
    bp = ax.boxplot(data, orientation="horizontal", widths=0.6, patch_artist=True, showfliers=False,
                    medianprops={"color": "k"})
    for patch, f in zip(bp["boxes"], order):
        patch.set_facecolor(cmap[f]); patch.set_alpha(0.55)
    rng = np.random.default_rng(SEED)
    for i, f in enumerate(order, 1):
        y = df.loc[df["my_class"] == f, "QED"]
        ax.scatter(y, i + rng.uniform(-0.22, 0.22, len(y)), s=1.2, color=cmap[f], alpha=0.35, lw=0)
    ax.set_yticks(range(1, len(order) + 1))
    ax.set_yticklabels([f"{f.replace(' and ', ' & ')} ({n})" for f, n in zip(order, summary["n"])])
    ax.invert_yaxis()
    ax.set_xlabel("QED (0 = not drug-like, 1 = drug-like)")
    ax.set_xlim(0, 1)
    ax.set_title("A  Drug-likeness per family", loc="left", fontweight="bold")

    # B: share passing Lipinski's rule of five
    ax = axes[1]
    ax.barh(range(len(order)), summary["Ro5_pass_pct"], color=[cmap[f] for f in order], alpha=0.8)
    for i, v in enumerate(summary["Ro5_pass_pct"]):
        ax.text(v + 1.5, i, f"{v:.0f}%", va="center", fontsize=7)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([])
    ax.invert_yaxis()
    ax.set_xlim(0, 115); ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Compounds passing Ro5 (%)")
    ax.set_title("B  Rule of five", loc="left", fontweight="bold")

    # C: chemical space MW vs LogP with the Ro5 box
    ax = axes[2]
    for f in order[::-1]:
        g = df[df["my_class"] == f]
        ax.scatter(g["MW"], g["LogP"], s=2, color=cmap[f], alpha=0.45, lw=0, label=f)
    ax.add_patch(plt.Rectangle((0, -8), 500, 13, color="0.85", zorder=0))   # Ro5 region (MW, LogP criteria)
    ax.text(20, -7.3, "Ro5 region\nMW ≤ 500, LogP ≤ 5", fontsize=6.5, va="bottom")
    ax.set_xlim(0, 1400); ax.set_ylim(-8, 12)
    ax.set_xlabel("Molecular weight (g/mol)"); ax.set_ylabel("Crippen LogP")
    ax.set_title("C  Chemical space", loc="left", fontweight="bold")

    fig.tight_layout(w_pad=0.6)
    for ext in ["pdf", "png"]:
        fig.savefig(OUT_FIG / f"fig1_druglikeness.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ main
def main():
    ann, gnps = load_raw()
    mets, counts = build_metabolite_table(ann, gnps)

    desc = pd.DataFrame([druglikeness(s) for s in mets["smiles"]])
    df = pd.concat([mets, desc], axis=1)
    counts["parse_failures"] = int((~df["parsed"]).sum())
    df = df[df["parsed"]].drop(columns="parsed").reset_index(drop=True)
    counts["analysed"] = int(len(df))

    summary, tests = summarise(df)
    make_figure(df, summary)

    df.to_csv(OUT_DATA / "tropical_metabolites_druglikeness.csv", index=False)
    summary.to_csv(OUT_DATA / "family_summary.csv", index=False, float_format="%.3f")
    (OUT_DATA / "results.json").write_text(json.dumps({"counts": counts, "tests": tests}, indent=2, default=float))

    print("Counts:", counts)
    print(summary.round(3).to_string(index=False))
    print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in tests.items()})


if __name__ == "__main__":
    main()
