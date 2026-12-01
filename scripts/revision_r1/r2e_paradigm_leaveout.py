#!/usr/bin/env python3
"""r2e - Supervised vs unsupervised contrast by unit, and its sensitivity to the
raw constraint families.

Reproduces the figures quoted in Results ("Predictors under-score activating cancer
drivers, and unsupervised tools most of all") and the leave-out sensitivity analysis
reported in the same section and in S3 Table.

Inputs (both in this release):
    tables/tool_performance.tsv                 per-tool AUROC by role  (S1 Table)
    tables/r1/r1d_core_tool_missrate_typed.tsv  core-role miss rate     (S3 Table)

Output:
    tables/r1/r2e_paradigm_leaveout.tsv

Twenty-two of the 49 dbNSFP entries are near-duplicate variants of nine methods, so
each contrast is computed over three units: all 49 entries, the 36 method families
with each family collapsed to its mean, and the 36 families represented by the single
member Fig 1B plots. Differences are unsupervised minus supervised and are tested by
one-sided permutation of the paradigm labels over the units compared. The permutation
describes this predictor panel, not sampling uncertainty in the variants or genes.

Usage:  python scripts/revision_r1/r2e_paradigm_leaveout.py [--reps 2000000]
"""
import argparse
import os

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TBL = os.path.join(ROOT, "tables")
SEED = 20261201
CHUNK = 100_000

# Method family: entries that are near-duplicate variants of one method (different
# alignment depths, training variants or allele-frequency settings) share a value.
# Nine families cover 22 of the 49 entries; collapsing them gives 36 units.
FAMILY = {
    "phyloP17way_primate": "phyloP", "phyloP100way_vertebrate": "phyloP",
    "phyloP470way_mammalian": "phyloP",
    "phastCons17way_primate": "phastCons", "phastCons100way_vertebrate": "phastCons",
    "phastCons470way_mammalian": "phastCons",
    "GERPpp_RS": "GERP", "GERP_92_mammals": "GERP",
    "Eigen-raw_coding": "Eigen", "Eigen-PC-raw_coding": "Eigen",
    "SIFT": "SIFT", "SIFT4G": "SIFT",
    "MisFit_D": "MisFit", "MisFit_S": "MisFit",
    "Polyphen2_HDIV": "Polyphen2", "Polyphen2_HVAR": "Polyphen2",
    "BayesDel_addAF": "BayesDel", "BayesDel_noAF": "BayesDel",
    "VARITY_R": "VARITY", "VARITY_ER": "VARITY",
    "VARITY_R_LOO": "VARITY", "VARITY_ER_LOO": "VARITY",
}

# The member of each multi-entry family that Fig 1B plots (scripts/figures 02_fig1b).
NON_REPRESENTATIVE = [
    "VARITY_ER", "VARITY_R_LOO", "VARITY_ER_LOO", "Polyphen2_HDIV", "BayesDel_noAF",
    "Eigen-PC-raw_coding", "GERP_92_mammals", "phyloP17way_primate",
    "phyloP470way_mammalian", "phastCons17way_primate", "phastCons470way_mammalian",
    "SIFT4G", "MisFit_S",
]

# Raw constraint scores: constraint statistics rather than pathogenicity predictors.
RAW_CONSTRAINT = ["GERP", "phyloP", "phastCons", "bStatistic"]

METRICS = [("onco", "oncogene AUROC", "less"),
           ("tsg", "tumor-suppressor AUROC", "less"),
           ("miss", "under-scoring rate (rank score < 0.5)", "greater")]


def load():
    perf = pd.read_csv(os.path.join(TBL, "tool_performance.tsv"), sep="\t")
    miss = pd.read_csv(os.path.join(TBL, "r1", "r1d_core_tool_missrate_typed.tsv"),
                       sep="\t")
    w = (perf[perf["group"].isin(["oncogene", "TSG"])]
         .pivot(index="tool", columns="group", values="AUROC"))
    d = (miss.set_index("tool")
             .join(w, how="left")
             .rename(columns={"miss_rate_rank_lt_0.5": "miss",
                              "oncogene": "onco", "TSG": "tsg"}))
    d["method_family"] = [FAMILY.get(t, t) for t in d.index]
    d["unsup"] = d["type2"].eq("unsupervised")
    if len(d) != 49 or d[["onco", "tsg", "miss"]].isna().any().any():
        raise SystemExit("unexpected input: %d rows, %d missing values"
                         % (len(d), int(d[["onco", "tsg", "miss"]].isna().sum().sum())))
    mixed = d.groupby("method_family")["unsup"].nunique()
    if (mixed > 1).any():
        raise SystemExit("family mixes paradigms: %s"
                         % list(mixed[mixed > 1].index))
    return d


def collapse(d):
    return (d.groupby("method_family")
             .agg(miss=("miss", "mean"), onco=("onco", "mean"), tsg=("tsg", "mean"),
                  unsup=("unsup", "first"))
             .reset_index())


def permute(df, metric, alt, reps, seed=SEED):
    """Difference in means (unsupervised minus supervised) + one-sided permutation p."""
    rng = np.random.default_rng(seed)
    v = df[metric].to_numpy(float)
    u = df["unsup"].to_numpy(bool)
    na, n, total = int(u.sum()), len(v), float(v.sum())
    obs = v[u].mean() - v[~u].mean()
    hits = done = 0
    while done < reps:
        k = min(CHUNK, reps - done)
        idx = np.argsort(rng.random((k, n)), axis=1)[:, :na]
        s = v[idx].sum(axis=1)
        dif = s / na - (total - s) / (n - na)
        hits += int((dif <= obs).sum() if alt == "less" else (dif >= obs).sum())
        done += k
    p = (hits + 1) / (reps + 1)
    return obs, p, float(np.sqrt(max(p, 1 / reps) * (1 - p) / reps))


def contrast(label, df, reps, rows):
    for key, name, alt in METRICS:
        obs, p, se = permute(df, key, alt, reps)
        rows.append(dict(
            unit=label, metric=name, n_units=len(df),
            n_unsupervised=int(df.unsup.sum()), n_supervised=int((~df.unsup).sum()),
            unsupervised_mean=round(df.loc[df.unsup, key].mean(), 4),
            supervised_mean=round(df.loc[~df.unsup, key].mean(), 4),
            difference=round(obs, 4), permutation_p=round(p, 5), mc_se=round(se, 6)))
        print("  %-62s %-38s %+.4f  p = %.5f" % (label, name, obs, p))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=2_000_000,
                    help="permutation replicates (default 2,000,000)")
    args = ap.parse_args()

    d = load()
    fam = collapse(d)
    rep = d.drop(index=NON_REPRESENTATIVE).reset_index()
    print("49 predictors (unsupervised %d / supervised %d) in %d method families"
          % (d.unsup.sum(), (~d.unsup).sum(), d.method_family.nunique()))

    rows = []
    print("\nFull panel")
    contrast("all 49 predictors", d.reset_index(), args.reps, rows)
    contrast("36 method families, family mean", fam, args.reps, rows)
    contrast("36 method families, family representative", rep, args.reps, rows)

    drop = d.method_family.isin(RAW_CONSTRAINT)
    print("\nRaw constraint families removed (%s; %d of the 49 predictors)"
          % (", ".join(RAW_CONSTRAINT), int(drop.sum())))
    contrast("40 predictors, four raw constraint families removed",
             d[~drop].reset_index(), args.reps, rows)
    contrast("32 method families (mean), four raw constraint families removed",
             fam[~fam.method_family.isin(RAW_CONSTRAINT)], args.reps, rows)
    contrast("32 method families (representative), four raw constraint families removed",
             rep[~rep.method_family.isin(RAW_CONSTRAINT)], args.reps, rows)

    print("\nLeave one raw constraint family out")
    loo_reps = max(1, args.reps // 4)
    for f in RAW_CONSTRAINT:
        contrast("35 method families (mean), %s removed" % f,
                 fam[fam.method_family != f], loo_reps, rows)

    out = os.path.join(TBL, "r1", "r2e_paradigm_leaveout.tsv")
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    print("\n[saved] %s" % os.path.relpath(out, ROOT))


if __name__ == "__main__":
    main()
