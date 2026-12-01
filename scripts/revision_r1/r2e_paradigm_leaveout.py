#!/usr/bin/env python3
"""r2e - Supervised vs unsupervised contrast by unit, and how far it depends on the
raw constraint scores.

Reproduces every paradigm contrast quoted in Results ("Predictors under-score
activating cancer drivers, and unsupervised tools most of all") and the sensitivity
analyses reported with them and in S3 Table.

Inputs (both in this release):
    tables/tool_performance.tsv                 per-tool AUROC by role  (S1 Table)
    tables/r1/r1d_core_tool_missrate_typed.tsv  core-role miss rate and median
                                                rank score               (S3 Table)

Outputs:
    tables/r1/r2e_paradigm_leaveout.tsv       contrast by unit and metric
    tables/r1/r2e_subset_lattice.tsv          every subset of the four raw constraint
                                              families, 36-family mean unit
    tables/r1/r2e_surviving_loo.tsv           leave-one-family-out applied to the
                                              contrast that survives the removal
    tables/r1/r2e_mediation.tsv               median rank score as mediator, and the
                                              interval on the residual AUROC gap

Twenty-two of the 49 dbNSFP entries are near-duplicate variants of nine methods, so
each contrast is computed over three units: all 49 entries, the 36 method families
with each family collapsed to its mean, and the 36 families represented by one member.
Differences are unsupervised minus supervised and are tested by one-sided permutation
of the paradigm labels over the units compared. The permutation describes this
predictor panel, not sampling uncertainty in the variants or genes.

Usage:  python scripts/revision_r1/r2e_paradigm_leaveout.py [--reps 2000000]
"""
import argparse
import itertools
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

# The member of each multi-entry family kept when one representative is used; the same
# list as `drop_tools` in figures/fig3_driver_miss_rate.R, which draws one bar per
# family. That script predates the journal's figure numbering: the panel it produces is
# Fig 1B of the manuscript.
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
           ("miss", "under-scoring rate (rank score < 0.5)", "greater"),
           ("med", "median driver rank score", "less")]


def load():
    perf = pd.read_csv(os.path.join(TBL, "tool_performance.tsv"), sep="\t")
    miss = pd.read_csv(os.path.join(TBL, "r1", "r1d_core_tool_missrate_typed.tsv"),
                       sep="\t")
    w = (perf[perf["group"].isin(["oncogene", "TSG"])]
         .pivot(index="tool", columns="group", values="AUROC"))
    d = (miss.set_index("tool")
             .join(w, how="left")
             .rename(columns={"miss_rate_rank_lt_0.5": "miss", "oncogene": "onco",
                              "TSG": "tsg", "median_rankscore": "med"}))
    d["method_family"] = [FAMILY.get(t, t) for t in d.index]
    d["unsup"] = d["type2"].eq("unsupervised")
    if len(d) != 49 or d[["onco", "tsg", "miss", "med"]].isna().any().any():
        raise SystemExit("unexpected input: %d rows, %d missing"
                         % (len(d), int(d[["onco", "tsg", "miss", "med"]]
                                        .isna().sum().sum())))
    mixed = d.groupby("method_family")["unsup"].nunique()
    if (mixed > 1).any():
        raise SystemExit("family mixes paradigms: %s" % list(mixed[mixed > 1].index))
    if d["method_family"].nunique() != 36:
        raise SystemExit("expected 36 families, got %d" % d["method_family"].nunique())
    missing = set(RAW_CONSTRAINT) - set(d["method_family"])
    if missing:
        raise SystemExit("raw-constraint family not in panel: %s" % sorted(missing))
    n_raw = int(d["method_family"].isin(RAW_CONSTRAINT).sum())
    if n_raw != 9:
        raise SystemExit("expected 9 raw-constraint entries, got %d" % n_raw)
    if not d.loc[d["method_family"].isin(RAW_CONSTRAINT), "unsup"].all():
        raise SystemExit("a raw-constraint entry is classified supervised")
    return d


def collapse(d):
    return (d.groupby("method_family")
             .agg(miss=("miss", "mean"), onco=("onco", "mean"), tsg=("tsg", "mean"),
                  med=("med", "mean"), unsup=("unsup", "first"), size=("miss", "size"))
             .reset_index())


def permute(df, metric, alt, reps, seed=SEED):
    """Difference in means (unsupervised minus supervised) + one-sided permutation p.

    Every contrast draws from the same seed, so contrasts over the same number of units
    see the same permutation matrix. That is deliberate: it makes differences between
    neighbouring rows of the output reflect the data rather than two Monte Carlo draws.
    At these replicate counts the Monte Carlo error is ~3e-4 either way.
    """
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


def bh(pvals):
    p = np.asarray(pvals, float)
    order = np.argsort(p)
    n = len(p)
    q = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        k = n - rank
        prev = min(prev, p[i] * n / k)
        q[i] = prev
    return q


def trimmed_perm(df, metric, prop, reps, seed=SEED):
    """Trimmed-mean difference over the untouched panel + one-sided permutation p.

    An outlier-robust alternative to removing families by hand: it down-weights the
    tails of both arms instead of deleting the lower tail of one.
    """
    rng = np.random.default_rng(seed)
    v = df[metric].to_numpy(float)
    u = df["unsup"].to_numpy(bool)
    na, n = int(u.sum()), len(v)

    def tmean(a):
        a = np.sort(a)
        k = int(np.floor(len(a) * prop))
        return a[k:len(a) - k].mean() if len(a) - 2 * k > 0 else a.mean()

    obs = tmean(v[u]) - tmean(v[~u])
    hits = 0
    for _ in range(reps):
        pm = rng.permutation(n)
        if tmean(v[pm[:na]]) - tmean(v[pm[na:]]) <= obs:
            hits += 1
    return obs, (hits + 1) / (reps + 1)


def welch_ci(df, metric):
    a = df.loc[df.unsup, metric].to_numpy(float)
    b = df.loc[~df.unsup, metric].to_numpy(float)
    va, vb, na, nb = a.var(ddof=1), b.var(ddof=1), len(a), len(b)
    se = np.sqrt(va / na + vb / nb)
    dof = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    # t critical without scipy: Hill's approximation is unnecessary here, use normal
    # inflated by the usual small-sample factor via a short Newton solve on the CDF.
    from math import lgamma, log, sqrt, pi, exp
    def tcdf(x, v):
        # regularised incomplete beta via continued fraction
        xx = v / (v + x * x)
        def betacf(a, bq, z):
            qab, qap, qam = a + bq, a + 1.0, a - 1.0
            c, dd = 1.0, 1.0 - qab * z / qap
            dd = 1.0 / (dd if abs(dd) > 1e-30 else 1e-30)
            h = dd
            for m in range(1, 200):
                m2 = 2 * m
                aa = m * (bq - m) * z / ((qam + m2) * (a + m2))
                dd = 1.0 + aa * dd; dd = 1.0 / (dd if abs(dd) > 1e-30 else 1e-30)
                c = 1.0 + aa / c; c = c if abs(c) > 1e-30 else 1e-30
                h *= dd * c
                aa = -(a + m) * (qab + m) * z / ((a + m2) * (qap + m2))
                dd = 1.0 + aa * dd; dd = 1.0 / (dd if abs(dd) > 1e-30 else 1e-30)
                c = 1.0 + aa / c; c = c if abs(c) > 1e-30 else 1e-30
                de = dd * c; h *= de
                if abs(de - 1.0) < 3e-12:
                    break
            return h
        lbeta = lgamma(v / 2) + lgamma(0.5) - lgamma(v / 2 + 0.5)
        ib = exp(v / 2 * log(xx) + 0.5 * log(1 - xx) - lbeta) / (v / 2) * betacf(v / 2, 0.5, xx)
        ib = min(max(ib, 0.0), 1.0)
        return 1 - 0.5 * ib if x > 0 else 0.5 * ib
    lo, hi = 0.0, 20.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if tcdf(mid, dof) < 0.975:
            lo = mid
        else:
            hi = mid
    tcrit = (lo + hi) / 2
    diff = a.mean() - b.mean()
    return diff, diff - tcrit * se, diff + tcrit * se, float(np.median(a) - np.median(b))


def ols(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    n, k = X.shape
    resid = y - X @ beta
    s2 = (resid ** 2).sum() / (n - k)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    return beta, se


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=2_000_000,
                    help="permutation replicates (default 2,000,000)")
    args = ap.parse_args()
    reps, sub_reps = args.reps, max(1, args.reps // 4)

    d = load()
    fam = collapse(d)
    rep = d.drop(index=NON_REPRESENTATIVE).reset_index()
    raw = d.method_family.isin(RAW_CONSTRAINT)
    print("49 predictors (unsupervised %d / supervised %d) in %d method families; "
          "%d raw-constraint entries in %d families"
          % (d.unsup.sum(), (~d.unsup).sum(), d.method_family.nunique(),
             int(raw.sum()), len(RAW_CONSTRAINT)))

    # ---- 1. contrast by unit and metric -------------------------------------
    units = [
        ("all 49 predictors", d.reset_index()),
        ("36 method families, family mean", fam),
        ("36 method families, family representative", rep),
        ("40 predictors, four raw constraint families removed", d[~raw].reset_index()),
        ("32 method families (mean), four raw constraint families removed",
         fam[~fam.method_family.isin(RAW_CONSTRAINT)]),
        ("32 method families (representative), four raw constraint families removed",
         rep[~rep.method_family.isin(RAW_CONSTRAINT)]),
    ]
    rows = []
    print("\nContrast by unit")
    for label, df in units:
        for key, name, alt in METRICS:
            obs, p, se = permute(df, key, alt, reps)
            rows.append(dict(
                unit=label, metric=name, n_units=len(df),
                n_unsupervised=int(df.unsup.sum()), n_supervised=int((~df.unsup).sum()),
                unsupervised_mean=round(df.loc[df.unsup, key].mean(), 4),
                supervised_mean=round(df.loc[~df.unsup, key].mean(), 4),
                difference=round(obs, 4), permutation_p=round(p, 5), mc_se=round(se, 6)))
            print("  %-62s %-38s %+.4f  p = %.5f" % (label, name, obs, p))
    contrasts = pd.DataFrame(rows)
    contrasts["q_BH_within_block"] = np.round(bh(contrasts.permutation_p.values), 5)

    # ---- 2. every subset of the four raw constraint families ----------------
    print("\nSubset lattice (36 method families, family mean)")
    lat = []
    for r in range(len(RAW_CONSTRAINT) + 1):
        for combo in itertools.combinations(RAW_CONSTRAINT, r):
            sub = fam[~fam.method_family.isin(combo)]
            row = dict(removed=" + ".join(combo) if combo else "(none)",
                       n_removed=len(combo), n_units=len(sub),
                       n_unsupervised=int(sub.unsup.sum()))
            for key, name, alt in (("onco", "oncogene AUROC", "less"),
                                   ("miss", "under-scoring rate", "greater")):
                obs, p, _ = permute(sub, key, alt, sub_reps)
                row["%s_difference" % key] = round(obs, 4)
                row["%s_permutation_p" % key] = round(p, 5)
            lat.append(row)
            print("  remove %-34s n=%2d  onco %+.4f p %.4f | miss %+.4f p %.4f"
                  % (row["removed"], len(sub), row["onco_difference"],
                     row["onco_permutation_p"], row["miss_difference"],
                     row["miss_permutation_p"]))
    lattice = pd.DataFrame(lat)

    # ---- 3. leave-one-family-out on the contrast that survives --------------
    surv = fam[~fam.method_family.isin(RAW_CONSTRAINT)]
    print("\nLeave-one-family-out on the surviving under-scoring contrast "
          "(32 method families)")
    slo = []
    for f in sorted(surv.method_family):
        s = surv[surv.method_family != f]
        obs, p, _ = permute(s, "miss", "greater", sub_reps)
        slo.append(dict(dropped=f, n_units=len(s), difference=round(obs, 4),
                        permutation_p=round(p, 5),
                        paradigm="unsupervised" if bool(
                            surv.loc[surv.method_family == f, "unsup"].iloc[0])
                        else "supervised"))
    surviving = pd.DataFrame(slo).sort_values("permutation_p", ascending=False)
    for _, r in surviving.head(4).iterrows():
        print("  drop %-18s (%s)  %+.4f  p %.4f"
              % (r.dropped, r.paradigm, r.difference, r.permutation_p))

    # ---- 4. interval on the residual, and the mediation ---------------------
    print("\nTrimmed mean over the untouched 36-family panel (oncogene AUROC)")
    trims = []
    for prop in (0.10, 0.20):
        o, p = trimmed_perm(fam, "onco", prop, max(1, reps // 20))
        trims.append(dict(quantity="%d%% trimmed-mean oncogene AUROC difference, "
                                   "36 families, nothing removed" % int(prop * 100),
                          estimate=round(o, 4), ci_lo="", ci_hi="",
                          note="one-sided permutation p = %.5f; an outlier-robust "
                               "alternative to removing families by hand" % p))
        print("  %2d%% trimmed  %+.4f  p %.4f" % (int(prop * 100), o, p))

    diff, lo, hi, med_diff = welch_ci(surv, "onco")
    X1 = np.column_stack([np.ones(len(surv)), surv.unsup.astype(float)])
    b1, se1 = ols(X1, surv["miss"].to_numpy(float))
    X2 = np.column_stack([np.ones(len(surv)), surv.unsup.astype(float),
                          surv["med"].to_numpy(float)])
    b2, se2 = ols(X2, surv["miss"].to_numpy(float))
    med = pd.DataFrame(trims + [
        dict(quantity="residual oncogene AUROC difference, 32 families",
             estimate=round(diff, 4), ci_lo=round(lo, 4), ci_hi=round(hi, 4),
             note="Welch 95%% interval; median difference %+.4f" % med_diff),
        dict(quantity="under-scoring difference, unadjusted",
             estimate=round(b1[1], 4), ci_lo=round(b1[1] - 1.96 * se1[1], 4),
             ci_hi=round(b1[1] + 1.96 * se1[1], 4),
             note="OLS over 32 families, miss ~ paradigm"),
        dict(quantity="under-scoring difference, adjusted for median rank score",
             estimate=round(b2[1], 4), ci_lo=round(b2[1] - 1.96 * se2[1], 4),
             ci_hi=round(b2[1] + 1.96 * se2[1], 4),
             note="OLS over 32 families, miss ~ paradigm + median driver rank score; "
                  "t = %.2f" % (b2[1] / se2[1])),
    ])
    print("\nResidual oncogene AUROC difference, 32 families: %+.4f "
          "(Welch 95%% CI %+.4f to %+.4f; median difference %+.4f)"
          % (diff, lo, hi, med_diff))
    print("Under-scoring difference  %+.4f  ->  %+.4f when the median driver rank "
          "score is held constant (t = %.2f)" % (b1[1], b2[1], b2[1] / se2[1]))

    out = os.path.join(TBL, "r1")
    for name, frame in (("r2e_paradigm_leaveout", contrasts),
                        ("r2e_subset_lattice", lattice),
                        ("r2e_surviving_loo", surviving),
                        ("r2e_mediation", med)):
        path = os.path.join(out, name + ".tsv")
        frame.to_csv(path, sep="\t", index=False)
        print("[saved] %s" % os.path.relpath(path, ROOT))


if __name__ == "__main__":
    main()
