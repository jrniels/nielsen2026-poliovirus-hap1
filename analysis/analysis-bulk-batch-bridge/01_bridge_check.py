"""Is the bulk RNA-seq technical artefact consistent enough across conditions to correct, and which correction holds up?

Eight lysates were sequenced more than once, as aliquots of one lysate: in both runs (JXW36Q = run 1, QL68PM = run 2), and
for +serum, twice in run 2. Any difference between aliquots of one lysate is technical by construction. Two corrections
are tested, each by leaving one lysate out: it is fitted on the other seven and judged on the held-out lysate's aliquots.
  run step `~ grp + batch`: one offset per gene, added to run-1 libraries (mean of run-2 aliquots minus run-1 aliquot)
  RUVs, k k factors from the SVD of within-lysate residuals (Risso et al. 2014); each library gets a score per factor,
              fitted on expressed genes, and loading x score is subtracted (k = 1, 2, 3)
Scale: the figures' log2(CPM + 1), with CPM = count / all reads the provider counted x 10^6.

  python3 01_bridge_check.py | tee 01_bridge_check.out.txt
Deterministic: an SVD and least squares, no seed. Writes bridge_lolo_pairs.csv, library_scores.csv, panel_genes.csv,
ruvs_gene_loadings.csv (factor-1 loading of every gene, read by 03_corrected_values.py).
"""
import os
import re

import numpy as np
import pandas as pd

MS = os.path.expanduser("~/Desktop/cameron lab/manuscript 2026")
D = os.path.join(MS, "to Craig/20261027 shared folder/for Craig 20261027 (shared folder)",
                 "bulk RNA-seq, Plasmidsaurus (raw counts, all 4 orders)", "combined - the manuscript's 80 samples")
FIG = os.path.join(MS, "figure work/bulk RNA-seq/data/fig04_bulk_values.csv")
R10 = os.path.expanduser("~/Desktop/dissertation/analysis-redteam/r35_z11_axis_scores.csv")
META = os.path.expanduser("~/Desktop/claude-bulk-rna-seq/sample_metadata.csv")
M = "final bulk rnaseq expt combined counts matrix"
PANEL = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "KLF2", "KLF6", "ATF3", "CCN1"]
MINCOUNT = 20                                               # expressed = at least this many reads in all 80 libraries
pd.set_option("display.width", 200)

counts = pd.read_csv(os.path.join(D, M + ".csv"), low_memory=False)
lib = pd.read_csv(os.path.join(D, M + " - library sizes.csv")).set_index("sample")
S, run = list(lib.index), lib["batch"]
drop = counts.gene_id.astype(str).str.startswith("ERCC-") | (counts.gene_biotype == "transgene")
print("libraries %d (JXW36Q %d, QL68PM %d); genes %d, excluded as ERCC/transgene %d (%s)"
      % (len(S), (run == "JXW36Q").sum(), (run == "QL68PM").sum(), len(counts), drop.sum(),
         ", ".join(sorted(set(counts.loc[drop & ~counts.gene_id.astype(str).str.startswith("ERCC-"), "gene_name"].astype(str))))))
host = counts[~drop].set_index("gene_id")
C = host[S].astype(float)
Y = np.log2(C / lib["library_size_all_genes"] * 1e6 + 1)    # the figures' scale
E = (C >= MINCOUNT).all(axis=1)
print("expressed genes (>= %d reads in all 80): %d" % (MINCOUNT, E.sum()))

# --- the eight lysates sequenced more than once (untreated a/b are separate samples, not aliquots) ---
stem = pd.Series([re.sub(r"(?<=\d)[abc]$|_[abc]$", "", s) for s in S], index=S)
G = {k: list(v.index) for k, v in stem.groupby(stem) if len(v) > 1 and "untreated" not in k}
print("\nlysates sequenced more than once: %d, libraries %d" % (len(G), sum(map(len, G.values()))))
for k, v in G.items():
    print("  %-34s %s" % (k, "  ".join("%s(%s)" % (s[len(k):] or "-", run[s]) for s in v)))


def fit(groups, k):
    """Loadings (all genes x k) from the SVD of within-lysate residuals on expressed genes."""
    cols = [Y[v].sub(Y[v].mean(axis=1), axis=0) for v in groups.values()]
    R = pd.concat(cols, axis=1)
    _, s, vt = np.linalg.svd(R[E].values, full_matrices=False)
    A = R.values @ vt[:k].T                                 # = U_k S_k on expressed genes, the same projection elsewhere
    return pd.DataFrame(A, index=Y.index), s


def scores(A, cols):
    """Least-squares factor scores of libraries, from expressed genes, against the 80-library mean."""
    Ae, Yc = A[E].values, Y.loc[E, cols].sub(Y[E].mean(axis=1), axis=0).values
    return pd.DataFrame(np.linalg.solve(Ae.T @ Ae, Ae.T @ Yc), columns=cols)


def run_step(groups):
    d = [Y[[s for s in v if run[s] == "QL68PM"]].mean(axis=1) - Y[[s for s in v if run[s] == "JXW36Q"]].mean(axis=1)
         for v in groups.values()]
    return pd.concat(d, axis=1).mean(axis=1)


A_all, sv = fit(G, 3)
print("\nwithin-lysate residuals: %d columns, %d df; share of variance, first five factors: %s"
      % (sum(map(len, G.values())), sum(len(v) - 1 for v in G.values()),
         " ".join("%.3f" % x for x in (sv ** 2 / (sv ** 2).sum())[:5])))

# --- 1. is the run step the same in every lysate? ---
off = pd.DataFrame({k: Y[[s for s in v if run[s] == "QL68PM"]].mean(axis=1) - Y[[s for s in v if run[s] == "JXW36Q"]].mean(axis=1)
                    for k, v in G.items()})[E]
r = off.corr().values[np.triu_indices(len(G), 1)]
print("\n1. Run step per lysate (run-2 aliquot mean minus run-1 aliquot), expressed genes")
print("   RMS by lysate: " + "  ".join("%s %.2f" % (k.replace("WT_HAP1_infection_", "").replace("WT_infxn_", ""),
                                                      np.sqrt((off[k] ** 2).mean())) for k in G))
print("   between lysates, gene-wise r: min %.2f, median %.2f, max %.2f" % (r.min(), np.median(r), r.max()))

# --- 2. leave one lysate out ---
rows = []
for L, libs in G.items():
    rest = {k: v for k, v in G.items() if k != L}
    delta = run_step(rest)
    As = {kk: fit(rest, kk)[0] for kk in (1, 2, 3)}
    for i in range(len(libs)):
        for j in range(i + 1, len(libs)):
            a, b = libs[i], libs[j]
            d0 = (Y[b] - Y[a])[E]
            pois = np.sqrt(((1 / C.loc[E, a] + 1 / C.loc[E, b]) / np.log(2) ** 2).mean())
            row = {"lysate": L, "pair": "%s vs %s" % (a[len(L):] or "-", b[len(L):] or "-"),
                   "runs": "%s/%s" % (run[a], run[b]), "poisson_rms": pois, "none_rms": np.sqrt((d0 ** 2).mean()),
                   "none_n2fold": int((d0.abs() >= 1).sum())}
            step = 0 if run[a] == run[b] else (1 if run[b] == "QL68PM" else -1)
            d1 = d0 - step * delta[E]
            row.update(runstep_rms=np.sqrt((d1 ** 2).mean()), runstep_n2fold=int((d1.abs() >= 1).sum()))
            for kk, A in As.items():
                Ae = A[E].values
                res = d0.values - Ae @ np.linalg.lstsq(Ae, d0.values, rcond=None)[0]
                row.update({"ruvs%d_rms" % kk: np.sqrt((res ** 2).mean()), "ruvs%d_n2fold" % kk: int((np.abs(res) >= 1).sum())})
            rows.append(row)
P = pd.DataFrame(rows)
P.round(4).to_csv("bridge_lolo_pairs.csv", index=False)
print("\n2. Held-out aliquot pairs: disagreement after each correction, fitted without that lysate")
print("   RMS log2 over %d expressed genes (n genes >= 2-fold apart); Poisson = counting noise alone" % E.sum())
show = P[["lysate", "pair", "runs", "poisson_rms", "none_rms", "runstep_rms", "ruvs1_rms", "ruvs2_rms", "ruvs3_rms",
          "none_n2fold", "runstep_n2fold", "ruvs1_n2fold", "ruvs2_n2fold"]].copy()
show["lysate"] = show.lysate.str.replace("WT_HAP1_infection_", "").str.replace("WT_infxn_", "")
print(show.round(3).to_string(index=False))
for grp, sel in (("cross-run pairs", P.runs.str.contains("/") & (P.runs.str[:6] != P.runs.str[7:])),
                 ("run-2 pairs", P.runs == "QL68PM/QL68PM")):
    q = P[sel]
    print("   %s (%d), median RMS: none %.3f · run step %.3f · RUVs k=1 %.3f · k=2 %.3f · k=3 %.3f · Poisson %.3f"
          % (grp, len(q), q.none_rms.median(), q.runstep_rms.median(), q.ruvs1_rms.median(), q.ruvs2_rms.median(),
             q.ruvs3_rms.median(), q.poisson_rms.median()))
    print("   %s, total genes >= 2-fold apart: none %d · run step %d · RUVs k=1 %d · k=2 %d"
          % (grp, q.none_n2fold.sum(), q.runstep_n2fold.sum(), q.ruvs1_n2fold.sum(), q.ruvs2_n2fold.sum()))

print("\n2b. Leave a condition out: fitted on one condition's lysates, judged on the other's (k = 1 and run step)")
plus = [k for k in G if "plus_serum" in k]
for name, train in (("fit on no-serum + supe-to-KO (4), judge +serum", [k for k in G if k not in plus]),
                    ("fit on +serum (4), judge no-serum + supe-to-KO", plus)):
    tr = {k: G[k] for k in train}
    A, delta = fit(tr, 1)[0][E].values, run_step(tr)[E]
    out = []
    for L in (k for k in G if k not in train):
        libs = G[L]
        for i in range(len(libs)):
            for j in range(i + 1, len(libs)):
                a, b = libs[i], libs[j]
                d0 = (Y[b] - Y[a])[E]
                step = 0 if run[a] == run[b] else 1
                d1 = d0 - step * delta
                res = d0.values - A @ np.linalg.lstsq(A, d0.values, rcond=None)[0]
                out.append((np.sqrt((d0 ** 2).mean()), np.sqrt((d1 ** 2).mean()), np.sqrt((res ** 2).mean()),
                            (d0.abs() >= 1).sum(), (d1.abs() >= 1).sum(), (np.abs(res) >= 1).sum()))
    o = np.array(out)
    print("   %s: %d pairs; median RMS none %.3f · run step %.3f · RUVs k=1 %.3f; genes >= 2-fold apart %d · %d · %d"
          % (name, len(o), *np.median(o[:, :3], axis=0), *o[:, 3:].sum(axis=0).astype(int)))

# --- 3. factor 1 on all 80 libraries; stability; does it carry biology? ---
A1 = A_all[[0]]
W = scores(A1, S).iloc[0]
if W[run == "QL68PM"].mean() < W[run == "JXW36Q"].mean():
    A1, W = -A1, -W
lo = [np.corrcoef(fit({k: v for k, v in G.items() if k != L}, 1)[0][0][E], A1[0][E])[0, 1] for L in G]
print("\n3. Factor 1 (all eight lysates)")
print("   loadings refitted without each lysate, |r| with the full fit: min %.3f" % np.min(np.abs(lo)))
unt = [s for s in S if "untreated" in s]
grp = pd.Series(np.where(run == "JXW36Q", "run 1", np.where(stem.str.contains("untreated"), "run 2 untreated",
                                                            "run 2 treated")), index=S)
print("   scores relative to the mean of the four untreated libraries:")
Wu = W - W[unt].mean()
for g in ("run 1", "run 2 untreated", "run 2 treated"):
    x = Wu[grp == g]
    print("     %-16s n %2d  min %+.2f  median %+.2f  max %+.2f" % (g, len(x), x.min(), x.median(), x.max()))
br = [s for v in G.values() for s in v]
print("   the 20 aliquot libraries span %+.2f to %+.2f of that range" % (Wu[br].min(), Wu[br].max()))
r10 = pd.read_csv(R10, index_col=0)["score"].reindex(S)
print("   r with R10's axis score (Chat D, built from within-series blocks): %.3f" % np.corrcoef(W, r10)[0, 1])
meta = pd.read_csv(META).set_index("sample_id")["W_1"].reindex(S)
print("   r with the retired W_1: all 80 %.3f; within run 2 %.3f"
      % (np.corrcoef(W, meta)[0, 1], np.corrcoef(W[run == "QL68PM"], meta[run == "QL68PM"])[0, 1]))
x = pd.DataFrame({"run": run, "group": grp, "score_factor1": W, "score_vs_untreated": Wu, "r10_score": r10, "W_1": meta})
x.round(4).to_csv("library_scores.csv")
pd.DataFrame({"gene_name": host["gene_name"], "expressed": E, "loading_factor1": A1[0]}).round(6).to_csv(
    "ruvs_gene_loadings.csv")

print("   leakage test: share of a run-1 time course's 90-vs-0 change that lies along factor 1")
print("   (run-1 libraries sit together on the axis, so these differences are mostly biology)")
a = A1[0][E]
for s in ["WT_HAP1_infection_plus_serum", "WT_HAP1_infection_no_serum", "WT_infxn_supe_to_WT", "WT_infxn_supe_to_KO",
          "WT_BiCis_supe_to_WT", "WT_RLuc_supe_to_WT"]:
    v = (Y[s + "_90"] - Y[s + "_0"])[E]
    cos2 = (v @ a) ** 2 / ((v @ v) * (a @ a))
    print("     %-30s %.1f%%   (score difference %+.2f)" % (s, 100 * cos2, W[s + "_90"] - W[s + "_0"]))

# --- 4. what the correction does to the figure genes ---
fig = pd.read_csv(FIG)
names = host["gene_name"]
gid = {g: names[names == g].index[0] for g in PANEL}
assert all((names == g).sum() == 1 for g in PANEL)
ref = {gt: [s for s in unt if s.startswith(gt + "_")] for gt in ("WT", "KO")}
rows = []
for g in PANEL:
    f = fig[fig.gene == g].set_index("library")
    for s, gt in f["genotype_of_cells"].items():
        orig = Y.loc[gid[g], s] - Y.loc[gid[g], ref[gt]].mean()
        assert abs(orig - f.loc[s, "log2FC_vs_untreated_same_genotype"]) < 6e-4, (g, s)
        shift = -(W[s] - W[ref[gt]].mean()) * A1.loc[gid[g], 0]
        rows.append({"gene": g, "library": s, "run": run[s], "shown": f.loc[s, "shown_in_figure"], "log2FC_now": orig,
                     "change": shift, "log2FC_corrected": orig + shift})
Q = pd.DataFrame(rows)
Q.round(4).to_csv("panel_genes.csv", index=False)
print("\n4. The heatmap value (log2FC vs own-genotype untreated), the 12 genes x %d libraries; reproduced from counts"
      % Q.library.nunique())
print("   to 6e-4 of fig04_bulk_values.csv. Change on RUVs k = 1:")
t = Q.groupby("gene", sort=False).agg(loading=("gene", lambda z: A1.loc[gid[z.iloc[0]], 0]),
                                      median_abs=("change", lambda z: z.abs().median()),
                                      max_abs=("change", lambda z: z.abs().max()),
                                      run1_max=("change", lambda z: z[Q.loc[z.index, "run"] == "JXW36Q"].abs().max()))
print(t.round(2).to_string())

# --- 5. the 12 genes in the raw aliquot pairs, and the technical scatter left after correction ---
Rr = pd.concat([Y[v].sub(Y[v].mean(axis=1), axis=0) for v in G.values()], axis=1)
v1 = np.linalg.svd(Rr[E].values, full_matrices=False)[2][0]
df = sum(len(v) - 1 for v in G.values())
print("\n5. The 12 genes across the aliquots. 'direction' = aliquot pairs whose score differs by > 0.1 where the gene moves")
print("   the way its loading predicts. Technical SD = one library's scatter around its lysate, from the %d aliquot df" % df)
print("   (in-sample); 'after' removes factor 1 (1 df).")
for g in PANEL:
    i = gid[g]
    hit = tot = 0
    for v in G.values():
        for a in range(len(v)):
            for b in range(a + 1, len(v)):
                dw = W[v[b]] - W[v[a]]
                if abs(dw) > 0.1:
                    tot += 1
                    hit += np.sign(Y.loc[i, v[b]] - Y.loc[i, v[a]]) == np.sign(dw * A1.loc[i, 0])
    r_ = Rr.loc[i].values
    res = r_ - (r_ @ v1) * v1
    print("   %-5s loading %+.2f  direction %2d of %2d  technical SD before %.2f, after %.2f  (min reads %d)"
          % (g, A1.loc[i, 0], hit, tot, np.sqrt((r_ ** 2).sum() / df), np.sqrt((res ** 2).sum() / (df - 1)),
             C.loc[i, [s for v in G.values() for s in v]].min()))
