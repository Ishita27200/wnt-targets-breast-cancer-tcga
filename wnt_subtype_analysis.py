# =============================================================================
# Do generic WNT/CTNNB1 target genes track pathway activity or breast cancer
# subtype?  A quick look in TCGA-BRCA.
#
# HOW TO RUN
#   Open this file in VS Code. Each block starting with "# %%" is a cell.
#   Click "Run Cell" above each one (or Shift+Enter) and read the printout
#   before moving on. You can also run the whole thing from the terminal:
#       python wnt_subtype_analysis.py
#
# WHAT COMES OUT
#   data/      the two downloaded files (not pushed to GitHub, too big)
#   figures/   four PNG figures for the README
#   results/   CSV tables + summary.txt with every number you need for the email
# =============================================================================


# %% STEP 0 — Imports and settings
# -----------------------------------------------------------------------------
# pandas/numpy = tables and maths, scipy.stats = statistical tests,
# matplotlib/seaborn = plots, requests = downloading files.

import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns

# The project folder = the folder this script lives in.
try:
    PROJECT = Path(__file__).resolve().parent
except NameError:            # inside an interactive window __file__ doesn't exist
    PROJECT = Path.cwd()

DATA = PROJECT / "data"
FIG = PROJECT / "figures"
RES = PROJECT / "results"
for folder in (DATA, FIG, RES):
    folder.mkdir(exist_ok=True)

# Generic canonical WNT/CTNNB1 targets reported across many tissues.
# This is deliberately NOT a breast-specific list — that's the point of the test.
WNT_TARGETS = ["AXIN2", "LGR5", "NKD1", "NOTUM", "APCDD1", "LEF1",
               "TCF7", "SP5", "RNF43", "ZNRF3", "DKK1"]

SUBTYPE_ORDER = ["Basal", "Her2", "LumB", "LumA", "Normal"]   # PAM50 labels in Xena
MIN_GROUP_SIZE = 30      # only test correlations inside groups with >= 30 tumours
N_RANDOM = 1000          # number of random gene sets for the comparison
EXPRESSED_CUTOFF = 1.0   # log2(RSEM+1) > 1 counts as "expressed" in a sample
MIN_FRACTION_EXPRESSED = 0.5   # a gene must be expressed in >= 50% of tumours
RNG = np.random.default_rng(42)   # fixed seed so your numbers are reproducible

# Show figures on screen only when running interactively (VS Code cells).
INTERACTIVE = hasattr(sys, "ps1") or "ipykernel" in sys.modules
sns.set_theme(style="whitegrid", context="notebook")


def show_or_close():
    """Display the figure in VS Code, or just close it when run as a script."""
    if INTERACTIVE:
        plt.show()
    else:
        plt.close()


print("Project folder:", PROJECT)


# %% STEP 1 — Download the data from UCSC Xena
# -----------------------------------------------------------------------------
# Two files from the TCGA hub on UCSC Xena:
#   HiSeqV2              gene expression, log2(RSEM normalised count + 1),
#                        rows = genes, columns = samples
#   BRCA_clinicalMatrix  one row per sample, includes the PAM50 subtype call
#
# Xena has moved its downloads between hosts over the years, so we try a few
# addresses. If all fail, the error message tells you how to download by hand.

XENA_HOSTS = [
    "https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.BRCA.sampleMap%2F",
    "https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.BRCA.sampleMap/",
    "https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/",
]
FILES = {
    "HiSeqV2.gz": ["HiSeqV2.gz", "HiSeqV2"],
    "BRCA_clinicalMatrix": ["BRCA_clinicalMatrix"],
}


def download(local_name, remote_names):
    target = DATA / local_name
    if target.exists() and target.stat().st_size > 10_000:
        print(f"Already have {local_name} ({target.stat().st_size / 1e6:.1f} MB), skipping.")
        return
    for host in XENA_HOSTS:
        for remote in remote_names:
            url = host + remote
            try:
                print("Trying", url)
                with requests.get(url, stream=True, timeout=60) as r:
                    if r.status_code != 200:
                        continue
                    with open(target, "wb") as fh:
                        for chunk in r.iter_content(chunk_size=1 << 20):
                            fh.write(chunk)
                if target.stat().st_size > 10_000:
                    print(f"  saved {local_name} ({target.stat().st_size / 1e6:.1f} MB)")
                    return
            except requests.RequestException as err:
                print("  failed:", err)
    raise RuntimeError(
        f"Could not download {local_name}. Download it by hand instead:\n"
        "  1. Go to https://xenabrowser.net/datapages/?cohort=TCGA%20Breast%20Cancer%20(BRCA)\n"
        "  2. Open 'gene expression RNAseq > IlluminaHiSeq' (HiSeqV2) or 'phenotype > Phenotypes'\n"
        "     (BRCA_clinicalMatrix) and click the download link\n"
        f"  3. Save it in {DATA} as '{local_name}'"
    )


for local_name, remote_names in FILES.items():
    download(local_name, remote_names)


# %% STEP 2 — Load expression and subtype labels
# -----------------------------------------------------------------------------
# The expression file may or may not be gzipped depending on which link worked,
# so we check the first two bytes (gzip files always start with 1f 8b).

expr_path = DATA / "HiSeqV2.gz"
with open(expr_path, "rb") as fh:
    is_gzip = fh.read(2) == b"\x1f\x8b"
expr = pd.read_csv(expr_path, sep="\t", index_col=0,
                   compression="gzip" if is_gzip else None)
expr = expr[~expr.index.duplicated()]          # safety: one row per gene
print("Expression matrix:", expr.shape[0], "genes x", expr.shape[1], "samples")

clin = pd.read_csv(DATA / "BRCA_clinicalMatrix", sep="\t", index_col=0, low_memory=False)
print("Clinical table:", clin.shape[0], "samples x", clin.shape[1], "columns")

# PAM50Call_RNAseq = PAM50 subtype called from the RNA-seq data itself,
# which matches the expression data we're using.
pam50 = clin["PAM50Call_RNAseq"]


# %% STEP 3 — Separate tumours from normal tissue and attach subtypes
# -----------------------------------------------------------------------------
# A TCGA barcode looks like TCGA-A1-A0SB-01. The 4th part is the sample
# type: 01 = primary tumour, 11 = normal tissue next to the tumour.

sample_type = pd.Series({s: s.split("-")[3][:2] if s.count("-") >= 3 else ""
                         for s in expr.columns})
tumour_ids = sample_type[sample_type == "01"].index
normal_ids = sample_type[sample_type == "11"].index

subtype = pam50.reindex(tumour_ids)
subtype = subtype[subtype.isin(SUBTYPE_ORDER)]      # drops tumours with no call
tumour_ids = subtype.index

tum = expr[tumour_ids]
norm = expr[normal_ids]

print(f"Primary tumours with a PAM50 call: {len(tumour_ids)}")
print(f"Normal-adjacent samples:          {len(normal_ids)}")
print("\nTumours per subtype:")
print(subtype.value_counts().reindex(SUBTYPE_ORDER))

# Keep only subtypes that actually have tumours, in the usual order.
SUBTYPE_ORDER = [s for s in SUBTYPE_ORDER if (subtype == s).sum() > 0]


# %% STEP 4 — Check that the WNT target genes are present and expressed
# -----------------------------------------------------------------------------
# A gene that is almost never detected adds only noise to a score, so we drop
# genes expressed in fewer than half of the tumours. Look at this table: it is
# worth one sentence in your README either way.

missing = [g for g in WNT_TARGETS if g not in expr.index]
present = [g for g in WNT_TARGETS if g in expr.index]
if missing:
    print("Not in the expression matrix:", missing)

gene_check = pd.DataFrame({
    "median_log2": tum.loc[present].median(axis=1),
    "fraction_expressed": (tum.loc[present] > EXPRESSED_CUTOFF).mean(axis=1),
}).round(2)
gene_check["kept"] = gene_check["fraction_expressed"] >= MIN_FRACTION_EXPRESSED
print(gene_check.sort_values("fraction_expressed", ascending=False))
gene_check.to_csv(RES / "wnt_gene_check.csv")

genes = gene_check.index[gene_check["kept"]].tolist()
print(f"\nUsing {len(genes)} genes for the score:", genes)

# The same filter defines the pool of "ordinary expressed genes" that random
# gene sets are drawn from in Step 7, so the comparison is fair.
expressed = (tum > EXPRESSED_CUTOFF).mean(axis=1) >= MIN_FRACTION_EXPRESSED
varies = tum.std(axis=1) > 0
pool = tum.index[expressed & varies].difference(genes)
print(f"Random-set pool: {len(pool)} expressed genes")


# %% STEP 5 — Build a simple WNT score per tumour
# -----------------------------------------------------------------------------
# For each gene: z-score across tumours (how far above/below the average tumour
# it is, in standard deviations). The score = mean z across genes.
# Normal samples are scaled with the TUMOUR mean and SD so they sit on the same axis.

mu = tum.loc[genes].mean(axis=1)
sd = tum.loc[genes].std(axis=1)
z_tum = tum.loc[genes].sub(mu, axis=0).div(sd, axis=0)
z_norm = norm.loc[genes].sub(mu, axis=0).div(sd, axis=0)

scores = pd.concat([
    pd.DataFrame({"score": z_tum.mean(axis=0), "group": subtype}),
    pd.DataFrame({"score": z_norm.mean(axis=0), "group": "Normal-adjacent"}),
])
scores.to_csv(RES / "wnt_scores_per_sample.csv")
print(scores.groupby("group")["score"].describe().round(2))


# %% STEP 6 — Does the score differ by subtype?
# -----------------------------------------------------------------------------
# Kruskal-Wallis: do the five subtypes come from the same distribution?
# Eta squared: the share of variation in the score explained by subtype alone
# (0 = none, 1 = all). This is the single most useful number for the email.

tum_scores = scores.loc[tumour_ids]
groups = [tum_scores.loc[tum_scores.group == s, "score"] for s in SUBTYPE_ORDER]
kw_stat, kw_p = stats.kruskal(*groups)

grand_mean = tum_scores["score"].mean()
ss_between = sum(len(g) * (g.mean() - grand_mean) ** 2 for g in groups)
ss_total = ((tum_scores["score"] - grand_mean) ** 2).sum()
eta_sq = ss_between / ss_total

medians = tum_scores.groupby("group")["score"].median().reindex(SUBTYPE_ORDER)
basal = tum_scores.loc[tum_scores.group == "Basal", "score"]
luma = tum_scores.loc[tum_scores.group == "LumA", "score"]
mw_stat, mw_p = stats.mannwhitneyu(basal, luma)              # Basal vs LumA

print(f"Kruskal-Wallis across subtypes: H = {kw_stat:.1f}, p = {kw_p:.2e}")
print(f"Share of score variation explained by subtype (eta^2): {eta_sq:.2f}")
print(f"Basal vs LumA: p = {mw_p:.2e}")
print("Median score per subtype:\n", medians.round(2))

# Figure 1 — score by subtype, normal-adjacent tissue as reference
order = SUBTYPE_ORDER + ["Normal-adjacent"]
# PAM50 "Normal" means normal-LIKE tumours, which is easy to confuse with
# normal tissue, so the axis labels spell it out.
display_names = {"Normal": "Normal-like\n(tumour)", "Normal-adjacent": "Adjacent\nnormal tissue"}
fig, ax = plt.subplots(figsize=(7.5, 4.5))
sns.boxplot(data=scores, x="group", y="score", order=order, color="#cfd8e3",
            showfliers=False, ax=ax)
sns.stripplot(data=scores, x="group", y="score", order=order, size=2,
              alpha=0.35, color="#2b4c7e", ax=ax)
ax.axhline(0, color="grey", lw=0.8, ls="--")
ax.set_xticks(range(len(order)), [display_names.get(g, g) for g in order])
ax.set(xlabel="", ylabel="WNT target score (mean z)",
       title=f"Generic WNT target score by PAM50 subtype (TCGA-BRCA)\n"
             f"subtype explains {eta_sq:.0%} of score variation")
plt.tight_layout()
plt.savefig(FIG / "fig1_score_by_subtype.png", dpi=200)
show_or_close()

# Figure 2 — which genes drive the subtype differences?
gene_by_subtype = z_tum.T.groupby(subtype).median().T[SUBTYPE_ORDER]
fig, ax = plt.subplots(figsize=(6, 0.4 * len(genes) + 1.5))
sns.heatmap(gene_by_subtype, cmap="vlag", center=0, annot=True, fmt=".1f",
            cbar_kws={"label": "median z"}, ax=ax)
ax.set(xlabel="", ylabel="", title="Median expression (z) of each target gene by subtype")
plt.tight_layout()
plt.savefig(FIG / "fig2_genes_by_subtype.png", dpi=200)
show_or_close()
gene_by_subtype.round(2).to_csv(RES / "gene_median_z_by_subtype.csv")


# %% STEP 7 — The real test: do the genes move together WITHIN a subtype?
# -----------------------------------------------------------------------------
# If the genes report on one pathway, they should rise and fall together even
# among tumours of the same subtype. If they only correlate because Basal
# tumours are high on all of them and LumA low, the "coherence" is mostly subtype.
#
# Coherence = mean Spearman correlation between every pair of the WNT genes.
# For each group we compare it to 1,000 random sets of the same number of
# ordinary expressed genes. Spearman = Pearson on ranks, so we rank once per
# group and reuse those ranks for all 1,000 random sets (much faster).
#
# "All tumours, subtype removed" subtracts each subtype's average from every gene
# before correlating, i.e. it asks the within-subtype question across all tumours.

def mean_pairwise(rank_matrix):
    """Mean of the off-diagonal correlations between rows of a ranked matrix."""
    c = np.corrcoef(rank_matrix)
    return c[~np.eye(len(c), dtype=bool)].mean()


def coherence_test(matrix):
    """matrix: genes x samples. Returns observed WNT coherence and the random null."""
    wnt_ranks = matrix.loc[genes].rank(axis=1).to_numpy()
    pool_ranks = matrix.loc[pool].rank(axis=1).to_numpy()
    observed = mean_pairwise(wnt_ranks)
    null = np.array([
        mean_pairwise(pool_ranks[RNG.choice(len(pool_ranks), len(genes), replace=False)])
        for _ in range(N_RANDOM)
    ])
    return observed, null


test_groups = {"All tumours": tum.loc[genes + list(pool)]}
centred = tum.loc[genes + list(pool)]
centred = centred - centred.T.groupby(subtype).transform("mean").T
test_groups["All tumours, subtype removed"] = centred
for s in SUBTYPE_ORDER:
    ids = subtype.index[subtype == s]
    if len(ids) >= MIN_GROUP_SIZE:
        test_groups[f"{s} only"] = tum.loc[genes + list(pool), ids]

rows, nulls = [], {}
for name, matrix in test_groups.items():
    observed, null = coherence_test(matrix)
    nulls[name] = (observed, null)
    rows.append({
        "group": name,
        "n_tumours": matrix.shape[1],
        "wnt_mean_r": observed,
        "random_median_r": np.median(null),
        "random_95th_r": np.percentile(null, 95),
        "empirical_p": (1 + (null >= observed).sum()) / (1 + N_RANDOM),
    })
    print(f"{name:32s} n={matrix.shape[1]:4d}  WNT r={observed:.2f}  "
          f"random median={np.median(null):.2f}  p={rows[-1]['empirical_p']:.3f}")

coherence = pd.DataFrame(rows).round(3)
coherence.to_csv(RES / "coherence_vs_random.csv", index=False)

# Figure 3 — correlation heatmaps: all tumours vs one subtype
compare_to = "Basal only" if "Basal only" in test_groups else list(test_groups)[2]
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
for ax, name in zip(axes, ["All tumours", compare_to]):
    corr = test_groups[name].loc[genes].T.corr(method="spearman")
    sns.heatmap(corr, cmap="vlag", vmin=-1, vmax=1, annot=True, fmt=".2f",
                annot_kws={"size": 7}, square=True, cbar=ax is axes[1], ax=ax)
    ax.set_title(f"{name} (mean r = {nulls[name][0]:.2f})")
    ax.set_xlabel("")
    ax.set_ylabel("")
plt.tight_layout()
plt.savefig(FIG / "fig3_correlation_all_vs_subtype.png", dpi=200)
show_or_close()

# Figure 4 — WNT coherence (red line) against random gene sets, per group
n = len(nulls)
cols = 3
fig, axes = plt.subplots(int(np.ceil(n / cols)), cols, figsize=(12, 3.2 * np.ceil(n / cols)),
                         squeeze=False, sharex=True)
# Same x-axis everywhere, so the panels can be compared at a glance.
all_vals = np.concatenate([np.append(null, obs) for obs, null in nulls.values()])
bins = np.linspace(all_vals.min() - 0.02, all_vals.max() + 0.02, 80)
for ax, (name, (observed, null)) in zip(axes.flat, nulls.items()):
    ax.hist(null, bins=bins, color="#8fa3bf")
    ax.axvline(observed, color="#c0392b", lw=2)
    ax.set_title(f"{name} (WNT r = {observed:.2f})", fontsize=10)
    ax.set_xlabel("mean pairwise Spearman r")
    ax.tick_params(labelbottom=True)
for ax in list(axes.flat)[n:]:
    ax.axis("off")
fig.suptitle("WNT target coherence (red) vs 1,000 random gene sets (grey)", y=1.0)
plt.tight_layout()
plt.savefig(FIG / "fig4_coherence_vs_random.png", dpi=200, bbox_inches="tight")
show_or_close()


# %% STEP 8 — Write every key number into one summary file
# -----------------------------------------------------------------------------
# Open results/summary.txt after this runs. The README and the email both come
# from these numbers, so nothing gets typed from memory.

all_r = coherence.set_index("group")
lines = [
    "TCGA-BRCA generic WNT target score: summary",
    "=" * 50,
    f"Tumours analysed: {len(tumour_ids)} (normal-adjacent: {len(normal_ids)})",
    f"Genes in score ({len(genes)}): {', '.join(genes)}",
    f"Genes dropped (low expression): {', '.join(gene_check.index[~gene_check.kept]) or 'none'}",
    f"Genes missing from matrix: {', '.join(missing) or 'none'}",
    "",
    "Score by subtype",
    f"  Kruskal-Wallis H = {kw_stat:.1f}, p = {kw_p:.2e}",
    f"  Subtype explains {eta_sq:.0%} of score variation (eta^2 = {eta_sq:.2f})",
    "  Median score: " + ", ".join(f"{s} {v:.2f}" for s, v in medians.items()),
    f"  Basal vs LumA Mann-Whitney p = {mw_p:.2e}",
    "",
    "Coherence (mean pairwise Spearman r of the WNT genes vs random sets)",
]
for g, r in all_r.iterrows():
    lines.append(f"  {g:32s} n={int(r.n_tumours):4d}  WNT r={r.wnt_mean_r:.2f}  "
                 f"random median={r.random_median_r:.2f}  random 95th={r.random_95th_r:.2f}  "
                 f"p={r.empirical_p:.3f}")
summary = "\n".join(lines)
(RES / "summary.txt").write_text(summary)
print(summary)
