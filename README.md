# Generic WNT/CTNNB1 target genes in breast cancer: pathway activity or subtype?

A short analysis of TCGA-BRCA asking whether a score built from generic WNT/CTNNB1 target genes reflects WNT pathway activity, or mostly reflects PAM50 subtype.

## Why

WNT/CTNNB1 target genes are known to differ between tissues, and basal-like breast tumours express several reported WNT targets at higher levels than luminal tumours. If a target-gene score mostly separates subtypes, it can look like a WNT readout without being one. The test here: do the target genes still rise and fall together *within* a subtype?

## Data

- Expression: TCGA-BRCA RNA-seq (`HiSeqV2`, log2(RSEM + 1)), UCSC Xena
- Subtypes: `PAM50Call_RNAseq` from `BRCA_clinicalMatrix`, UCSC Xena
- 844 primary tumours with a PAM50 call (Basal 141, Her2 67, LumB 192, LumA 421, Normal-like 23), 114 adjacent normal samples

## Method

1. Generic WNT targets: AXIN2, LGR5, NKD1, NOTUM, APCDD1, LEF1, TCF7, SP5, RNF43, ZNRF3, DKK1. Genes expressed (log2 > 1) in fewer than 50% of tumours would be dropped; all 11 passed.
2. Score = mean z-score of the remaining genes per tumour.
3. Score compared across PAM50 subtypes (Kruskal–Wallis; share of variance explained by subtype).
4. Coherence = mean pairwise Spearman correlation between the target genes, in all tumours, within each subtype, and across all tumours after removing subtype means. Each is compared with 1,000 random sets of the same number of expressed genes.

## Findings

1. **The averaged score barely separates subtypes.** Subtype explains 7% of the variation in the score (eta² = 0.07). Medians range only from −0.15 (LumB) to 0.25 (Normal-like), with Basal at −0.04.
2. **That's because the genes move in opposite directions.** In Basal tumours, AXIN2, LEF1, SP5 and RNF43 are the lowest of any subtype (median z −0.6 to −1.0), while TCF7, DKK1 and LGR5 are among the highest (0.4 to 0.6). Averaging them cancels the difference out.
3. **Across all tumours the genes form two opposing groups, not one set.** LGR5, NKD1, NOTUM, APCDD1, TCF7 and DKK1 correlate with each other (Spearman r up to 0.36), AXIN2, RNF43 and ZNRF3 correlate with each other (0.17 to 0.28), and DKK1 is negatively correlated with the second group (−0.18 to −0.23). Overall coherence is therefore low: mean r = 0.07 vs 0.01 for random gene sets (95th percentile 0.06, p = 0.039).
4. **Basal-like tumours are where the genes hang together best.** Within Basal tumours, mean r = 0.11 (p = 0.001 vs random), with AXIN2 tracking APCDD1 (0.44), NKD1 (0.40) and LEF1 (0.34). LumA is borderline (r = 0.08, p = 0.024); Her2 and LumB are not distinguishable from random sets.

**Takeaway:** a generic WNT target list doesn't behave as a single readout in bulk breast tumours, which is a good argument for selecting target genes from breast tissue itself.

![Score by subtype](figures/fig1_score_by_subtype.png)
![Target genes by subtype](figures/fig2_genes_by_subtype.png)
![Correlation: all tumours vs one subtype](figures/fig3_correlation_all_vs_subtype.png)
![Coherence vs random gene sets](figures/fig4_coherence_vs_random.png)

## Limitations

- Bulk tumour RNA includes stromal and immune cells, which also express some WNT targets. TCF7 and LEF1 in particular are T-cell transcription factors, and TCF7 is highest in Normal-like tumours, which contain more non-tumour tissue.
- The gene list is generic, not breast-specific, which is the point of the test but also its limit.
- One cohort, RNA only, and no direct measure of CTNNB1 activity to compare against.
- Random gene sets are not matched to the WNT genes on expression level.

## Run it

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python wnt_subtype_analysis.py
```

The script downloads both files from UCSC Xena into `data/` (about 200 MB) and writes figures to `figures/` and numbers to `results/summary.txt`.
