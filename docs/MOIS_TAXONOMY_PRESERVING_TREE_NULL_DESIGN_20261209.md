# MOIS × CHUN × turnover: taxonomy-preserving tree-position nulls (2026-12-09)

Retrospective continuation of [signed lineage transfer](MOIS_SIGNED_LINEAGE_TRANSFER_RESULTS_20261209.md). Its positive branch-kernel increments over variance-scaled taxonomy do not establish that the actual mapping between species and phylogenetic positions is necessary. The new comparison fixes the previous strict donor-label task and changes only the assignment of tree positions. Script commit 65333a9c9088a4fe0cfb7cdef669b8657d6d4ae8, workflow commit 33d04ba34f524736dfe60f0839e709383e48e0e9. Choices fixed before opening these new outputs, but previous related results are known.

## Fixed frame and replay

Use the same exact TPL backbone tips (732 strict perianth and 1,149 inclusive text), source labels, native incidences, 7,574/10,700 geographic edges, five lags and 76/135 common origin-directions. Strict donor training excludes WCVP accepted identities present in target sectors or their five-cell endpoint buffers. Confirm all 12 donor fold counts and previous 120 scalar means, and reproduce the 60 prior strict-donor model losses (3 models x 5 representations x 2 supports x 2 cohorts) by the centered dual form of the original ridge fit. All folds use the same realization of a random tree mapping per draw; no outcome tuning.

## Nulls

1. **within_genus_family:** exchange tree positions of species within source genus × TPL family. Keeps source-genus and family membership at every tree position; tests additional information in the within-stratum assignment.
2. **equal_size_genus_blocks:** additionally exchange entire equally sized genus × family blocks within the same TPL family, with random species assignments within exchanged blocks. Preserve family assignments and the genus equivalence partition, including group sizes, across tree positions. Source genera split across TPL families cannot exchange blocks. This disrupts assignment of genera to their relative tree positions while retaining the unlabeled tree and taxonomic partition. It does not assume that all source genera are monophyletic.

For both nulls, branch covariance is permuted in both dimensions. The real identity, genus and family kernels, biological observations and training/evaluation masks stay unchanged. Same unlabelled topology and branch lengths, not new simulated evolutionary histories. Verify that the family labels and genus equivalence relation are preserved. Record moved tips, possible exchanges, distinct permutations, actual relative covariance change and changed cross-covariance entries between target and donor tips. Some permutations of sister tips may have little or no numerical effect; non-rejection of a restricted null is not proof of absence.

## Comparison and scope

199 independent uniform draws of the permitted permutations per null and cohort; fixed seeds 20261209 and 20261210. Training-only kernel normalization and ridge .01; reference is the same variance-scaled taxonomy model as before. Predict signed geographic proportions and enforce identical zero-sum/TV constraints. Compare pooled real-tree MSE to null-tree MSE with a tie-conservative one-sided Monte Carlo rank (1 + count(null MSE <= observed MSE + 1e-14))/(199+1). Report null central ranges, mean gains and observed-minus-null gains. Holm adjustment across eight primary all-pair four-colour cohort × source × null tests. Other resolutions and common-anchor results are descriptive. These are conditional exchangeability diagnostics on existing data, not independent geographic replication, new phylogenetic uncertainty draws, molecular mechanisms or evidence of causality. Tree permutation does not control all geography/clade correlations or measurement bias. No new claim of convergence or universal evolutionary memory. Original MOIS v0.14 and frozen CHUN/turnover manuscripts remain unchanged.

[Code](../scripts/analysis/mois_taxonomy_preserving_tree_null_20261209.py) · [workflow](../.github/workflows/mois-taxonomy-preserving-tree-null-20261209.yml) · [run 48314137162](https://github.com/zuizui0223/mois/actions/runs/48314137162). Results require completed run evidence.

## Synthetic fixture correction

Initial run 48314137162 stopped before any source retrieval because the synthetic donor subset was entirely within one family, yielding zero family-kernel variance. Commit a84b47bbbe95fed007b304c423f6865096b25152 changes only the synthetic fixture to include both simulated families and updates its target-label firewall check. Corrected run [48314336383](https://github.com/zuizui0223/mois/actions/runs/48314336383). No biological model, input, threshold, permutation count or seed was changed.

## Completed

Corrected run 48314336383 succeeded, with 60 strict donor MSE replays and 796 randomized mappings. [Full results](MOIS_TAXONOMY_PRESERVING_TREE_NULL_RESULTS_20261209.md) and [log-derived receipt](../results/source_receipts/mois_taxonomy_preserving_tree_null_20261209_log_receipt.json). Both text block-null tests pass Holm8 (.040); no within-genus/family test passes. No outcome-driven changes.
