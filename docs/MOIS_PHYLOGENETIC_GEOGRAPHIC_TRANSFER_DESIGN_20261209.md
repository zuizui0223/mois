# MOIS × turnover: Does branch turnover add geographical prediction beyond species and taxonomy? (2026-12-09)

Retrospective follow-up of the completed [exact TPL bridge](MOIS_CROSSREPO_PHYLOGENETIC_MEMORY_RESULTS_20261209.md) and [nested resolution study](MOIS_CHUN_NESTED_COLOUR_RESOLUTION_RESULTS_20261209.md). Existing marginal correlations of branch-weighted dissimilarity with colour TV exceeded species-TV correlations in all 20 summaries; they do not establish incremental prediction. This design tests the latter on the same source data. The code and workflow were committed before reading this run's outcomes (388987f8e2166b42c8670cb1b981799afb908533, comment-only correction ca2aeb32d533d655842047995a8f6757cf49b5c9; workflow 891d48cff80b792791b7fc99b993fd03d1a6d5e5). This is not an independent prospective validation.

## Fixed biological frame

Primary explicit petal/corolla pool: 732 exact backbone tips, 135,405 native incidences and 2,381 eligible 100-km cells. Overlapping generic-flower sensitivity: 1,149 tips, 198,135 incidences and 3,069 cells. Same 20-key and 100-parent-key thresholds, same positive cardinal within-sector pairs at 100, 200, 500, 1,000, 2,000 projected km, common origin-directions sensitivity 76 and 135. Reconstruct original membership and source digests and replay all earlier mean TV and branch contrasts. TPL backbone fixed as in turnover; no new grafts. Photo2/4/8 and text2/4 are unchanged; primary outcome four-class magnitude for each source. Other resolutions are descriptive sensitivities. No independent fine text labels.

## Prediction models

The response is the scalar total variation of two observed colour-proportion vectors. It is not the direction of a composition change or prediction of unknown species labels. Each edge is one evaluation row; all models use the same edges and labels. Four fixed designs:

- Geometry: species TV and squared TV, log(1+100T) and its square (T is squared membership-vector difference), log projected lag and square, species-TV × log-lag, mean log endpoint richness, absolute log-richness ratio and grid-axis indicator.
- Taxonomy: geometry + genus and family TV, each with square and interactions with species TV and log-lag.
- Phylogeny: geometry + normalized branch-weighted TV with the same four-term expansion.
- Taxonomy+phylogeny: geometry + both taxonomic and branch features.

Training-only centering/scaling, unpenalized intercept, ridge 0.01 per standardized slope. Clip all predictions to the algebraically valid [0, species TV] interval. No outcome-based tuning. Compare branch over geometry and branch over taxonomy as the two key nested loss contrasts. Taxonomy over geometry and taxonomy over branch are contextual comparisons. The two four-colour label sources are primary; do not select a preferred resolution based on results. MSE is pooled over evaluated edges (not over species or independent sectors). Lag-specific and sector-specific losses are recorded.

## Geographic withholding and conditional uncertainty

Leave one of six coordinate sectors out, with no shared endpoint cell in training and target sets. Repeat with a 5-cell square (500 projected km) buffer around every target endpoint; exclude training edges if either endpoint is in the buffer. Longitude wraps across 348 grid indices. Guarded and unguarded evaluation rows stay identical; the training support can change. Known distributions, tree and taxon identity are predictors; species can recur between sectors. This is geographic prediction of observed colour differences, **not** withholding species traits or demonstrating independent species-level or independent geographical-source transfer. Test outcomes and test-cell labels do not enter model fitting, but labels of the same species can occur indirectly in training edge outcomes.

Use 4,999 crossed endpoint-block multiplier draws, each distinct projected 500-km block receiving one exponential(1) weight; an edge is weighted by the product of its two endpoint block weights, using a single weight when both endpoints are in one block. Shared draws across models and label sources within an evaluation panel. This is a fixed-loss dependence stress test, not refit uncertainty or a confidence interval based on independent regions. Common-anchor sensitivity evaluates the same fitted predictions on a restricted edge panel; it does not refit only on common anchors. No multiplicity-adjusted significance tests. Do not interpret a gain as independent selection, causal evolutionary mediation, or evidence of functional equivalence.

[Code](../scripts/analysis/mois_phylogenetic_geographic_transfer_20261209.py) · [workflow](../.github/workflows/mois-phylogenetic-geographic-transfer-20261209.yml) · [run 48306672003](https://github.com/zuizui0223/mois/actions/runs/48306672003). New empirical outcomes must be taken from completed run evidence, not inferred from prior correlations. MOIS v0.14 and the frozen CHUN/turnover manuscripts remain unchanged.

## Preflight correction before biological analysis

Initial run [48306672003](https://github.com/zuizui0223/mois/actions/runs/48306672003) stopped at the synthetic self-test: pandas attribute `e.T` transposed the whole frame rather than accessing the column named `T`. No source retrieval or biological fitting occurred. Commit 72dcb89297bce133457f6c296a67c3cc79f273e8 uses explicit column indexing `e["T"]`; no biological design, feature definition, threshold, or model tuning changed. Corrected run [48306927393](https://github.com/zuizui0223/mois/actions/runs/48306927393).

## Completion

Corrected run 48306927393 completed successfully. See [full results](MOIS_PHYLOGENETIC_GEOGRAPHIC_TRANSFER_RESULTS_20261209.md) and [log-derived numeric receipt](../results/source_receipts/mois_phylogenetic_geographic_transfer_20261209_log_receipt.json). All 120 prior aggregate values replayed exactly. No thresholds or predictor choices changed after outcome opening.
