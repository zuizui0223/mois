# MOIS: WCVP accepted-identity guard and spatial loss audit (2026-12-08)

Completed 8 December 2026. [Workflow run 48074314661](https://github.com/zuizui0223/mois/actions/runs/48074314661) and job 147505120175 succeeded, including original input digest checks, replay and artifact upload. [Artifact 16174516461](https://github.com/zuizui0223/mois/actions/runs/48074314661/artifacts/16174516461) is 6,486 bytes; GitHub reports ZIP SHA256 a229d18ccbac3a26c2ae83bd0ee6cbc60c952d1482034b0c15b48a0835e2486b. The result receipt was recovered from the successful job log, not independently downloaded and byte-verified in this turn; [log-derived receipt](../results/source_receipts/mois_bhl_accepted_identity_guard_20261208_log_receipt.json) preserves its numeric values and per-CSV digests. The archived original four reference/threshold combinations and all 12 original CSV hashes were checked in the workflow. See [analysis code](../scripts/analysis/mois_bhl_accepted_identity_guard_20261208.py) and [workflow](../.github/workflows/mois-bhl-accepted-identity-guard-20261208.yml).

## 1 | Accepted identity rather than source-key separation

We reconstructed the frozen native membership and joined the original WCVP accepted plant-name ID mapping. The complete native pool contains 34,781 source keys representing 34,749 uniquely matched WCVP accepted IDs. For each matched cohort and each evaluable sector, we held the same targets, labels, equal-key cell weights, four-category palette and smoothing parameters as S15. Three training masks were compared: (1) original source-key exclusion, (2) exclusion of every source key whose WCVP accepted ID was represented anywhere in the matched target sector, and (3) a stricter exclusion of every training key whose WCVP accepted ID was represented anywhere in the entire parent native catalogue in the target sector, including cells not eligible for evaluation. Source-key separation and the corresponding accepted-ID separation were asserted. All 46 archived sector-loss rows were replayed, with maximum absolute discrepancy 1.9013e-15. These are comparisons of the same data, not independent biological replications.

| Cohort | Matched keys | Accepted IDs | IDs represented by multiple matched keys | Eligible cells | Original sector-loss rows replayed |
|---|---:|---:|---:|---:|---:|
| explicit_perianth_20 | 1129 | 1129 | 0 | 2987 | 12 |
| explicit_perianth_50 | 1129 | 1129 | 0 | 1044 | 10 |
| include_generic_flower_20 | 1732 | 1732 | 0 | 3707 | 12 |
| include_generic_flower_50 | 1732 | 1732 | 0 | 1724 | 12 |

Across 23 cohort-sector combinations (overlapping sensitivity cohorts), the original training/test accepted-ID overlap was zero. Both added guards excluded zero additional training keys, including the guard based on the entire parent catalogue. Every pooled gain remained exactly unchanged; all matched-pool identities were unique. This closes the specific WCVP synonym-split concern for the botanical-text comparison, conditional on the frozen WCVP mapping. It does not authenticate all taxonomic names independently, validate all occurrence records, or eliminate other sources of measurement, selection or geographic dependence. The full9 parent catalogue still has source-key collisions; its previously disclosed limitations remain.

## 2 | Spatial resampling of the fixed prediction losses

We recomputed cell-level squared losses under the three training masks. We resampled 5×5 projected 100-km cell blocks, split by coordinate sector, with replacement within each sector (9,999 draws; seed 20261208). The same block draws were used for all label sources and training masks within a cohort. Gains were recomputed as one minus the ratio of the summed genus and global losses in each draw. The intervals below are the central 95% conditional fixed-loss resampling ranges, not confidence intervals incorporating refitting, cross-fold dependence, taxonomic uncertainty, source-label uncertainty or the selection of evaluation taxa. No hypothesis tests of source difference, full9 growth or environmental effects were added. The three masks produced identical gains and conditional ranges, so the table reports the strictest parent-identity mask only.

| Cohort | Label source | Cells | Sector-specific 500-km blocks | Pooled gain | Conditional 95% range | Improved sectors / eligible |
|---|---|---:|---:|---:|---:|---:|
| explicit_perianth_20 | photo | 2987 | 459 | 13.08% | 10.66–15.53% | 6/6 |
| explicit_perianth_20 | external | 2987 | 459 | 15.65% | 13.39–18.01% | 6/6 |
| explicit_perianth_50 | photo | 1044 | 203 | 7.73% | 4.61–10.78% | 4/5 |
| explicit_perianth_50 | external | 1044 | 203 | 14.24% | 11.13–17.22% | 5/5 |
| include_generic_flower_20 | photo | 3707 | 526 | 9.96% | 8.13–11.79% | 6/6 |
| include_generic_flower_20 | external | 3707 | 526 | 12.60% | 10.74–14.53% | 6/6 |
| include_generic_flower_50 | photo | 1724 | 315 | 7.86% | 5.94–9.70% | 5/6 |
| include_generic_flower_50 | external | 1724 | 315 | 11.62% | 9.88–13.31% | 4/6 |

In the primary cohort, the fixed-loss ranges are above zero for both sources (photo 10.66–15.53%; text 13.39–18.01%). This supports the stability of the conditional composition-prediction gain to this spatial reweighting, not a formal significance test based on independent held-out regions or an inference that one information source is more accurate. The negative sector-level sensitivities in S15 remain; the stricter reference has sparse geographic support. There is no added spatial buffer between the coordinate sectors and no new test of the contrast-growth statistic. No original labels, target memberships, or figures were altered.

Current manuscript: [v0.13](../manuscript/MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v013_20261208.md); [Supporting Information v0.13](../manuscript/MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v013_20261208.md).
