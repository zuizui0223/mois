# MOIS × turnover × CHUN: completed exact-backbone phylogenetic bridge (2026-12-09)

The [cross-scale integration design](MOIS_CHUN_TURNOVER_CROSS_SCALE_BRIDGE_20261209.md) is now linked to an actual completed analysis. [Run 48281613247](https://github.com/zuizui0223/mois/actions/runs/48281613247) and job 148225397270 succeeded. The TPL tree and metadata are exactly the fixed turnover backbone from V.PhyloMaker2 commit 7af3fb5152f691af2e4ec9d5e2e467d1b50505e9 (Jin & Qian 2022, DOI 10.1016/j.pld.2022.05.005). Both RDA Git blob hashes, original 74,529 tips and 149,000 edges, branch lengths and metadata identity were checked. No grafted tips added by this analysis. Existing megatree may itself contain inferred placements. This is a source-specific retrospective bridge; no changes to turnover's closed BIEN programme, CHUN's frozen papers or original MOIS labels.

## Exact name support

| Cohort | Native matched keys before tree | Exact tree matches | Families represented | Native incidences | Eligible geographic cells |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 1129 | 732 (64.84%) | 114 | 135405 | 2381 |
| generic_flower | 1732 | 1149 (66.34%) | 157 | 198135 | 3069 |

The 20-key geographic threshold is applied to tree-matched keys; cells also require >=100 parent native keys. Exact source binomials (underscore normalization only) change the sampled species and geographic support; missing tree tips are not evidence of absent flora. Families used for temporal memory require >=20 matched tips and variable broad labels in both sources, resulting in 9 and 12 families respectively. The two cohorts overlap.

## Family-specific memory and genus-conditioned expectations

All unordered within-family pairs; Spearman correlation between patristic distance and 0/1 four-colour mismatch. This is the same rank-correlation convention as turnover, but not the same trait metric or identical family/trait sample. Equal-family mean; 999 within-family synchronized whole-label shuffles and 999 within-genus shuffles; one-sided upper-tail Monte Carlo ranks are descriptive retrospective diagnostics, not corrected project-wide significance. Within-genus exchangeability can be very restricted, particularly for genera with one tip or one state; effective mobility has not been quantified in this run. No separate test of differences in family slopes.

| Cohort | Label source | Families/tips | Mean rho | Positive families | Family shuffle p | Genus-shuffle mean rho | Observed-minus-genus expectation | Genus shuffle p |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | photo | 9/318 | 0.114 | 5/9 | 0.001 | 0.115 | -0.001 | 0.539 |
| explicit_perianth | external | 9/318 | 0.139 | 9/9 | 0.001 | 0.140 | -0.001 | 0.668 |
| generic_flower | photo | 12/565 | 0.071 | 7/12 | 0.002 | 0.065 | +0.006 | 0.026 |
| generic_flower | external | 12/565 | 0.110 | 8/12 | 0.001 | 0.111 | -0.001 | 0.572 |

The primary two sources show positive family-mean gradients versus random family label assignments, but their genus-conditioned excess is close to zero. The generic-flower photo residual is positive (+.00613, unadjusted p=.026), not reproduced by text (p=.572). This does not prove there is no finer phylogenetic signal. The restricted genus null retains the observed genus-specific colour frequencies and underlying tree geometry. Family-level differences are descriptive; Ranunculaceae contributes a strong effect, but primary leave-one-family-out means remain positive (photo minimum .056, text .089).

| Primary family | Tips | Source genera | Photo rho | Text rho |
|---|---:|---:|---:|---:|
| Asteraceae | 30 | 23 | +0.106 | +0.180 |
| Boraginaceae | 28 | 22 | -0.007 | +0.009 |
| Brassicaceae | 41 | 24 | -0.009 | +0.004 |
| Ericaceae | 20 | 12 | -0.004 | +0.061 |
| Fabaceae | 72 | 41 | +0.081 | +0.098 |
| Lamiaceae | 44 | 30 | +0.102 | +0.048 |
| Ranunculaceae | 21 | 4 | +0.575 | +0.537 |
| Rosaceae | 36 | 15 | +0.197 | +0.304 |
| Rubiaceae | 26 | 23 | -0.017 | +0.009 |

## Geographic branch composition and colour turnover

Normalized branch-length-weighted difference of species-incidence masses, with branches common to all matched tips omitted. This is weighted-UniFrac-like and not the same metric as the species and colour TV. It is not an algebraic ordering theorem between all three metrics. All eligible same-sector axial pairs at projected grid offsets; endpoints vary. The primary matched support:

| Lag km | Pairs | Species TV | Branch-weighted TV | Photo colour TV | Botanical-text colour TV |
|---:|---:|---:|---:|---:|---:|
| 100 | 2594 | 0.297 | 0.182 | 0.058 | 0.073 |
| 200 | 1998 | 0.347 | 0.209 | 0.063 | 0.079 |
| 500 | 1414 | 0.452 | 0.266 | 0.073 | 0.092 |
| 1000 | 1041 | 0.559 | 0.324 | 0.086 | 0.108 |
| 2000 | 527 | 0.670 | 0.387 | 0.106 | 0.117 |

Across both cohorts, both label sources and all five lags (20 summaries), marginal rank correlations of branch-weighted TV with colour TV exceed those of species TV with colour TV. These are paired descriptive correlations, not adjusted associations independent of species turnover or a direct test of the difference. At 2,000 km the primary mean species TV is .6705, branch-weighted TV .3870, photo colour TV .1062 and text colour TV .1172. The small categorical contrasts do not prove functional equivalence, and sharing a colour between distant taxa does not identify independent convergent origins.

## Noncongeneric phylogenetic donors

Each sector withholds accepted identities in the full parent native catalogue. On the same tree-supported target cells, noncongeneric donor weights exp(-patristic path length/50) are fixed, with five global-prior pseudocounts; the combined model uses this phylogenetic prior as the five-pseudocount genus prior. No tuning or independent validation of this fixed scale. Relative pooled MSE gain compared with global prior or genus-only prior:

| Cohort | Label source | Cells | Genus vs global | Noncongeneric phylogeny vs global | Genus+phylogeny vs genus |
|---|---|---:|---:|---:|---:|
| explicit_perianth | photo | 2381 | 11.60% | 4.21% | 3.69% |
| explicit_perianth | external | 2381 | 15.43% | -0.47% | -2.51% |
| generic_flower | photo | 3069 | 13.11% | 18.30% | 16.36% |
| generic_flower | external | 3069 | 15.99% | 16.36% | 13.53% |

Genus transfer remains positive in all four. The primary photo model gains a modest 3.69% after genus; text worsens 2.51%. In the more inclusive cohort, the fixed noncongeneric prior improves both sources over genus (16.36%, 13.53%). The additional cross-genus information is cohort-dependent; the four results have no new uncertainty intervals and the two references overlap.

## Three-programme interpretation

- turnover: the visible floral trait, like its continuous traits, has heterogeneous family-level memory gradients. The new four-class categorical measure cannot be quantitatively ranked against the BIEN 201-system distribution without a calibrated common design. Original general time-space programme HOLD is unchanged.
- CHUN: different biological representations can retain different phylogenetic information. Petunieae's nested expression result is within a separate 47-taxon molecular source. MOIS shows conditional genus organization at coarse visible-colour resolution, not direct molecular memory or a demonstrated genotype-to-geography mechanism.
- MOIS: species and branch composition vary more strongly than the coarse colour composition in the selected data. Genus identity is a recurring predictive baseline, and the extra phylogenetic signal depends on the selected representation/cohort. This is the geographical layer of the common information-retention question, not proof of a universal hierarchy or the direction of causal evolution.

A proper next CHUN-linked test uses an identical tip/pair cohort and nested white/nonwhite, four-class and finer photographic states, retaining label-frequency controls and explicit support. No resolution comparison or molecular data join was run here. A proper next turnover-linked test compares branch-versus-species predictions of the same geographical colour contrasts with paired spatial uncertainty and null expectations, rather than ranking marginal correlations. Do not merge the three papers solely on these results.

## Reproducibility

[Analysis script](../scripts/analysis/mois_crossrepo_phylogenetic_memory_20261209.py), [workflow](../.github/workflows/mois-crossrepo-phylogenetic-memory-20261209.yml), commits 2338d2552a4153f76a0be784edd5f9046e3f3272 and 308f103844628146c58b88ba934b29effc449c91. [Artifact 16271936969](https://github.com/zuizui0223/mois/actions/runs/48281613247/artifacts/16271936969) reported ZIP digest sha256:5667339541965fdd5cbe83905bb6ee6daf2d0cee9eef2d7681710911eb1dc2de, 10954 bytes. The [log-derived receipt](../results/source_receipts/mois_crossrepo_phylogenetic_memory_20261209_log_receipt.json) contains exact emitted numeric summaries and output CSV digests. 24 pooled-gain and family-summary arithmetic checks pass, max absolute error 4.07660e-17. Artifact not separately downloaded/byte-verified in this turn. No manuscript v0.14 rewrite, no main merge, and no changes to the other two repositories.
