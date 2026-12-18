# MOIS v0.4 supporting addendum — Colour diversity conditional on richness and shared species

2026-12-03. Continues the all-colour v0.4 draft at edb8e4fb59514d4acbaae49ae9896f4a0a8644c0. The original main text and supporting information are preserved. Intended placement: new supporting section S2f and Figure S2; not a new independent confirmation or submission.

## Question and fixed inputs

How much additional geographical variation in colour diversity remains after conditioning on the recorded species memberships, richness, taxonomic composition and geographic affinities? Use the exact native incidence NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and environmental archive SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Same 34,781 species keys, 2,271,852 distinct incidences, 5,389 original evaluation cells and 6,944 within-sector rook-neighbour pairs as v0.4. All edges independently reproduced by relational joins. Complete climate available in 5,388 cells and all 6,944 edges. Seven-colour sensitivity first removes observed white and bronze keys (11,811 remaining); the retained richness and membership are fixed exactly, minimum 11 keys. Unlike the earlier stochastic reclosure of nine-colour simulations, labels cannot move into/out of the retained palette. Mean adjacent Jaccard overlap .454562 (full9) and .452250 (seven).

## Exact diversity measures and nulls

Within-cell alpha is the probability that two distinct species keys sampled without replacement have different labels: A_c = (n_c^2 - sum_k n_ck^2)/(n_c(n_c-1)). This adjusts the finite-richness bias of the with-replacement Simpson contrast, not detection, species completeness or true richness. Equal-cell means are used.

For edge i,j with membership weights w_cs=1/n_c for recorded members and 0 otherwise, T_ij = sum_s (w_is-w_js)^2 = 1/n_i + 1/n_j - 2 shared_ij/(n_i*n_j). Let Q_ij = ||p_i-p_j||^2 for observed colour proportions. The beta diagnostic is sum Q / sum T, not a conventional bounded beta-diversity index or explained variance. The global fixed-count permutation expectation for A and Q/T is identically N/(N-1)*(1-sum_k p_k^2) because the weights for the signed edge difference sum to zero. This controls shared species and finite label counts explicitly.

Three whole-key exchangeability nulls preserve observed colour counts globally, by genus, or by genus x original full native footprint bands (1,2–5,6–20,21–100,101+) x dominant geographic sector (>=65% of incidences; otherwise mixed). One draw per key is shared across all cells and all sectors. Each of six palette/model combinations uses 999 draws, total 5,994. Strict full9: 15,824 strata, 3,638 mixed strata and 19,111 mobile keys; strict seven: 6,452 strata, 1,037 mixed and 4,443 mobile keys. Analytic finite-population expectations for alpha and beta derived from within-stratum covariance; independently computed using explicit off-diagonal covariance corrections. Shannon and adjacent JS are additional pooled diagnostics. All nulls use observed labels to define stratum counts, not out-of-sample geographic predictions.

Four joint tests per palette/model compare the centered six-sector profiles of alpha and beta, and joint temperature/precipitation slopes for each endpoint. Alpha OLS uses sector indicators, log richness and absolute latitude; beta WLS uses weights T, sector indicators, log mean richness, Jaccard, mean absolute latitude and mean climate. Beta climate predictors are absolute adjacent differences in temperature and log1p annual precipitation. Standardize climate predictors on the fixed design. Joint statistic is max absolute standardized deviation from analytic expectation, ranked against synchronized draws; Holm4 within each model/palette. Strict full9 is principal diagnostic, seven and simpler nulls sensitivity/descriptive. Marginal slopes and pooled endpoint p values are exploratory; no claim of independent confirmation or project-wide correction.

## Results

| Palette | Statistic | Observed | Global expectation | Genus expectation | Genus/width/affinity expectation |
|---|---|---:|---:|---:|---:|
| Full9 | Mean alpha | .569750 | .636741 | .596221 | .574515 |
| Full9 | Beta per membership contrast | .689221 | .636741 | .679565 | .678316 |
| Seven | Mean alpha | .608571 | .690389 | .620845 | .611131 |
| Seven | Beta per membership contrast | .677486 | .690389 | .683857 | .671768 |

The gap in alpha under the global shuffle diminishes from -6.6991 to -0.4765 percentage points (full9), and from -8.1818 to -0.2560 points (seven). This is arithmetic agreement under progressively constrained observed-count nulls, not a causal decomposition. Strict full9 beta is 1.0161 times its expectation (p=.253), seven 1.0085 (p=.515). Strict full9 alpha nominal pooled p=.025, Shannon deficit .014060 nats nominal p=.006; seven alpha p=.241, Shannon p=.121. Do not hide these small full9 deficits, but they are exploratory and do not persist in the fixed seven palette. Observed full9 adjacent JS .004092661 versus strict expectation .004023932 (p=.187); seven .010741 versus .010657 (p=.569).

Full9 alpha sector means range from .539381 (Asia/Oceania east north) to .651516 (Asia/Oceania east south). Corresponding strict-null means .544377 and .646293. The observed precipitation slope for full9 alpha is -.034133 per SD log rain versus strict expectation -.030347, residual -.003786 (marginal p=.028). Seven alpha temperature slope -.030479 versus -.029158; seven alpha precipitation slope +.001374 versus +.001813. These are associational comparisons.

| Joint diagnostic | Full9 global Holm4 | Full9 genus Holm4 | Full9 strict raw p / Holm4 | Seven strict raw p / Holm4 |
|---|---:|---:|---:|---:|
| Alpha geographic profile | .004 | .004 | .052 / .208 | .439 / .878 |
| Beta geographic profile | .004 | .044 | .311 / .622 | .067 / .201 |
| Alpha climate | .004 | .004 | .057 / .208 | .936 / .936 |
| Beta adjacent climate differences | .004 | .044 | .643 / .643 | .025 / .100 |

Seven strict beta precipitation-difference coefficient .019864 versus .005665 null, excess .014199 (nominal marginal p=.016); joint beta climate p=.025, Holm4=.100. Preserve as exploratory, not an independently demonstrated environmental-filtering effect. No strict-null primary family passes Holm4. These nulls preserve realized geographic ranges and observed label counts and may therefore retain outcomes of ecological filtering or evolutionary history. Lack of robust residual is not evidence that those mechanisms are absent, nor an equivalence test. Conditional seven also has fewer mobile keys and different retained richness. All six geographic sectors are coordinate subdivisions, not formal realms.

## Integration and limitations

This result strengthens the interpretation of the v0.4 shared-species realization: both within-cell label diversity and membership-normalized between-cell contrast can be reconstructed substantially by conditioning on taxonomic and geographic trait representation. It adds an exact finite-richness/shared-membership baseline, separate from the previous held-out probability model. The positive transfer results remain important because the conditional nulls are NOT predictions for unknown labels. No claims of neutral evolution, adaptive advantages, causal environment filtering, true floral diversity or independently authenticated petal colour. Source measurement and geographic sampling remain limiting. Richness correction concerns pairs of documented species; it does not standardize record effort or guarantee a representative flora.

Figure S2 shows observed pooled alpha and beta contrasts versus the three nulls, with 2.5–97.5% permutation quantiles. Main text v0.4 unchanged; use this addendum rather than increasing the number of main figures.

## Reproducibility

Actual local run; first streaming invocation was rejected before execution, then all six synchronous analyses completed. Independent direct per-stratum covariance calculations, relational edge construction, weighted least squares, permutation ranks and Holm replay passed: 14,968 checked arithmetic outputs, maximum discrepancy 2.739e-14. The verifier recomputed all 5,389 cells and 6,944 edges for each of six designs; no new original polygon overlay or CI rerun.

Archive MOIS_membership_conditioned_diversity_20261203.zip, 1,030,989 bytes, SHA256 7401b549358a73213668eb8b56688e1946c15efd7ebab3451cd36fb69858bd6c; 39 manifest entries verified. Executed analysis.py SHA256 5128dd45fc97d54545a31f49808d02ad845bf10be9b19cf2d7a8aeac8dd6b4de; verify.py 0606a28c391525f30358e31dac3a3a2d08f711c81a3c0d19ee984fbd16a8c72d. Includes aggregate CSVs, 5,994 aggregate permutation rows, scripts, receipts, verification and supplementary PNG/SVG. Figure lettering/axis overlap corrected after visual review. No species identifiers, raw occurrence rows, photos, private records, outside biological databases, main merge or submission. Draft v0.4 source preserved; addendum recorded on its existing draft PR branch.
