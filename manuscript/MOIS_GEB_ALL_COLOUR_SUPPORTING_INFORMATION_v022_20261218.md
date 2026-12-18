# MOIS v0.22 — Supporting Information

Companion to [MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v022_20261218.md](MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v022_20261218.md), 18 December 2026. [S34](#s34) examines colour definitions and the expanded perianth cohort. [S33](#s33) reports the paired label audit and exploratory rainfall sensitivity analysis. Sections S1–S32 preserve the dated [v0.20 record](MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v020_20261211.md). Earlier statements about untested source differences refer to those analyses. The paired contrasts below compare sources within cohorts. We did not formally compare the two cohorts.

The primary response is full9. Fixed7 removes observed white/bronze keys before constructing memberships; conditional7 prediction recloses original held-out probability vectors. Eight-category repeat-cohort prediction is fitted separately. These estimands are not interchangeable. Q is a squared compositional contrast; Q/T is its membership-normalized diagnostic; signed-error loss and mean JS amplitude answer different questions. The original analyses are conditional on photographic labels and documented species membership; S15 adds NLP-derived botanical-text labels on a selected matched subset. Neither source is expert-authenticated flower-image truth. Four-class source substitution, eight-class repeat-cohort fitting, full9, fixed7 and conditional7 have different populations or estimands.

## S1 | Analysis populations and fixed boundaries
| Population | Count | Use |
|---|---:|---|
| Frozen COLXR/GBIF catalogue with representative photo9 label | 37,104 source keys | Taxonomic and colour crosswalk |
| Keys with usable global GBIF records | 36,758 | Global source support |
| Strict-native-recorded keys | 34,781 | Species-level analysis |
| Strict-native incidences | 2,271,852 | Species key once per 100-km EPSG:6933 cell |
| Strict-native records | 179,284,871 | Record weighting, not abundance |
| Nonempty strict-native cells | 9,195 | Full incidence/record accounting |
| Native cells with >=100 keys | 5,389 | Fixed cell transfer evaluation |
| Held-out species-sector rows | 44,382 | Repeated keys possible across six folds |
| Complete-environment native cells with >=100 keys | 5,388 | Historical slope diagnostic |
| Native keys eligible for 50-record rarefaction | 27,715 | Matched sensitivity |
| BHL petal/corolla matched-name single-class agreement pool | 1,177 names | Before native filtering; S15 |
| BHL petal/corolla matched native pool | 1,129 keys; 175,115 incidences | Full matched footprint before cell thresholds; S15 |
| BHL petal/corolla evaluation cells, >=20 matched keys and >=100 parent keys | 2,987 | Identical photograph/text memberships; S15 |

The 18,577-cell source table includes cells with zero eligible strict-native incidence. Neither it nor the 5,389 evaluation cells constitute a global flora census. Source occurrence records were filtered on accepted key/binomial, Plantae, presence, coordinate validity, severe geospatial flags and uncertainty <=50 km where known. WCVP exact-name matches supply TDWG3 regional native status, not local wildness. Source keys and accepted WCVP IDs are different taxonomic units; the 468 excess strict-native incidences and 242 conflicting taxon-cell hue groups are disclosed rather than silently collapsed. The earlier signed cell-count reconstruction is exact. The completed BHL workflow subsequently replayed the frozen TDWG3 assignment and recovered its original strict/moderate coverage and all native totals (S15); this is consistency verification, not an independent validation of biological nativeness. Earlier 309,439/313,535/350,399-photo studies used distinct, partly overlapping photographic populations; do not sum their sample sizes or treat their estimates as independent replications of the current native-incidence study. The 93.2-million-photo opportunity registry is not a count of measured flowers.

## S2 | Transfer and representation sensitivity
The primary analysis is full nine-label composition, geographic colour variation, and all nine representation and rarefaction contrasts, not pigment concentration. Binary white diagnostics are secondary and are not extrapolated to other labels. No hue-conditioned exclusion is used in the main models. Each source key is held out entirely from training if present in a target sector; test range membership is known. Probability averaging across each cell is the definition of predicted composition. Training congeneric smoothing uses five pseudo-observations allocated by training-only global frequencies (global half-count per label), with no-congener fallback. Sector and key holdouts do not establish transfer to new taxonomic clades; environmental averages and recorded footprint use known ranges. The six geographic sectors have already been inspected repeatedly.

| Outcome | Baseline | Comparison | Result |
|---|---|---|---|
| Species log loss | Global prior 1.4060757 | Genus 1.3050649 | 7.18% reduction, six sectors improve |
| Nine-label cell MSE | Global prior .001384916 | Genus .001061335 | 23.36% reduction, six sectors improve |
| Centered within-sector MSE | Global prior | Genus | 24.58% reduction |
| Nine-label cell MSE | Global prior | All four blocks .000783914 | 43.40% reduction, one sector worsens relative to global |
| White cell MSE | Genus+modern environment .004806051 | +record count .003381928 | 29.63% reduction |
| White cell MSE | Count+50-record support flag .003147052 | +rarefied width .003047740 | 3.16% incremental reduction |
| White cell MSE | Count+rarefied width .003047740 | +LGM .003896167 | 27.84% increase |
| Equal-cell white representation | Incidence weighted within cells | Record weighted within cells | +.995608 pp, interval [.704518,1.293858] |

Rarefaction count-specific results are not interchangeable: 20, 50 and 100-record eligible sets differ; the common support flags ensure paired comparisons use the same model/evaluation frame. White cell improvements after count are -0.03%, +3.16%, +3.94%, respectively. Genus-only expected incidence white fraction is 59.8160% versus observed 62.3390%; this arithmetic contrast does not identify a causal genus pathway. The sampling-consensus-single cohort contains 2,555 native-recorded keys with 86 mixed-colour genera for the within-genus width comparison, and its interval spans both directions. The 74-cell consensus-only transfer sensitivity is highly selected. Bronze exclusion changes the within-cell density contrast from positive to negative. Neither sensitivity is evidence that all remaining labels are authentic petal colours.

### S2.1 | All-colour geographic diversity and conditional transfer

Source: MOIS_ALL_COLOUR_ASSEMBLAGE_20261202.md at df30f94e14f890db9d3d38ae5ed9d313d27c3258 and MOIS_all_colour_assemblage_20261202.zip SHA256 c0d9069992a44542283aa011fc063a02b30215e32d52c96e4479794191d1674c. The previously archived figure-generation script verifies the signed original grid counts and independently computes geographic Shannon/JS decomposition. All restricted compositions have positive denominator in the same 5,389 cells; no cell changes or new model fits.

| Palette | Mean cell H (nats) | H of equal-cell mixture | Geographic JS | Within sectors | Between sectors |
|---|---:|---:|---:|---:|---:|
| All nine | 1.228349 | 1.265449 | .037100 | 79.7429% | 20.2571% |
| Without white | 1.498973 | 1.577578 | .078605 | 85.3641% | 14.6359% |
| Without bronze | 1.033323 | 1.067163 | .033839 | 81.4382% | 18.5618% |
| Without both | 1.273920 | 1.353554 | .079634 | 85.6520% | 14.3480% |

For full9, within-sector and between-sector contributions are .029584918 and .007515438 nats. Conditional7 contributions are .068208327 and .011425954. Entropy differences exactly match the direct weighted KL calculations. This is equal-cell descriptive geographic composition divergence, not species turnover or a statistical test of the importance of latitude, dispersal or environmental processes. Sector labels are six coordinate subdivisions. The retained denominators for conditional8 without white, conditional8 without bronze and conditional7 can be as low as 21, 80 and 11 keys. Category number and denominator change across palettes; do not interpret absolute entropy differences across palettes as increased biological diversity. No adjustment for finite retained species richness or colour classification error.

| Palette | Genus gain | Modern environment gain | Genus+modern gain | All blocks gain | All-block improvement sectors |
|---|---:|---:|---:|---:|---:|
| Full9 | 23.36% | 22.76% | 39.64% | 43.40% | 5/6 |
| Nonwhite8 | 23.96% | 20.56% | 40.62% | 37.96% | 6/6 |
| Nonbronze8 | 28.04% | 8.36% | 35.24% | 36.53% | 5/6 |
| Conditional7 | 28.47% | 19.16% | 40.43% | 45.74% | 6/6 |

All gains compare fixed held-out predictions to the global prior reclosed to the same palette. Full per-hue, sector, Shapley, rarefaction and representation tables accompany figures. Mean marginal gain across 24 addition orders can be negative; retain negative historical allocation for nonwhite8 and nonbronze8. No new validation data.

### S2.2 | White-focused historical and observation-process sensitivities (formerly main results)

White share = 56.4187% by key, 62.3390% by spatial incidence, 69.0384% by record. Exact incidence-to-record decomposition: +6.6994 pp = +3.1816 between-cell weights +3.5178 within-cell reweighting. Equal-cell difference +.995608 pp, strict genus/breadth/affinity/climate null expected +.975607 pp (p=.895). Same cell/genus count contrast +3.49%, genus interval includes zero; bronze-excluded -1.85%, conditional-null p=.533 for original contrast. No general colour-specific recording or abundance advantage inferred.

Base (genus + modern environment) white MSE .0048060513, +LGM .0041223468, +raw footprint .0033178514, +record count .0033819284, +count+raw footprint .0034169799. With common 50-record support flag, count .0031470517; count+rarefied footprint .0030477396; count+rarefied footprint+LGM .0038961671. Small additional rarefied footprint information and no consistent independent historical increment in this white-specific endpoint. The historical temperature slope +1.727460 pp per SD, strict-null residual +.055235 pp p=.782. These are secondary diagnostic findings on previously reused folds; no causal mediation claim, no inference about all colours from this white endpoint.

### S2.3 | All-category representation and four-block attribution

The following source tables extend the preceding summary, without replacing the original populations or extrapolating white-specific effects to other colours.

### Actual executed data analysis
Only existing MOIS data. Reconstructed the native join using the previously archived alternative decoder/region map; exact native NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103. Verified five prior archive digests and available internal manifests. Independent pandas one-to-one join reproduces all nine record totals. 34,781 source species keys, 2,271,852 distinct native key-cell incidences, 179,284,871 records. Same known-range, geographic/species-held-out predictions on 5,389 cells from the previous 16-model four-block analysis. No new model fitting or independent outer validation.

| Label | Keys | Species % | Incidence % | Record % | Mean occupied cells |
|---|---:|---:|---:|---:|---:|
| White |19623|56.4187|62.3390|69.0384|72.17|
| Yellow |6039|17.3629|17.5595|18.2379|66.06|
| Orange |236|.6785|.4768|.2582|45.90|
| Red |1144|3.2892|2.0267|.9242|40.25|
| Pink |1502|4.3184|2.8360|1.8546|42.90|
| Magenta |498|1.4318|.9239|.6306|42.15|
| Purple |1192|3.4272|2.6583|2.6953|50.67|
| Blue |1200|3.4502|3.2560|2.8873|61.64|
| Bronze |3347|9.6231|7.9240|3.4735|53.79|

All nine genus-expected incidence fractions, between-/within-cell reweighting terms and equal-cell contrasts computed. These are exact accounting of recorded representation, not true distribution area or abundance. Native-status joins and photo9 labels retain previous limitations.

### Beyond white: transfer of conditional colour composition
Renormalize both observed and previously fitted predicted vectors within each retained palette, on the SAME 5,389 cells. This is an evaluation-only sensitivity, not retraining after excluding colour-labelled species. Relative cell MSE reduction versus the training-only global prior of the corresponding renormalized palette:

| Palette | Genus only | Genus+modern climate+vegetation | Full (adds LGM) | Full improved sectors |
|---|---:|---:|---:|---:|
| Nine labels |23.36%|39.64%|43.40%|5/6|
| Nonwhite 8 |23.96%|40.62%|37.96%|6/6|
| Nonbronze 8 |28.04%|35.24%|36.53%|5/6|
| Exclude white and bronze (7) |28.47%|40.43%|45.74%|6/6|

Genus alone improves all six sectors under each palette. Full-model relative gain for conditional nonwhite8: 37.96%, fixed-prediction 500-km-block bootstrap interval 32.07–43.19%; conditional7: 45.74%, 42.59–48.69% (10,000 resamples, 618 blocks). The mean marginal attribution from all 24 addition orders is not causal variance partition: for nonwhite8, genus 58.86%, modern climate 28.43%, vegetation 14.94%, LGM -2.24%; conditional7: 47.29%, 17.26%, 13.83%, 21.62%. Historical contribution is palette-dependent, not a universal predictor.

Per-hue squared error in original nine-category predictions, relative to corresponding global prior: full-model gain white +48.06%, yellow +30.42%, orange +12.04%, red +71.35%, pink +39.74%, magenta +17.38%, purple +32.37%, blue -27.57%, bronze +41.51%. Genus-only improves all nine pooled hue errors. These are descriptive relative gains against different baseline errors, not comparative causal effects or tests of pigment adaptation. Blue is an informative exception, not evidence of a particular blue-specific mechanism.

### Exploratory record-number-standardized footprint
For each label versus all other labels, within-genus contrast of log(1+expected occupied cells), computed by exact record rarefaction. At 50 records (27,715 eligible keys), transformed contrasts: white +4.59%, yellow +3.40%, orange +0.16%, red -6.45%, pink -9.44%, magenta -16.10%, purple -4.50%, blue +4.54%, bronze -4.73%. Marginal 95% genus-bootstrap intervals include zero for orange and blue; the nine contrasts are overlapping, exploratory and not simultaneously corrected. All nine raw and 20/50/100 record estimates provided; consensus-single-only sample is sparse, no orange/magenta support for contrasts and wide intervals in other labels. Rarefaction equalizes record number, not spatial observation effort. These are not direct tests of dispersal or habitat specialization.

### Design
Extends the existing November 29 transfer comparison without adding external biological data or changing the photo9 catalogue. Frozen native incidence NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693: 2,271,852 distinct species-cell pairs, 34,781 native species, 5,389 evaluated 100km cells with >=100 species. Environment ZIP 14397855889 SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. 12,295 complete environment cells; 34,773 species with environment. Same six coordinate-sector/species holdouts (every target-sector species excluded entirely from training; 44,382 held-out species-sector rows). Known occurrence assemblages and range-mean covariates, not prediction of new ranges. No new taxonomy/phenotype validation. Four blocks: genus prior; modern temperature and log precipitation; NPP, NDVI and log woody biomass; LGM-to-present temperature/log precipitation change. Complete-cell rule shared across models. All 16 subsets per sector, 84 fitted ridge multinomial models plus 12 offset-only cases; same training-only scaling, leave-one-out training genus prior, alpha=5, ridge .01, missing standardized environment set to zero. All six previous pooled models reproduced exactly. Shapley values are predictive loss reductions averaged over all 24 addition orders, not causal contributions or explained variance. Ten thousand cluster bootstrap resamples conditional on fixed predictions (6,416 genera or 618 500km blocks), not model refits or independent regions.

### Main results

| Metric | Global baseline | Full model | Shapley shares genus / modern climate / vegetation / LGM |
|---|---:|---:|---|
| Species logloss | 1.4060757166 | 1.2995886298 | 92.74 / 3.97 / 2.37 / 0.91% |
| Cell nine-colour MSE | .0013849156123 | .0007839138760 | 50.50 / 18.73 / 21.92 / 8.85% |
| Cell white MSE | .0079362333893 | .0041223467692 | 38.60 / 13.21 / 23.26 / 24.93% |

Cell nine-colour Shapley gains in units of MSE x 1000, genus .303505 [.268927,.340504], modern climate .112568 [.083054,.143124], vegetation .131761 [.115244,.148110], LGM .053168 [.022024,.083530]. Species LGM attribution .000974 [-.001591,.002997]. Conditional nonwhite8 LGM attribution -.00002914 [-.00025482,.00018587]. These are conditional percentile intervals.

#### Historical climate
Adding LGM change last reduces nine-colour cell MSE by 6.22% (.000052019 gain [.000032708,.000072302]), white MSE by 14.23% (.000683704 [.000477057,.000898366]), but increases conditional nonwhite MSE by 4.48% (uncertain). White's gain exceeds total gain summed over all nine colours; yellow/blue/bronze offset it. LGM addition improves nine-colour MSE in 3/6 sectors and worsens 3/6; equal-sector gain 3.87%. White improves in 4/6 sectors, equal-sector gain 10.27%; North America white improvement 50.98%. Shapley LGM allocation: mean sector error squared +.000072560; centered within-sector MSE -.000019392, net +.000053168. Positive aggregate information is primarily regional mean prediction, not a universal local gradient. Not evidence of specific refugia, historical adaptation or causal climate legacy.

#### Vegetation
Vegetation alone reduces nine-colour cell MSE 29.70%, but adding it last to genus+modern climate+LGM increases MSE by 1.80%; loss reduction -.000013889 [-.000019776,-.000008066]. Genus+modern climate+LGM has .0007700253 MSE versus .0007839139 for all blocks. Positive average attribution and negative last-block contribution indicate overlap/model dependence, not a unique independent vegetation effect. Do not select the best outer-evaluation model post hoc without new evaluation.

Source records: [all-colour analysis](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/docs/MOIS_ALL_COLOUR_ASSEMBLAGE_20261202.md) (blob 7ef55c44b258c31f210325e04ccf915004e86d5e) and [four-block analysis](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/docs/MOIS_MACRO_FOUR_BLOCK_ATTRIBUTION_20261202.md) (blob 0eb2835bfc0599d4e5979560ec990bfab57f5840).

## S3 | Multiscale turnover and conditional expectations

Source record: [MOIS_TRAIT_TURNOVER_SCALE_SYNTHESIS_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/docs/MOIS_TRAIT_TURNOVER_SCALE_SYNTHESIS_20261204.md) (blob SHA 86bcff6a84b5b7c1adac82f96f5b3fcfbff2ceef). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

### Sources and support
Verified the original archive MOIS_turnover_across_scales_20261204.zip SHA256 4ff84b40a958f025b889199b489dbf2c0a807c2a0117a1e4711e97f720c7446c and all 14 manifest member digests. Its receipt pins native_pairs.npz b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693, membership-conditioned archive 7401b549358a73213668eb8b56688e1946c15efd7ebab3451cd36fb69858bd6c and four-block prediction archive 6322e3f7cdc73c37f038e3190468992b67c90be5f84a79024af256507cfedc45. Same 34,781 native-recorded source keys, 2,271,852 incidences, 5,389 cells with at least 100 keys. No new original GEOS overlay. Projected EPSG:6933 cardinal lags, not geodesic distance bins. All same-sector horizontal/vertical positive-direction pairs: 6,944 / 5,787 / 4,404 / 3,338 / 1,908 at 100 / 200 / 500 / 1,000 / 2,000 km respectively (22,381 pairs). Fixed anchor-direction sensitivity: 366 combinations with valid endpoints at every lag, counts 37/2/182/55/47/43 in six sectors. The common support is geographically imbalanced. Pairs, anchor cells and species recur. Full9 and fixed7 (remove observed white and bronze keys before forming membership; 11,811 retained, minimum 11 per cell). Fixed7 is not the conditional7 held-out prediction, which instead recloses original nine-category predictions without using observed target labels to select prediction keys.

### Exact map from species composition to categorical trait composition
For normalized equal-species memberships a and b, define d=a-b. L is the one-hot K-by-S label matrix. TV(a,b)=sum |d_s|/2=1-m/max(n_i,n_j), with m shared species keys. By triangle inequality TV(La,Lb)<=TV(a,b). A more explicit identity: for label k let P_k=sum of positive d_s in k and M_k=sum of absolute negative d_s in k. Then TV(a,b)-TV(La,Lb)=sum_k min(P_k,M_k). This is cancellation of opposing species membership changes within a category. The inequality is algebraic and expected for any partition of species, not itself a new ecological finding or proof of functional redundancy. Observed magnitude and departure from a composition-preserving null are empirical.

T=sum d_s^2=1/n_i+1/n_j-2m/(n_i*n_j); Q=||Ld||^2. Under global fixed-count exchangeability, E(Q)=T*N/(N-1)*(1-||p||^2) where N is catalogue size and p its global category frequencies. Under independent observed-count permutations within strata g, let D_g=sum of d_s within g, N_g stratum size, p_g observed hue frequencies, v_g=1-||p_g||^2. E(Q)=||sum_g D_g p_g||^2 + sum_{g:N_g>1} [v_g*N_g/(N_g-1)]*[sum_{s in g}d_s^2-D_g^2/N_g]. Singleton strata contribute deterministic means and zero variance. This separates squared expected composition contrast and finite-count uncertainty. It does not identify causal drivers. Strict strata are genus × original native footprint bands × dominant geographic affinity as in membership-conditioned diversity; observed label counts preserved in target cells' species pool, so this is not prediction of unknown labels. Primary 999 globally synchronized draws for each palette (1,998 total), maxT across five lags in each design.

### Original distance-specific results
| Projected lag km | Pairs | Full9 species TV | Full9 colour TV | Full9 observed/strict Q | Full9 maxT p | Fixed7 observed/strict Q |
|---:|---:|---:|---:|---:|---:|---:|
|100|6944|.467331|.043699|1.016077|.601|1.008512|
|200|5787|.542389|.050189|1.049926|.014|1.037088|
|500|4404|.652056|.060035|1.082119|.010|1.048382|
|1000|3338|.744966|.072376|1.128929|.001|1.054350|
|2000|1908|.830694|.084920|1.113990|.013|1.067943|

Full9 ratio of sums colour TV / species TV .0921–.1022 across all-pair lags; fixed7 .1520–.1671. This is not a causal estimate of functional redundancy. Strict family p across five lags: pooled all-pair full9=.001, fixed7=.021; equal-sector .002/.023; matched-anchor pooled .052/.224, equal-sector .078/.404. Q/T is a membership-normalized squared contrast, not a bounded diversity index. Broad excess is sensitive to support; not a universal distance threshold.

### New aggregate synthesis
Let delta denote 2000 km minus 100 km of the pair-mean Q. Exact identity: delta Q = delta E_global + delta(E_strict - E_global) + delta(Q - E_strict). The three terms are expected increase from known membership geometry plus global label counts, additional expectation from the strict observed-count stratification, and residual. These are nested arithmetic contrasts, not explained variance or causal contributions.

| Palette/cohort | Global expectation | Additional stratified expectation | Residual | Total strict expectation |
|---|---:|---:|---:|---:|
| Full9 all pairs |33.6218%|52.8883%|13.4899%|86.5101%|
| Full9 matched |32.6063%|54.3243%|13.0694%|86.9306%|
| Fixed7 all pairs |48.8292%|42.1848%|8.9860%|91.0140%|
| Fixed7 matched |54.9043%|34.8375%|10.2582%|89.7418%|

New retrospective endpoint diagnostic using stored synchronized draws: change in observed-minus-strict Q/T from 100 to 2000 km (not a fitted distance slope). Eight tests because two palettes, two supports, two weightings; Holm8 as descriptive safeguard. Endpoints already inspected. Full9 all-pair pair-T/sector-equal residual change +.120201/+.109514; adjusted p=.040/.042. Matched +.161223/-.002704, adjusted p=.114/1.000. Fixed7 all-pair +.060898/+.069248, adjusted p=.066/.066; matched +.094870/+.003580, adjusted p=.088/1.000. The equal-sector matched result is essentially zero for both palettes, emphasizing geographic support. Retain original maxT5 as main test; no new independent validation or evidence that residual slope is universal.

### Held-out directional prediction
From the original frozen predictions, full9 full-model gain against zero signed difference rises 15.66% to 37.88% for all pairs (genus 14.19% to 25.15%). On the SAME 366 anchor-directions, full model gain rises 17.62% to 38.28% (genus 15.00% to 26.23%); incremental difference in gains +2.62 to +12.05 percentage points. Conditional7 reclosed predictions matched anchors full gain 18.54% to 31.40% (genus 17.69% to 23.01%); incremental difference +.85 to +8.40 pp. These descriptive contrasts address point prediction, not amplitude under realized categorical draws or conditional observed-count expectations. Models/outer folds were reused, no new fits. Increased prediction gain at long lags persists in matched pooled support but has not been independently tested, and does not identify environmental causes.

### Reproduction and manuscript boundary
Original archive receipt: 614 direct checks and 4,200 independent arithmetic checks (max independent error 1.1879386363489175e-13), 1,998 permutations. New executed aggregate script verified 14 original member hashes and 120 arithmetic comparisons (max 2.220446049250313e-16); no new permutations or source-level refit. New archive MOIS_turnover_synthesis_20261204.zip, SHA256 d3ab42ef8e67fc812a20d10d5a23a75249eae5a12717c69876793fbcea7153ef, 124,150 bytes, 10 manifest members verified. Includes synthesize.py, plot.py, growth/compression/endpoint/prediction tables, receipt, README, FigS7 PNG/SVG. Original FigS6 and source archive preserved. No raw species IDs or occurrence coordinates exported. The photo-derived labels are not independently authenticated; recorded native memberships are not full flora census. All literature comparison limitations of v0.4 remain. Main branch unchanged, no submission.

## S4 | Genus composition and within-genus colour contrasts

Source record: [MOIS_GEB_ALL_COLOUR_v05_GENUS_TURNOVER_DECOMPOSITION_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v05_GENUS_TURNOVER_DECOMPOSITION_ADDENDUM_20261204.md) (blob SHA 7923090801c656499b2f5878b67d0276d38403f7). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

### Exact midpoint decomposition
For cells i,j, let a_g,b_g be the genus masses and p_g,q_g their within-genus colour proportions. Define B=sum_g (a_g-b_g)(p_g+q_g)/2 and W=sum_g (a_g+b_g)(p_g-q_g)/2. If a genus is absent at one endpoint use the present endpoint's hue vector for both, so its within-genus term is zero. The signed colour difference is exactly B+W; its squared norm Q=||B||²+||W||²+2 B·W. The cross term can be negative. B depends on both genus mass and mean local composition; it is not exclusively a genus-level biological mechanism. This midpoint allocation is an arithmetic convention, not an independent variance partition. The linear species weights defining B and W allow the previous exact finite-count permutation expectation to be evaluated separately; expected cross is expected total minus expected squared terms. No new null permutations or component-specific significance tests.

### Observed contrasts and previous strict-null replay
Pinned native array b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693, prior turnover archive 4ff84b40a958f025b889199b489dbf2c0a807c2a0117a1e4711e97f720c7446c and buffered transfer archive 617d18e4964cdff8c4bd289ca36855938cb25bc76a3e1b891c5a04edddcb7510. All 50 source archive manifest members checked, local turnover CSV byte-identical to archive. Same 34,781 native-recorded keys, 5,389 evaluation cells, 22,381 pairs at projected 100/200/500/1000/2000 km, 366 common anchors. Full9 and fixed7 (remove observed white and bronze before defining memberships). All prior Q totals and global/genus/strict expectations replayed.

| Lag km | Full9 observed B² x1000 | W² x1000 | Cross x1000 |
|---:|---:|---:|---:|
|100|1.76084|.65118|-.13982|
|200|2.31583|.78533|-.13532|
|500|3.14827|1.01994|-.02007|
|1000|4.52838|1.11671|.38745|
|2000|6.76423|1.13489|.40726|

Shares of observed mean Q growth, 100 to 2000 km:
| Palette/support | B² | W² | Cross |
|---|---:|---:|---:|
|Full9 all pairs|82.92%|8.02%|9.07%|
|Full9 matched anchors|84.30%|10.63%|5.06%|
|Fixed7 all pairs|88.01%|4.37%|7.62%|
|Fixed7 matched anchors|84.34%|5.17%|10.49%|

At 2000 km, the arithmetic composition of observed-minus-strict Q is full9 45.65% B², -1.68% W², 56.03% cross; fixed7 28.47%, 4.12%, 67.41%. Thus within-genus squared contrast alone is not the main contributor to broad residual in the pooled sample, but aligned between/within changes matter. No claim of significant individual components; original strict-null excess is sensitive to common geographic support. Values depend on midpoint allocation, lag support, recorded memberships and labels.

### Buffered held-out prediction error decomposition
96 full-model refits solely to reconstruct previous species probabilities (same 48 tiles and two guards; global and genus offsets reproduced). Same taxon/accepted-WCVP-identity exclusions and training-only scaling. No new model selection. Decompose error vector as (B_observed-B_predicted)+(W_observed-W_predicted), with its three squared components. Q divided by K here to match previous MSE. Full9 observed/predicted use same species and genus masses. Conditional7 independently recloses observed retained memberships and predicted retained probabilities; the predicted genus masses can differ, so its B term additionally includes predicted palette retention. Do not use observed target hues to choose prediction keys. Same 47 tiles at both endpoints, 6211 vs 1697 edges, not the same pairs.

Additional full-over-genus signed-contrast error reduction, percentage points of zero-contrast loss:
| Palette | Guard km | Lag km | B error reduction | W error reduction | Cross error reduction | Total |
|---|---:|---:|---:|---:|---:|---:|
|Full9|500|100|1.2234|.0392|.2065|1.4691|
|Full9|500|1000|4.1071|.3256|1.7114|6.1441|
|Full9|1000|100|1.2609|.0337|.2168|1.5114|
|Full9|1000|1000|4.0457|.2485|1.4833|5.7775|
|Conditional7|500|1000|2.0734|.1630|.8933|3.1297|
|Conditional7|1000|1000|2.4403|.1422|.9698|3.5523|

For full9 at 1000 km, the B term accounts for 66.85% and 70.02% of incremental gain under 500/1000-km guards; W 5.30% and 4.30%, cross 27.85% and 25.67%. The increase in additional gain between 100 and 1000 km in matched tiles is +4.6750 pp (B +2.8837, W +.2864, cross +1.5049) and +4.2661 pp (B +2.7848, W +.2149, cross +1.2664). 10,000 paired tile resamples of fixed predictions give B growth intervals [+.8406,+4.7150] and [+.8389,+4.8074] pp; W intervals [-.0133,+.5990] and [-.1112,+.5573]. These are marginal conditional percentile ranges, not refit/new-region intervals or component-wise multiplicity-adjusted inference. No conclusion that environmental selection acts mainly between genera. The full model combines modern climate, vegetation and historical climate; no separate causal effect is identified.

### Verification and archive
Actual local execution: 96 replay fits converged, maximum gradient 6.778892137566304e-7; 200 direct observed formula checks (max 8.951e-16), 560 archived conditional-total replays (max 3.331e-16), 2,292 direct buffered genus checks (max 7.502e-15), 2,292 buffered loss replays (max 1.110e-16), 6,908 aggregate checks (max 3.464e-14). Four 12-tile chunks completed. Archive MOIS_genus_turnover_decomposition_20261204.zip, 577095 bytes, SHA256 d22be686b7dfa5cf868351e81d01dd4d82c4819577f9322994b722bf92b4311e, 27 manifest entries verified. Includes code, aggregate components, growth and residual tables, incremental gains and paired resampling summaries, receipts and Figure S8 PNG/SVG. No raw species identities, occurrence coordinates or pixels. Figure top shows observed and strict expectation components; bottom stacked incremental gain and total conditional intervals. This is a new arithmetic and predictive decomposition on existing data, not new biological data, independent test region, CI rerun or independent flower-organ validation. Preserve main v0.5; addendum is a proposed supporting section and figure, not a submission. The result sharpens the multiscale trait-turnover interpretation; avoid additional ad hoc tests without a defined question. Main branch unchanged.

### S4.1 | Reviewer audit: absolute contrast growth versus relative between-genus shares

This diagnostic reuses the existing observed_null_components.csv in MOIS_genus_turnover_decomposition_20261204.zip. All component totals were joined by palette, support, sector, lag and pair count to the separately archived turnover.csv from MOIS_turnover_across_scales_20261204.zip. The original midpoint B/W allocation and the known memberships are unchanged.

Let G_Q = mean Q at 2,000 km minus mean Q at 100 km. Define G_B, G_W and G_C analogously for squared B, squared W and the cross term. G_Q = G_B + G_W + G_C. Under each archived fixed-count expectation, the relative between-genus share is E(G_B)/E(G_Q), not the expected value of a per-permutation ratio. The observed/expected growth ratios compare endpoint changes of pooled means; they are not explained variance, causal contributions or new tests of statistical significance.

| Palette and support | Observed G_Q ×1000 | Global | Genus | Strict | Observed/global G_Q |
|---|---:|---:|---:|---:|---:|
| Full9, all pairs |6.034193|2.028802|4.406694|5.220185|2.9743|
| Full9, common anchors |6.415469|2.091849|4.662252|5.577007|3.0669|
| Fixed7, all pairs |16.733905|8.171033|13.437536|15.230203|2.0480|
| Fixed7, common anchors |16.172649|8.879483|12.903770|14.513630|1.8214|

| Palette and support | Observed B growth share (%) | Global expectation | Genus expectation | Strict expectation |
|---|---:|---:|---:|---:|
| Full9, all pairs |82.9174|82.7620|94.2472|88.5740|
| Full9, common anchors |84.3044|80.6621|93.6793|87.7977|
| Fixed7, all pairs |88.0129|83.9856|95.4557|93.9309|
| Fixed7, common anchors |84.3406|80.7229|94.3272|92.2597|

The global expectation itself gives a large B share because real genus memberships and the midpoint convention are retained even when labels are exchanged across the whole retained pool. The observed B share is not a diagnostic of taxonomically structured colour labels. Observed absolute growth, by contrast, exceeds global expected growth; retaining genus counts gives an expectation corresponding to 73.03% and 80.30% of the observed all-pair growth for full9 and fixed7, respectively. The strict expectations correspond to 86.51% and 91.01%. The strict expected residual growth components (observed minus expected change) are B 46.6416%, W -0.0421%, cross 53.4005% for full9; B 28.0733%, W 3.3793%, cross 68.5474% for fixed7. These differ from the earlier decomposition of the residual at the single 2,000-km endpoint. The existing strict-null residual test is sensitive to common-anchor support. No new significance test or causal claim follows from the endpoint arithmetic. Repeated-photo B-share robustness is descriptive, and selection references are not global label permutations. The independent line of evidence is withheld-label transfer conditional on known membership.

The executed audit verified three archive digests and all 83 manifest-listed members (27 genus-decomposition, 14 multi-lag and 42 v0.9 figure-package entries). It checked 560 component rows against the original total table, verified 56 archived observed/strict growth rows, and reproduced component closure to maximum absolute error 2.0123e-16; maximum total-table difference 3.9552e-16, growth difference 9.9991e-17. Initial pandas attribute-name collision corrected before the successful run. No new permutations or model fits. Code, all-sector growth and pooled null/excess comparisons, and source receipts are included in the new figure/evidence ZIP described in S13.

## S5 | Alternative buffered geographic transfer

Source record: [MOIS_GEB_ALL_COLOUR_v05_BUFFERED_TRANSFER_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v05_BUFFERED_TRANSFER_ADDENDUM_20261204.md) (blob SHA d8d5ed7db3c1f75997850ad9e57afe309ce6b1dc). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

### Design and source verification
The native incidence array was reconstructed from the prior MOIS archives, reproducing SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 (34,781 native-recorded source keys, 2,271,852 unique species-cell pairs). All 18,577 x 9 signed native cell counts reproduced. Catalogue, WCVP crosswalk, environment and earlier prediction archive are pinned in the code. Complete environmental support = 12,295 cells. All environment rows are either wholly complete or missing; an explicitly masked complete-case numerator reproduces the earlier calculation. No new original polygon overlay.

New nonoverlapping 20 x 20 EPSG:6933 tiles, each with at least 30 evaluation cells having >=100 recorded keys. Geometry/richness determines support, not new model performance. 48 tiles, 4,983 of the original 5,389 evaluation cells. Exclude all keys recorded in each tile and its square 5- or 10-cell guard (500 or 1,000 projected km), including native incidences in cells below the evaluation-richness threshold. Additionally exclude every key corresponding to a uniquely matched WCVP accepted identity represented in the guard. Longitude grid x wraps by 348 indices; guard lengths are not geodesic distances. Per fold, zero shared training/test keys and zero shared accepted identities between training and guarded area. Alias-based exclusion adds 72 and 64 key-fold exclusions across the 500 and 1,000 km designs respectively. 102,180 test key-tile rows per guard, repeated keys across tiles possible. Training key counts 28,927–34,175 and 27,488–34,022 respectively. Known membership and range-average environment are available for target keys; unknown labels, not unknown distributions, are predicted.

Four model specifications: training global frequencies, genus prior, genus + modern climate/vegetation, genus + modern climate/vegetation/LGM. Same earlier ridge .01 and smoothing 5, training-only scaling and leave-one-key-out training genus prior. 192 new ridge fits (48 tiles x 2 guards x 2 environmental models), plus global and genus offsets; no tuning. Conditional7 re-closes predicted and observed nine-category vectors independently after dropping white and bronze, rather than selecting prediction keys using their observed labels. Edges within each tile AND original sector at projected cardinal offsets of 100/200/500/1000 km: 6,259/5,013/3,275/1,697. Same-tile endpoint diagnostic retains 47 tiles, not matched anchor-directions. Earlier six-sector predictions are included for descriptive comparison only.

### Results

Relative cell MSE gain against training global frequencies:
| Palette | Guard | Genus | Full | Full improved tiles | Full equal-tile gain |
|---|---:|---:|---:|---:|---:|
| Full9 |500 km|25.49%|44.87%|41/48|41.14%|
| Full9 |1000 km|23.91%|41.81%|40/48|38.28%|
| Conditional7 |500 km|32.07%|49.37%|44/48|46.69%|
| Conditional7 |1000 km|30.99%|49.91%|44/48|47.03%|

Conditional fixed-prediction tile-resampling intervals for full gain: full9 37.79–50.79% and 35.35–46.80%; conditional7 39.92–56.98% and 39.77–58.12%. These 10,000 resamples do not propagate refit or overlapping-range/fold dependence and are not independent new-region confidence intervals. Leave-one-tile-out estimates remain positive.

Full9 signed-contrast prediction gain against zero contrast:
| Guard |100 km|200 km|500 km|1000 km|
|---|---:|---:|---:|---:|
|500 km|18.48%|20.61%|22.61%|29.05%|
|1000 km|17.62%|19.60%|21.32%|27.60%|

On the same 47 tiles (6,211 edges at 100 km, 1,697 at 1000 km), full-minus-genus gain increases from 1.469 to 6.144 pp at 500-km guard (change +4.675 pp; conditional resample range +1.377 to +7.415 pp), and from 1.511 to 5.778 pp at 1000-km guard (change +4.266 pp; +.925 to +7.429 pp). Conditional7 analogous changes +2.514 and +2.907 pp. These comparisons match tiles, not individual pair origins or directions; support still changes with lag. Descriptive retrospective evidence of scale-related prediction gains, not an independent causal environmental test.

### Exact full9 contrast amplitude
Use the independent-categorical-key covariance identity from v0.4 on each new fold: mean squared contrast Q/9 = squared mean contrast + sum of membership-difference squared weights times trace categorical covariance divided by nine. Expectations are calculated directly, not from a new Monte Carlo label simulation. 
| Guard | Lag | Full mean/observed Q | Full shared-key expected/observed Q | Incorrect independent-cell expected/observed Q |
|---|---:|---:|---:|---:|
|500 km|100 km|13.56%|94.95%|191.97%|
|500 km|200 km|14.10%|86.70%|152.30%|
|500 km|500 km|15.71%|80.84%|119.53%|
|500 km|1000 km|17.59%|69.87%|89.11%|
|1000 km|100 km|13.10%|95.03%|193.03%|
|1000 km|1000 km|16.85%|69.57%|89.05%|

At 500-km guard the global shared-key expectation alone gives 91.85% and 58.72% at the two endpoints. Thus recovery of local contrast magnitude persists in alternative folds, but expected amplitude remains substantially below observation at longer lags. The ratios are not explained variance, recovery of specific signed contrasts, or causal shares. Independent-cell expectation is an intentionally wrong comparison because shared species lose their covariance; it need not exceed observation at all lags. The observed support differs by lag; this is an amplitude diagnostic, not a universal distance law. A categorical draw adds variance to expected squared point error. No inference of neutral evolution, absence of ecological selection, or independently measured botanical colour.

### Verification and archive
Actual completed four 12-tile chunks. Original unchunked attempt and one combined chunk call exceeded runtime limits; chunked synchronous execution succeeded. All 192 optimizations converged; largest gradient infinity norm 6.778892137566304e-7. 1,528 direct variance checks, maximum discrepancy 1.6154612370034016e-17; 604 aggregate arithmetic checks, maximum discrepancy 6.461844948013606e-17. Training exclusions cross-checked against sparse native incidence membership. Archive MOIS_buffered_geographic_transfer_20261204.zip, 564124 bytes, SHA256 617d18e4964cdff8c4bd289ca36855938cb25bc76a3e1b891c5a04edddcb7510, 36 manifest members verified. Executed analysis.py SHA256 22607105c09f8acff07658b55a050e3c230cb4e6f070856a132376a8b7c34f44; summarize.py SHA256 75feb2813ef6efe599f20d341528da8d4e44d93a6551b7d773df5d1f5bd7e5d0. Includes all checkpoint and pooled aggregate tables, code, README and receipts. No raw species identities or individual occurrence records/images. No independent CI rerun, new biological database, phenotype authentication, new main manuscript or main merge. Alternative folds strengthen retrospective robustness of the proposed trait-aggregation framework but cannot substitute for independent external data.

### S5.2 | Scale-specific predictive performance and local calibration

The added analysis reuses the frozen four-block predictions without fitting new models. Five existing models are compared using observed and predicted Shannon entropy; separately centered within-sector entropy; signed compositional changes across adjacent 100-km cells; and signed adjacent entropy differences. Both endpoints of each edge come from the same geographic holdout fold. Of 6,962 total adjacent pairs, 18 cross-sector pairs are excluded, leaving 6,944 edges. The original 5,389 cells are unchanged. Observed and predicted conditional palettes are reclosed independently. The global prior predicts zero within-sector change.

| Palette | Outcome | Genus gain (%) | Full-model gain (%) |
|---|---|---:|---:|
| Full9 | Cell entropy | 24.23 [22.91,25.46] | 52.13 [48.82,55.22] |
| Full9 | Within-sector centered entropy | 22.77 [20.63,24.85] | 38.24 [32.53,43.52] |
| Full9 | Adjacent signed composition | 14.19 [12.79,15.55] | 15.66 [14.18,17.13] |
| Full9 | Adjacent signed entropy | 8.85 [6.97,10.66] | 10.26 [8.29,12.14] |
| Conditional7 | Cell entropy | 27.48 [25.89,29.02] | 52.64 [48.99,55.96] |
| Conditional7 | Within-sector centered entropy | 22.07 [20.12,23.96] | 36.91 [31.99,41.48] |
| Conditional7 | Adjacent signed composition | 12.26 [10.92,13.54] | 12.68 [11.25,14.05] |
| Conditional7 | Adjacent signed entropy | 13.31 [11.28,15.35] | 13.62 [11.54,15.73] |

Intervals from 10,000 spatial block resamples of fixed predictions (618 cell blocks, 547 edge-midpoint blocks). Not refitting uncertainty, not independent adjacent pairs, not a significance test of the difference between genus and full. Centering is an evaluation-only diagnostic. Full-model mean predicted entropy exceeds observed entropy (full9: 1.37000 vs 1.22835; conditional7: 1.42289 vs 1.27392 nats). Adjacent mean JS divergence (observed/genus/full): full9 .004093/.000262/.000278, conditional7 .010741/.000516/.000535. This attenuation does not identify whether shrinkage, probability averaging, unmodelled information or source measurement is responsible. It does not estimate an irreducible ecological variance. Plug-in entropy is not expected entropy of stochastic realizations. Fixed palette restriction and equal cell weights do not standardize species richness.

Exact source archive and independent edge/entropy checks: docs/MOIS_SPATIAL_PREDICTION_SCALE_20261202.md (commit 58e377b0ec033747e109a4ac4acf3b41e8749020). Reproduction archive MOIS_transfer_geometry_20261202.zip SHA256 11cf813dfaae40eb8c17524e49c0f2e0f10ba23d09c87e165aba9c6afe98d975; nine manifest entries verified. Contains five-model/four-palette results, sector-specific results, calibration, code, Figure 5 and receipts. No new fit or independent outer validation.

## S6 | Realized contrasts, shared membership and diversity

### S6.1 | Stochastic realization, covariance and point-prediction loss

New reproducible calculation with the same inputs and model specifications as the four-block transfer, seed 20261203. The preceding conversational stochastic run was not archived, so these are independently seeded results. Six full models refitted solely to recover source-key probabilities; every model 0/1/15 cell probability and species log loss reproduced within 9.975e-17. No tuning, new folds, new biological data or phenotype validation.

| Palette | Observed adjacent JS | Global realization / observed | Genus realization / observed | Full realization / observed | Observed-count null / observed |
|---|---:|---:|---:|---:|---:|
| Full9 | .004093 | 89.89% | 91.97% | 92.85% | 98.35% |
| No white | .009544 | 78.46% | 81.03% | 83.78% | 97.78% |
| No bronze | .003935 | 91.72% | 94.13% | 94.10% | 98.76% |
| Conditional7 | .010741 | 78.19% | 81.85% | 82.75% | 98.81% |

499 draws per model per fold, 8,982 model-sector draws; plus 499 globally synchronized permutations with observed labels exchanged within genus × footprint breadth × dominant coordinate-sector strata (19,111 mobile species, 3,638 mixed strata). No zero denominator in any restricted palette. Fold draws share labels within fold but not across different folds; pooled quantiles are conditional Monte Carlo quantiles, not a globally coherent predictive map, confidence intervals or new-region validation. For full9 and conditional7, full-model JS realization ranges [.003673,.003914] and [.008441,.009362]; observed means exceed all pooled draws. Observed-count conditional null ranges [.003928,.004126] and [.010215,.011040] contain their observed means. These scalar comparisons do not establish equivalence or a causal mechanism. Mean realized entropy remains higher than observed (full9 1.354459 vs 1.228349, seven 1.387768 vs 1.273920). Null entropy means 1.242182 and 1.296063. Conditional null uses observed target labels.

### Exact full9 conditional variance

The species-level one-hot Z_s has covariance diag(p_s) - p_s p_s^T, with trace 1 - sum_k p_sk². For weighted incidence difference d_s = w_is - w_js, independence across keys gives trace of the edge covariance = sum_s d_s² trace(Cov(Z_s)). Mean squared contrast equals squared contrast of expected compositions plus this variance divided by K. Independent labels in each cell would omit the shared-species covariance 2 sum_s w_is w_js Cov(Z_s). The same trace term adds to expected squared error against a fixed observed contrast. This explains why simulation can calibrate amplitude while worsening expected point error.

| Model | Observed squared contrast | Plug-in | Shared-species expected | Independent-cell expected |
|---|---:|---:|---:|---:|
| Global | .000252465988 | ~0 | .000234722617 | .000520382270 |
| Genus | .000252465988 | .000025370718 | .000240336939 | .000500142033 |
| Full | .000252465988 | .000029110769 | .000239533856 | .000492232282 |

Full-model shared variance .000210423088 versus independent-cell .000463121513 (54.56% reduction); expected point error .000423352156 versus plug-in .000212929068. Analytic-vs-simulated mean differences at most 0.412 MC standard errors; all first/last draw metrics independently verified. These equations apply to full9, not directly to random-denominator reclosed palettes. Distributions describe uncertainty about fixed catalogue labels, not actual colour dynamics or neutral evolution. Known species memberships encode biological and sampling geography.

Source record: docs/MOIS_STOCHASTIC_SPATIAL_ASSEMBLY_20261203.md (b297e5c1c63fe4f1b9a426e9b4c1a2235f786876). Reproduction archive MOIS_stochastic_assembly_20261203.zip, SHA256 4d849f30c5a2b555418077878e23183ffe53ef06e31811627b3a392c7e5da29a, 18 members verified. Aggregate draw arrays, exact formulas, fit replay receipt, Figure 6 PNG/SVG and code. No raw species keys, occurrence identifiers, images or private records. No independent CI rerun.

### S6.2 | Richness- and membership-conditioned diversity

Source record: [MOIS_GEB_ALL_COLOUR_v04_MEMBERSHIP_DIVERSITY_ADDENDUM_20261203.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v04_MEMBERSHIP_DIVERSITY_ADDENDUM_20261203.md) (blob SHA c8c0a3bc66ebca0b2115c7a39c6c94a52b54ffdb). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

#### Question and fixed inputs

How much additional geographical variation in colour diversity remains after conditioning on the recorded species memberships, richness, taxonomic composition and geographic affinities? Use the exact native incidence NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and environmental archive SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Same 34,781 species keys, 2,271,852 distinct incidences, 5,389 original evaluation cells and 6,944 within-sector rook-neighbour pairs as v0.4. All edges independently reproduced by relational joins. Complete climate available in 5,388 cells and all 6,944 edges. Seven-colour sensitivity first removes observed white and bronze keys (11,811 remaining); the retained richness and membership are fixed exactly, minimum 11 keys. Unlike the earlier stochastic reclosure of nine-colour simulations, labels cannot move into/out of the retained palette. Mean adjacent Jaccard overlap .454562 (full9) and .452250 (seven).

#### Exact diversity measures and nulls

Within-cell alpha is the probability that two distinct species keys sampled without replacement have different labels: A_c = (n_c^2 - sum_k n_ck^2)/(n_c(n_c-1)). This adjusts the finite-richness bias of the with-replacement Simpson contrast, not detection, species completeness or true richness. Equal-cell means are used.

For edge i,j with membership weights w_cs=1/n_c for recorded members and 0 otherwise, T_ij = sum_s (w_is-w_js)^2 = 1/n_i + 1/n_j - 2 shared_ij/(n_i*n_j). Let Q_ij = ||p_i-p_j||^2 for observed colour proportions. The beta diagnostic is sum Q / sum T, not a conventional bounded beta-diversity index or explained variance. The global fixed-count permutation expectation for A and Q/T is identically N/(N-1)*(1-sum_k p_k^2) because the weights for the signed edge difference sum to zero. This controls shared species and finite label counts explicitly.

Three whole-key exchangeability nulls preserve observed colour counts globally, by genus, or by genus x original full native footprint bands (1,2–5,6–20,21–100,101+) x dominant geographic sector (>=65% of incidences; otherwise mixed). One draw per key is shared across all cells and all sectors. Each of six palette/model combinations uses 999 draws, total 5,994. Strict full9: 15,824 strata, 3,638 mixed strata and 19,111 mobile keys; strict seven: 6,452 strata, 1,037 mixed and 4,443 mobile keys. Analytic finite-population expectations for alpha and beta derived from within-stratum covariance; independently computed using explicit off-diagonal covariance corrections. Shannon and adjacent JS are additional pooled diagnostics. All nulls use observed labels to define stratum counts, not out-of-sample geographic predictions.

Four joint tests per palette/model compare the centered six-sector profiles of alpha and beta, and joint temperature/precipitation slopes for each endpoint. Alpha OLS uses sector indicators, log richness and absolute latitude; beta WLS uses weights T, sector indicators, log mean richness, Jaccard, mean absolute latitude and mean climate. Beta climate predictors are absolute adjacent differences in temperature and log1p annual precipitation. Standardize climate predictors on the fixed design. Joint statistic is max absolute standardized deviation from analytic expectation, ranked against synchronized draws; Holm4 within each model/palette. Strict full9 is principal diagnostic, seven and simpler nulls sensitivity/descriptive. Marginal slopes and pooled endpoint p values are exploratory; no claim of independent confirmation or project-wide correction.

#### Results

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

#### Integration and limitations

This result strengthens the interpretation of the v0.4 shared-species realization: both within-cell label diversity and membership-normalized between-cell contrast can be reconstructed substantially by conditioning on taxonomic and geographic trait representation. It adds an exact finite-richness/shared-membership baseline, separate from the previous held-out probability model. The positive transfer results remain important because the conditional nulls are NOT predictions for unknown labels. No claims of neutral evolution, adaptive advantages, causal environment filtering, true floral diversity or independently authenticated petal colour. Source measurement and geographic sampling remain limiting. Richness correction concerns pairs of documented species; it does not standardize record effort or guarantee a representative flora.

Figure S2 shows observed pooled alpha and beta contrasts versus the three nulls, with 2.5–97.5% permutation quantiles. Main text v0.4 unchanged; use this addendum rather than increasing the number of main figures.

#### Reproducibility

Actual local run; first streaming invocation was rejected before execution, then all six synchronous analyses completed. Independent direct per-stratum covariance calculations, relational edge construction, weighted least squares, permutation ranks and Holm replay passed: 14,968 checked arithmetic outputs, maximum discrepancy 2.739e-14. The verifier recomputed all 5,389 cells and 6,944 edges for each of six designs; no new original polygon overlay or CI rerun.

Archive MOIS_membership_conditioned_diversity_20261203.zip, 1,030,989 bytes, SHA256 7401b549358a73213668eb8b56688e1946c15efd7ebab3451cd36fb69858bd6c; 39 manifest entries verified. Executed analysis.py SHA256 5128dd45fc97d54545a31f49808d02ad845bf10be9b19cf2d7a8aeac8dd6b4de; verify.py 0606a28c391525f30358e31dac3a3a2d08f711c81a3c0d19ee984fbd16a8c72d. Includes aggregate CSVs, 5,994 aggregate permutation rows, scripts, receipts, verification and supplementary PNG/SVG. Figure lettering/axis overlap corrected after visual review. No species identifiers, raw occurrence rows, photos, private records, outside biological databases, main merge or submission. Draft v0.4 source preserved; addendum recorded on its existing draft PR branch.

## S7 | Repeated-photo consistency and alternative broad labels

Source record: [MOIS_GEB_ALL_COLOUR_v07_PHOTO_LABEL_CONSISTENCY_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v07_PHOTO_LABEL_CONSISTENCY_ADDENDUM_20261204.md) (blob SHA 1ab2bae53264bfa54056b857ada91fd91848f62b). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

### Fixed source and agreement selection
Native incidence NPZ reconstructed exactly, SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693; 34,781 native-recorded keys, 2,271,852 incidences and all 18,577 x 9 signed cell counts reproduced. All 37,104 catalogue botanical_petal_hue_validated flags are false. Catalogue ZIP SHA256 422f6d6489e61c6e57c5d51db614e47f613039781a901e3fd3481c13b2b085c2. Existing canonical-observation climate join ZIP SHA256 66add2828a81a4fafd4def0f542aace00bcaec5a8faca5cd18e26c1ee8aa4593; exact archived member digest verified, 1,032,882 distinct observation IDs and photo IDs. Restrict historical_main, strict9 valid, four-hue classifiable, exact iNaturalist taxon ID match. 283,422 valid observations matched catalogue, of which 275,976 matched native-recorded keys; 11,026 such keys have at least one valid observation, 4,644 at least five (including bronze). Grouped counts independently reproduced. Four-class agreement mapping is white, yellow/orange, red/pink/magenta, blue/purple; bronze has no direct corresponding four-hue label and is excluded from agreement selection. This mapping is an analysis choice; agreement does not validate fine distinctions within broad classes. The source photos may overlap atlas construction; distinct observation IDs do not establish biological independence. Missing data are not disagreement.

Native catalogue statuses: provisional_single 20,307; multicolour_candidate 7,249; sampled_multicolour 4,670; sampling_consensus_single 2,555. Consensus subset contains 1,963 white and 524 yellow keys (97.34% together); only 74 original evaluation cells retain >=100 consensus keys. Broad agreement offers a less colour-imbalanced alternative sensitivity, not an independent quality-certified cohort.

| Cohort | Keys | Native pairs | Original cells with >=20 retained keys |
|---|---:|---:|---:|
| Full9 |34781|2271852|5389|
| Nonbronze8 |31434|2091831|5389|
| Single-status union |22862|909546|5341|
| Consensus status |2555|153014|2795|
| >=5 valid observations, nonbronze |4557|824185|4663|
| >=5, >=80% broad agreement |2469|424994|3624|
| >=10, >=90% broad agreement |1577|270043|2902|

Primary repeated agreement cohort retains all eight nonbronze labels (counts white 1348, yellow 776, orange 25, red 61, pink 61, magenta 35, purple 89, blue 74); many rare classes remain sparse. Thresholds are retrospective design choices, not calibrated reliability probabilities. Among repeat5 nonbronze keys, 4,499 have a unique observed broad mode; 440 disagree with the mapped catalogue broad label. Compare the two label representations on identical memberships, without interpreting either as independent ground truth.

### Observed turnover sensitivity
Same original five projected lags and baseline cells (>=100 original keys); require >=20 retained keys per cell in each sensitivity, compare parent palette on exactly the selected edges. Same-anchor and equal-sector summaries retained. Recompute exact midpoint B/W/cross decomposition and finite-count strict Q expectation using retained-pool hue counts, original footprint and affinity strata. No new permutation draws or significance tests. The all9 previous observed and strict expected values replay (25 entries, max error 9.6711e-17). Direct midpoint formula checks 350, max 8.7431e-16.

| Selected cohort | B share of growth 100–2000 km, all pairs | Matched-parent B share | Common-anchor B share | Obs/strict Q 100 km / 2000 km |
|---|---:|---:|---:|---:|
| Full9 |82.92%|—|84.30%|1.0161 / 1.1140|
| Nonbronze8 |83.58%|—|86.68%|1.0200 / 1.1109|
| Single-status |89.14%|82.55%|90.60%|.9999 / 1.0324|
| Consensus status |94.53%|77.49%|107.42%|.9995 / 1.0451|
| Repeat5 any |90.36%|86.03%|94.20%|1.0281 / 1.0260|
| Repeat5 agreement80 |94.17%|88.52%|95.15%|1.0336 / .9979|
| Repeat10 agreement90 |95.42%|89.36%|95.72%|1.0348 / .9866|
| Repeat5 unique mode, catalogue broad4 |90.52%|—|94.55%|1.0325 / 1.0233|
| Same keys, photo-mode broad4 |87.58%|—|88.54%|1.0386 / 1.0497|

Common-anchor support drops from 366 to 234 (four sectors) and 196 (three sectors) in agreement80/90. Consensus has only 50 anchors; B share may exceed 100% because cross is negative. Same-key alternative four-hue representation uses 4,499 keys, 4,627 cells and 286 common anchors. Between-genus component predominance persists; the larger percentage in selected cohorts is not an isolated measurement-quality effect because membership and support change. Broad-lag excess beyond the strict null weakens in repeat-agreement cohorts, with ratios near or below one at 2,000 km. Do not retain an unconditional broad residual law.

### Buffered prediction sensitivity
Original 48 tile geometry, 1,000 projected-km guard, exclude all native keys and matching accepted WCVP IDs from guarded area. Common support: >=20 agreement80 keys/cell and >=20 such cells/tile; 38 tiles and 3,305 cells for three nonbronze cohorts. These are new eight-category models trained separately on each eligible cohort, not reclosure of the previous nine-category model. Same half-count global prior, genus smoothing 5, ridge .01, seven original environmental means and training-only scaling. 114 converged full fits, plus genus/global offsets. Selected target membership depends on observed labels and photo availability; this does not test imputation of unknown labels in the unselected flora. 10,000 tile resamples of fixed losses, not independent-region or refit uncertainty.

| Cohort | Cell MSE gain genus | Full gain | Full 95% fixed-loss range | Full improved tiles |
|---|---:|---:|---:|---:|
| Nonbronze8 |31.44%|30.06%|23.06–36.97%|34/38|
| Repeat5 any |23.38%|24.69%|10.18–35.38%|27/38|
| Repeat5 agreement80 |20.33%|22.09%|7.17–34.28%|24/38|

Same 35 tiles at both endpoint lags (3913 edges at 100 km, 996 at 1000 km); full-minus-genus gain in pp:
| Cohort | 100 km | 1000 km | Change |
|---|---:|---:|---:|
| Nonbronze8 |+2.5683|+7.7381|+5.1698|
| Repeat5 any |+.6742|+3.0081|+2.3340|
| Repeat5 agreement80 |+1.2513|-.1833|-1.4345|

Full signed gain on all eligible edges at 100/1000 km = 30.86/41.65%, 17.01/19.75%, and 19.80/17.62% respectively. Shared-key expected squared contrast / observed: nonbronze8 94.85/73.58%; repeat5 any 104.20/98.54%; repeat5 agreement80 104.94/99.23%. The previous broad-lag underestimation is not reproduced in the reduced repeated-photo cohorts. Small assemblage size and selection of taxa may matter. The conditional mean and realized amplitude remain distinct quantities. Retain the evidence for transferable genus information and between-genus predominance; restrict the increasing environmental gain and decreasing amplitude calibration with lag to the broader original cohort. Neither differing label reliability, ecological selection nor geographic representation is isolated as the cause of changes.

### Archive
Actual local runs, first mapping indexing error corrected, slow sparse decomposition invocation exceeded time limit; exact compiled sparse-row merge completed. 114 fits, max gradient 7.03746e-7, 1341 direct variance checks max 2.12504e-17, 45 aggregate gain checks max 3.33067e-16. Source reconstructed and grouped count checks performed as above. Archive MOIS_label_quality_sensitivity_20261204.zip SHA256 de5cd9332cae798543430e273d54ed8148bb10e4bcfa03a36804e4194eec514f (344147 bytes), 32 manifest entries verified, including executed scripts, aggregate CSVs, fit chunks/receipts, FigS9 PNG/SVG. No raw occurrence/photo identifiers, species names or private mask arrays in archive. No new image download, external biological data, botanical organ authentication, independent CI or main merge. Figure S9: (a) between/within/cross shares of contrast growth, (b) buffered cell prediction gain with fixed-loss tile intervals, (c) full-minus-genus signed prediction gain by lag. The v0.7 manuscript is preserved; v0.8 should qualify the environmental scale interpretation and distinguish the original broad cohort from the selected consistency sensitivity.

## S8 | Conditional membership selection and training/target comparisons

Source record: [MOIS_GEB_ALL_COLOUR_v08_AGREEMENT_SELECTION_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v08_AGREEMENT_SELECTION_ADDENDUM_20261204.md) (blob SHA c79092ebd7cb1713520c7c1ed693c69099440ddb). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

### Source verification and design
Native incidence NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693; full pairs b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103; prior photo-consistency archive de5cd9332cae798543430e273d54ed8148bb10e4bcfa03a36804e4194eec514f, all 32 members verified. Rebuilt broad agreement counts from pinned canonical observations using independent grouped counts, matching all previous masks exactly. Native occurrence join reproduces 179,284,871 records. The repeat5 nonbronze cohort contains 4,557 source keys; 2,469 agreement80 and 2,088 below .80. Median valid photo observations 65 vs 47, native occupied cells 94 vs 108.5, native GBIF records 3394 vs 3537. The high-agreement group is not simply a wider-range cohort within repeat5.

Conditional selection references preserve the number of observed agreement80 keys selected per stratum, rather than perturbing colour labels. Primary strata are catalogue hue x dominant geographic affinity (>=65%, otherwise mixed) x valid-photo-count bins (5–9, 10–19, 20–49, 50–99, 100+) x native occupied-cell bins (<=20,21–100,101–300,301+) x native record count (<1000,1000–9999,10000–99999,100000+). Strict sensitivity adds genus. Seed 2026120411, 99 draws per design. Primary 679 strata, 289 mixed, 3,872 mobile keys, 2,118 mobile selected, mean replacement 741.74 of 2,469 keys. Strict 3,969 strata, 135 mixed, 358 mobile keys, 186 mobile selected, mean replacement 84.95. All draws contain 2,469 keys. Actual mean agreement .923405, primary .822138, strict .912955. Draws overlap the actual selected set; the strict reference has limited mobility. These are coarse conditional comparisons, not random assignment of reliability. Match geography and membership support symmetrically before examining outcomes: 3,225 original evaluation cells retain >=20 keys in every observed/reference selection. Five original lags give 3,968/3,228/2,377/1,763/1,002 pairs, 210 common anchor-directions across four sectors. Analyze 100, 1,000 and 2,000 projected km; no new hue-label permutations. Recompute strict analytic expectation on each retained cohort.

### Observed-turnover sensitivity
| Group | B share of mean squared contrast growth 100–2000 km | Observed/strict Q 100 km | Observed/strict Q 2000 km |
|---|---:|---:|---:|
| Repeat5 all on same cells |92.5304%|1.028720|1.025648|
| Actual agreement80 |93.6725%|1.034591|.983152|
| Support-matched mean |94.7172%|1.012411|.995100|
| Genus+support-matched mean |94.4005%|1.031504|.987302|

Actual between-genus share lies within both central 95% reference ranges (88.7017–101.1093%, 92.3828–96.4636%). Ratios greater than 100% are possible due to negative cross terms. Common-anchor pooled B share 92.0398%, primary mean 94.1873%; 2000-km ratio change is inside both reference ranges on all pairs. Actual delta Q is near the upper edge of support-matched reference (one-sided upper rank .03); common-anchor equal-sector 2000-km ratio is a marginal exception (actual .979987 vs reference mean 1.105531, lower rank .02), but its endpoint ratio change lies inside the reference range. Report marginal exceptions without promoting them to a globally corrected test. Selection can reproduce the predominance and near-null broad contrast, but the selected cohorts differ in remaining taxonomic and geographic details.

### Buffered prediction sensitivity
First 19 primary-reference masks fixed before prediction outcomes. 35 original-geometry tiles with >=20 common cells, total 2,927 cells, same 1,000 projected-km guard and accepted WCVP identity exclusions. Twenty-one full fits per tile: repeat5, actual, 19 references (735 full fits = 665 new reference fits and 70 replay fits); same prior offsets and hyperparameters. Coupled selection trains/evaluates the same cohort; fixed actual target holds evaluation membership and labels fixed while substituting training cohorts; fixed repeat5 training holds training information fixed while substituting evaluation cohorts. Same 32 tiles at endpoints, 3,462 vs 880 pairs. These are retrospective model diagnostics using known labels and memberships, not prediction for unlabelled flora.

| Comparison | Actual change in incremental full-over-genus gain (1000 minus 100 km, pp) | Reference mean | Central reference range |
|---|---:|---:|---:|
| Coupled | -2.116322 | -.008482 | [-5.187136,6.709225] |
| Fixed actual target | -2.116322 | -1.408313 | [-7.973391,3.476273] |
| Fixed repeat5 training | +.418873 | +1.318035 | [-1.331174,5.076371] |

Actual scale pattern lies inside each reference range. Coupled shared-key amplitude change -6.704791 pp vs reference +1.000668 [-7.395683,15.239393]. Thus reduced scale gain is not uniquely associated with higher agreement. Nineteen draws are descriptive (rank resolution .05), not a conclusive test of equivalence. Common tiles do not equate individual pair origins or members.

Average composition prediction merits a separate observation. Coupled actual full gain 20.845386%, reference mean -.939386%, maximum 19.345131%; these relative gains compare different training-specific baselines and target compositions. Absolute coupled full MSE actual .001752, reference mean .001941, minimum .001478. On identical actual targets, actual full MSE .001752 vs reference mean .002128 and minimum .001713: 18/19 reference-trained fits aggregated across tiles have higher MSE; one lower. Fixed repeat5 training gives actual full gain 25.556667% vs reference 23.381478%, and actual absolute MSE .002954 vs .002864. These are different estimands; the fixed-target comparison suggests training-cohort differences, but it does not isolate true photo-label accuracy or exclude residual environmental/taxonomic confounding. No confidence that quality itself causes differences.

### Conclusion and integration
The between-genus predominance remains the stable descriptive result. Its larger share in agreement-selected subsets does not require a measurement-quality explanation. The scale-dependent environmental prediction effect remains cohort-dependent; matched references encompass the observed change even when training and target memberships are separated. Preserve the bounded v0.8 interpretation rather than adding another mechanistic claim. All source labels remain unauthenticated; agreement may use atlas-construction photos, conditioning uses observed labels, bins and coverage are incomplete, and selected pools overlap. The strict reference is very restricted. No new outside DB, photo download, independent region, true perianth validation, main merge or submission.

### Reproduction
Actual local execution. Initial streaming invocation rejected before execution; synchronous chunks succeeded. 198 conditional selection draws, 105 direct turnover checks, 735 converged fits (max gradient 1.369857989956839e-6), 210 prior loss replays (max 9.75781955236954e-17), 12,060 variance checks (max 2.1250362580715887e-17), 1,080 initial aggregation checks, 264,100 independent grouped count checks and 5,072 independent stored-result arithmetic checks (max 5.1514348342607263e-14). Reproduction archive MOIS_agreement_selection_20261204.zip, 1,036,509 bytes, SHA256 9d39e9213a0088eb9d807897473d41eeca3c2c2f3ac11146f17f7c61ee86bc53, 33 verified manifest entries. Code, aggregate tables, receipts and FigS10 PNG/SVG; private masks excluded. README specifies dependency on prior quality.py and pinned sources. Figure S10 (a) B growth shares in two selection references, (b) incremental gain growth across three train/target designs, (c) absolute full MSE with fixed actual target. Points represent conditional selections, not independent observations or confidence intervals. The main v0.8 remains unchanged; this is a proposed supplementary addendum, not a new submission-ready draft.

## S9 | Climate niche breadth

Source record: [MOIS_GEB_ALL_COLOUR_v04_CLIMATE_NICHE_BREADTH_ADDENDUM_20261203.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v04_CLIMATE_NICHE_BREADTH_ADDENDUM_20261203.md) (blob SHA 1562dcc5a8f63d85cfd65843f99df9283839664d). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

### Question and source frame
Does the variation in recorded geographic spread among colour categories correspond to variation in climate breadth after accounting for geography, taxonomic composition and recording support? Frozen native incidence NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103 reconstructed exactly using previous alternative Parquet decoder/TDWG region assignment. Same 34,781 native-recorded source keys, 2,271,852 incidences and 179,284,871 records. Environment archive SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Retain prior 12,295 complete-environment-cell mask (also requires vegetation and LGM covariates). Primary eligibility: >=10 complete occupied cells, >=80% of native recorded occupied cells complete, >=50 complete-cell records. 23,231 keys in 5,284 genera. Selected coverage, not a complete global flora.

### Measures and conditional test
Equal-occupied-cell RMS climate distance between two distinct cells for each key, in standardized temperature and log(1+annual precipitation) axes (complete-cell SDs 12.3921064 C and .9051176 log units). The joint squared distance is the sum of the two axis-specific squared distances. Geographic spread = RMS chord distance of occupied grid centres on a 6371-km-radius sphere. Mean squared pairwise distance is exactly twice the corresponding sum of unbiased sample variances. Record-weighted sensitivity uses distinct occurrence records sampled without replacement (same-cell pairs have zero distance); its squared dispersion equals the expected sample pairwise squared dispersion of a fixed-size record rarefaction, not the expectation of a log or square-root transformed estimator. No spatial effort correction.

Outcomes log(1+RMS) for joint climate, temperature and precipitation. Genus-only one-versus-rest contrasts are descriptive. Hue-blind nuisance model: genus FE, log geographic spread, log native footprint, log record count, mean climate, mean absolute latitude, coverage and geographic affinity; quadratic terms for six principal continuous variables and interactions of geographic spread with climate centroids. Primary statistic is the difference in mean residual for each hue versus all others (not a fitted hue coefficient). Exchange whole-key labels preserving observed counts within genus x full-native-width bands (1,2–5,6–20,21–100,101+) x geographic affinity (>=65% of full incidences in one coordinate sector, else mixed) x total recorded-count bins (<250,250–999,1000–9999,>=10000). Analytic null expectation and variance from finite-population sampling, synchronized label permutations, maxT across hue x three outcomes within cohort. Primary 1,999 draws (27 estimable tests); four sensitivities 999 each. This is conditional inference on documented memberships and observed label counts, not held-out prediction, independent preregistered confirmation or a test of equivalence.

### Results

| Hue | Primary keys | Median native occupied cells | Median geo RMS (km) | Median temp RMS (C) | Median joint standardized RMS |
|---|---:|---:|---:|---:|---:|
| White | 13395 | 49 | 1117.961 | 3.989 | .669 |
| Yellow | 4118 | 46 | 1025.835 | 3.822 | .670 |
| Orange | 156 | 30.5 | 832.580 | 3.984 | .699 |
| Red | 681 | 34 | 904.448 | 3.891 | .670 |
| Pink | 894 | 32.5 | 865.741 | 3.737 | .646 |
| Magenta | 297 | 30 | 824.144 | 3.475 | .666 |
| Purple | 777 | 38 | 859.985 | 3.751 | .625 |
| Blue | 815 | 46 | 1039.328 | 3.894 | .662 |
| Bronze | 2098 | 38.5 | 1039.611 | 3.584 | .662 |

Occupied-cell medians count all native cells; geographic and climate RMS use the complete subset. These colour-level summaries are unadjusted and do not measure fundamental niches. Geographic spread varies more visibly than joint climate RMS. Prior record-rarefied footprint contrasts should not be automatically interpreted as niche-breadth differences.

| Cohort | Keys | Mobile keys | Mixed strata | Estimable contrasts | MaxT family p |
|---|---:|---:|---:|---:|---:|
| Primary equal-cell | 23231 | 8726 | 2282 | 27 | .3195 |
| Record-weighted, same cohort | 23231 | 8726 | 2282 | 27 | .177 |
| >=20 complete cells, >=90% coverage, >=100 complete records | 17133 | 6033 | 1572 | 27 | .550 |
| Exclude bronze | 21133 | 6791 | 1777 | 24 | .314 |
| Sampling-consensus-single only | 1919 | 63 | 27 | 15 | .800 |

No hue-axis contrast passes the within-cohort maxT correction. Primary magenta precipitation residual excess +.008524 log1p standardized RMS, marginal p=.0185, maxT=.3195; nominal p=.047 with stricter coverage, maxT=.550; excluding bronze nominal p=.031, maxT=.314; record-weighted nominal p=.148. Record-weighted bronze joint residual excess -.003226, nominal p=.013, maxT=.177. Do not suppress these marginal results, but no robust additional colour-specific climate-breadth signal. Consensus-only very sparse (no orange/magenta keys, pink/blue not exchangeable). Insufficient evidence is not proof of identical niches. Conditional nulls and continuous controls can retain/remove variation associated with ecological sorting and evolutionary history. Geographic and record coverage, coarse grids, imperfect photo9 labels and low mobile counts limit inference. No adaptive advantage, dispersal capacity, niche specialization, physiological tolerance, or absence of selection inferred.

### Integration, figure and verification
The distinction between recorded geographic spread and recorded climate breadth is important for v0.4's trait-aggregation framework. The next separable question is niche position (mean climate occupied), rather than repeatedly subdividing the width comparison. Figure S3 displays the primary per-hue geographic/climate medians and joint climate residual excess against marginal 95% conditional null quantiles, not uncertainty intervals for effects. Main text unchanged.

Actual local execution: 5,995 synchronized permutation draws, 960 direct pairwise distance checks (max error 1.819e-12), 1,167 independent numeric checks (max error 2.274e-13), including relational source join, grouped sample variance, primary residual and conditional expectation/variance, all saved rank summaries. Initial streaming invocation rejected before execution; synchronous reconstruction successful. Archive MOIS_colour_climate_niche_breadth_20261203.zip SHA256 3ebe7242e5720151b0345e7fd7cc707e7b77fa382bdab48a199d5226cf4b0d57, 1,213,079 bytes, 12 verified manifest members. Executed analysis.py SHA256 802bbeececc4c5d00932b455c4e512c39cbba3670e5752068e9b44e47abba57a; verify.py 58078b516eb7a81a4abd2221a67214c15975875f0d1bbd6fb2ab371dfed5899f. Archive includes aggregate contrasts and support, joint tests, conditional draw arrays, code, receipts and PNG/SVG. No raw species IDs, occurrences, photos, external biological DB, fresh original GEOS overlay, independent CI run, main merge or submission.

### S9.2 | Climate niche position

Source record: [MOIS_GEB_ALL_COLOUR_v04_CLIMATE_NICHE_POSITION_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v04_CLIMATE_NICHE_POSITION_ADDENDUM_20261204.md) (blob SHA 080aa37bb1b00cab9338813571b594563524466b). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

#### Inputs and analysis
Only existing MOIS data. Reconstructed exact native NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103, with the prior alternative Parquet decoder and TDWG region map; all signed cell counts match, no fresh original GEOS overlay. Environment archive SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Prior breadth archive SHA256 3ebe7242e5720151b0345e7fd7cc707e7b77fa382bdab48a199d5226cf4b0d57 and all 12 manifest members verified. Identical primary 23,231 source keys, 5,284 genera, >=10 complete occupied cells, >=80% coverage, >=50 complete-cell records. Same prior complete environmental mask, 12,295 cells. Source totals 34,781 native-recorded keys, 2,271,852 incidences, 179,284,871 records. All cohort, per-hue and strict-null mobility counts reproduce the breadth analysis.

Outcomes are equal-occupied-cell mean temperature and mean log(1+annual precipitation), standardized over the fixed environmental cell frame (SD 12.3921064 C and .9051176 log units). Genus-only fixed-effect contrasts (each hue versus others) are descriptive coefficients; permutation scores compare mean genus-demeaned outcomes with fixed counts within genus. Primary geography-conditioned scores compare mean residuals after hue-blind least squares on genus, log RMS chord spread, log native recorded footprint, log native records, mean Cartesian geographic centroid on the unit sphere, mean absolute latitude, coverage, quadratic terms for the first seven standardized continuous covariates, spread x centroid/absolute latitude interactions and dominant geographic affinity. No climate position covariates in nuisance fit. Conditional permutations preserve observed counts within genus x native footprint band x geographic affinity x record-count bin, exactly as breadth analysis. Scores and FE coefficients have different weighting; do not interpret attenuation as a causal mediation fraction. Two primary comparison families of 18 hue-axis scores, each 1,999 synchronized permutations; four sensitivity cohorts 999 each; maxT within cohort. Geography-conditioned family is the primary additional-position test; genus-only is a less-conditioned reference. No across-cohort/project-wide correction, independent confirmation or equivalence test.

#### Results

| Hue | Keys | Median species mean temperature C | Median exp(mean log1p precipitation)-1 mm | Genus FE temperature C | Genus FE log1p precipitation |
|---|---:|---:|---:|---:|---:|
| White | 13395 |17.0599|824.225|-.015061|+.025130|
| Yellow |4118|16.3437|697.793|-.287931|-.017648|
| Orange |156|18.0807|795.779|+.372994|-.013498|
| Red |681|19.4287|1032.417|+.934425|+.022914|
| Pink |894|17.3517|763.516|+.026191|-.027662|
| Magenta |297|17.4526|715.628|+.200521|+.034673|
| Purple |777|15.0095|670.529|-.156599|-.040381|
| Blue |815|16.8047|755.309|-.749345|-.074131|
| Bronze |2098|18.3831|842.486|+.361896|+.004230|

Genus-only joint maxT p=.0005, with red temperature maxT=.0005, blue temperature .0010, bronze temperature .0165, white log precipitation .0035 and blue log precipitation .0005. These comparisons support within-genus climate position associations in the recorded distributions. They do not measure thermal or moisture preference, and do not imply red and blue are directly compared pairs.

| Conditional family | Keys | Mobile keys | Mixed strata | Estimable tests | Draws | MaxT p |
|---|---:|---:|---:|---:|---:|---:|
| Genus-only reference |23231|17732|1868|18|1999|.0005|
| Primary geography |23231|8726|2282|18|1999|.0475|
| Record-weighted |23231|8726|2282|18|999|.022|
| Strict coverage |17133|6033|1572|18|999|.067|
| Exclude bronze |21133|6791|1777|16|999|.136|
| Consensus-single |1919|63|27|10|999|.551|

Primary geography: only yellow temperature passes maxT, observed residual contrast -.066162 C versus null -.021329, excess -.044833 C, marginal p=.0030, adjusted .0475. Its record-weighted, strict-coverage and bronze-excluded adjusted p values are .138, .997 and .208. Blue temperature excess -.108915 C in primary (marginal .009, maxT .116), -.143290 C in record-weighted sensitivity (maxT .022), -.043773 C in strict coverage (maxT .997), -.103504 C excluding bronze (maxT .136); blue nonexchangeable in consensus cohort. Red primary excess +.074965 C (maxT .731). No robust same hue-axis corrected result across sensitivities; do not suppress the borderline primary yellow and record-weighted blue findings or present them as universally reproduced. No adjusted precipitation score survives any geography-conditioned family. Null quantiles are not confidence intervals for an effect.

#### Interpretation
Compared with the prior breadth diagnostics (primary joint p=.3195), the observed climatic centroids show clearer within-genus associations, but their additional association after geography conditioning is small and sensitive to design. This is consistent with colour-related geographic sorting being encoded in known species distributions, rather than demonstrating fundamental niche preferences, local climatic selection or independent effects of pigments. Geography controls can remove part of the biological signal itself; the analysis cannot identify which historical or ecological mechanism produced these distributions. Label authentication, geographic effort, coarse gridding, taxonomic collisions and low consensus cohort mobility remain constraints. No claim of equality of fundamental niche widths or positions. Keep all-colour trait aggregation and held-out transfer as the main story; this is a supporting diagnostic.

#### Outputs
Actual local execution, 7,994 synchronized label permutations, seed 20261204. Independent relational source join and species means, both primary null expectations/variances, all permutation ranks, and prior cohort/mobility counts verified. 1,256 independent numerical checks, maximum absolute discrepancy 4.774847e-12; 1,440 direct mean checks, zero discrepancy. Figure S4: genus-only FE coefficients and geography-conditioned residual excess relative to marginal 95% null quantiles. Footnote layout corrected and figure visually checked. Reproduction archive MOIS_colour_climate_position_20261204.zip (1,213,000 bytes), SHA256 16e92dc9ed7c87438bd565010669fa1ad1d6d26cc3f3c0a597a2614442e0c77a, 12 verified manifest members. Executed analysis.py SHA256 be4f11ac7729a0775ce2fd75ef1e04401a3aa59d6404922f91265f9efe31f8fe; verify.py b42fac3064f3b37e091e1dee2c26bb090b9f1b9b0fe5b6572e2e1aceb7837602. Aggregate CSVs, null arrays, receipts, source-pinned code and PNG/SVG included; no raw species identities, coordinates, pixels or outside biological data. No independent CI rerun, new predictive fit, main merge or submission.

## S10 | Vegetation position and breadth

Source record: [MOIS_GEB_ALL_COLOUR_v04_VEGETATION_NICHE_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v04_VEGETATION_NICHE_ADDENDUM_20261204.md) (blob SHA 281dd2ab74dc3d41310deb3b45798989167b6c71). The following technical material is retained from that record; earlier version labels in provenance paragraphs refer to the historical analysis, not a new fit in this consolidation.

### Inputs and fixed support
Only existing MOIS data. Verified native incidence NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693, full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103, catalogue ZIP 422f6d6489e61c6e57c5d51db614e47f613039781a901e3fd3481c13b2b085c2 and environmental ZIP 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Used previously reconstructed native pairs, not a fresh original polygon overlay. Climate-position archive SHA256 16e92dc9ed7c87438bd565010669fa1ad1d6d26cc3f3c0a597a2614442e0c77a and all 12 manifest entries verified. Same 34,781 native-recorded keys, 2,271,852 incidences, 179,284,871 records, 12,295 complete environmental cells. Primary eligibility unchanged: >=10 complete occupied cells, >=80% coverage, >=50 complete-cell records; 23,231 keys in 5,284 genera.

Vegetation axes: NPP (2001–2023 mean kg C m^-2 yr^-1), NDVI (2001–2021 mean) and woody AGB (2020 Mg ha^-1, log1p transform). Source NPP retained unmodified, including 79 slightly negative environmental-frame values (minimum -0.004); no independent product audit or correction. These are environmental attributes of occupied grid cells, not productivity or biomass of the focal species. Standardize across complete cells; axis SDs .3746580, .1997810 and 1.7416175 log1p AGB. Position = mean standardized occupied-cell axis; breadth = log(1+RMS pairwise standardized difference between distinct cells). Record-weighted sensitivity uses distinct records without replacement, with same-cell differences zero. Mean squared dispersion is the expectation of the corresponding fixed-record subsample squared dispersion, not the expected transformed breadth.

### Analysis
Same hue-blind geography nuisance design as climate-position analysis (genus, spherical centroid, log RMS chord spread, log native footprint, log native records, absolute latitude, coverage, dominant sector affinity, quadratic and interaction terms), plus mean standardized temperature and log1p precipitation and separate log1p standardized climate RMS breadths (linear and quadratic terms and temperature x precipitation centroid interaction). Design rank 34 after genus demeaning. Position and breadth tested together as six outcomes, 54 hue-axis scores per complete palette. Genus-only descriptive reference and primary geography+climate comparison; four sensitivities as prior. Each hue score contrasts its mean residual with all other hues; genus FE coefficients are separate descriptive summaries with different weighting. Whole-key label shuffles preserve observed hue counts within genus alone or genus x native-footprint band x geographic affinity x recorded-count bin, as previous analyses. MaxT across all estimable scores within each cohort. 1,999 draws for each primary reference/conditional family; 999 per sensitivity. Seed 2026120402. No independent new validation or project-wide adjustment.

### Results

| Hue | Keys | Median NPP | Median NDVI | Median exp(mean log1p AGB)-1 |
|---|---:|---:|---:|---:|
| White |13395|.640075|.556953|27.977787|
| Yellow |4118|.591658|.523639|21.443190|
| Orange |156|.724201|.533577|23.203310|
| Red |681|.818945|.579499|34.224314|
| Pink |894|.645874|.544645|26.494784|
| Magenta |297|.611766|.523762|23.074983|
| Purple |777|.555083|.517923|22.591154|
| Blue |815|.599580|.535544|23.267651|
| Bronze |2098|.694592|.544075|23.622917|

Genus-only family p=.0005. Four maxT-supported genus-only scores: white NDVI position (excess +.004087; adjusted p=.0045), white log1p AGB position (+.028632; p=.0175), pink NDVI breadth (-.013342 log1p standardized RMS; p=.0295), blue NPP position (-.028048 kg C m^-2 yr^-1; p=.0005). Corresponding descriptive genus FE contrasts +.006794, +.047594, -.018085 and -.040822. Red has highest unadjusted median environmental positions but no red score passes genus-only maxT; do not conflate these results.

| Family | Keys | Mobile keys | Mixed strata | Estimable | MaxT p |
|---|---:|---:|---:|---:|---:|
| Genus-only reference |23231|17732|1868|54|.0005|
| Primary geography+climate |23231|8726|2282|54|.833|
| Record-weighted |23231|8726|2282|54|.313|
| Strict coverage |17133|6033|1572|54|.840|
| No bronze |21133|6791|1777|48|.989|
| Consensus-single |1919|63|27|30|.187|

No geography+climate-conditioned hue-axis score passes maxT in any cohort. Primary strongest nominal departure: bronze log1p AGB position excess -.009838 log units, marginal p=.046, adjusted p=.833. Record-weighted blue NDVI position marginal p=.008, adjusted .313; strict-coverage purple log1p AGB position marginal .041, adjusted .840; consensus yellow log1p AGB position marginal .019, adjusted .187. All retained in aggregate tables. These are conditional null diagnostics, not estimates of causal mediation or proof of equivalence. Joint adjustment does not isolate the unique role of climate relative to geography. The prior assemblage-level predictive gains from vegetation and current species-level conditional tests address different estimands.

### Integration and reproducibility
Together with the previous climate position and breadth diagnostics, the new results are consistent with most observed colour-environment associations being embedded in documented taxonomic and geographic representation. Geography and climate adjustment can remove biologically meaningful variation; these results neither identify the original mechanisms forming ranges nor establish absence of environmental selection. Independent perianth-colour authentication, complete flora sampling, explicit observer effort and new geographic validation remain absent. Avoid additional ad hoc splits searching for significant associations. Next prioritize a concise integration of all-colour assemblage prediction, shared-species variance and environmental diagnostics; preserve unresolved mechanistic hypotheses as such.

Actual local execution of 7,994 synchronized permutations. Independent pandas source join, sample moments, pseudoinverse, analytic conditional moments and all stored rank results: 3,220 numerical checks, max discrepancy 2.0605739337042905e-13. Direct mean checks 2,160, zero discrepancy. Prior cohort/per-hue counts and label mobility exactly match. First session-based invocation rejected before execution; synchronous run completed. Executed analysis.py SHA256 e564a8ab28a78b8d10c7bc632e08c618cda91d5b15558ab98edec44835faaf06; archived comment-only correction SHA256 af2def6fd978adfd0971409ebc40f48aed1e6b2f6938e4a9e84d271ce0bb1411; verify.py 2e9059a48d9ccbac7d082c7af1299a3fac082a44ac68efb0de3b2454f5ed0e86. Archive MOIS_colour_vegetation_niche_20261204.zip (3,356,589 bytes) SHA256 28d9df50f6329da73389d1caa4dd163e4b1d0513830e514f979d7e971a5d4051, all 12 manifest members verified. Figure S5 PNG/SVG visually checked; shows unadjusted position medians and standardized deviations from conditional nulls (not effect sizes), stars indicate cohort-specific maxT p < .05. No raw identities, occurrence records, images, external biological DB, independent CI run, main merge or submission. Main v0.4 unchanged.

## S11 | Conditional nulls and mechanism limits
Synchronized whole-species label draws preserve each species' geographic memberships; exchange within fixed genus/footprint/affinity strata and, where applicable, coarse range-mean climate strata. Occupied native cell bands: 1, 2–5, 6–20, 21–100, 101+; dominant six-sector affinity requires >=65%, otherwise mixed. Climate bins use native range-mean temperature and log(1+rainfall) median cutoffs, missing separate. These are conditioning choices, not randomizations of actual biological interventions. Some species cannot exchange labels, and additional restrictions reduce mobility. Diagnostic p-values are not independent across null families or overlapping analyses.

| Diagnostic | Result | Interpretation |
|---|---|---|
| Adjacent-cell nine-label JSD | observed .004095388, genus/width/affinity expected .004025834, p=.178 | No supported excess local similarity |
| Adjacent rainfall difference and JSD | unadjusted p=.040; Holm3=.120 | No corrected support |
| Signed wet-minus-dry nine-colour direction | joint p=.834 | No supported directional excess |
| Regional directional contrast | joint p=.291 (nine); .551 (white fixed) | No supported sector-specific shift |
| Heterogeneric nine-label match | +.485831 pp, p=.026; climate-conditioned Holm2=.080 | Sensitive to climate conditioning |
| Conditional nonwhite8 match, white fixed | +.394444 pp, p=.008; climate-conditioned Holm2=.182 | Sensitive to climate conditioning |
| Seasonal photo context | local seasonal incremental log-loss gain -.0003824, interval [-.0008363,.0000891] | No additional seasonal information demonstrated |
| Screened temporal primary 5 km, k10 | 20 focal/16 keys/2 spatial components; excess +1.5926 pp, p=.5622 | Under-supported; no robust excess |
| Screened temporal exploratory 5 km, k5 | 137 focal/71 keys/2 components; excess -.7088 pp, p=.8492 | Positive raw shift explained by tested null |
| Screened temporal exploratory remote 10 km, k5 | 42 focal/36 keys/4 components; excess -1.8663 pp, p=.6394 | Positive raw shift explained by tested null |

The original local-image screen was a one-AI candidate triage, not independent botanical authentication. Near/far windows were <=7 and 30–60 days, respectively, within the same year and radius. The remote k10 comparison has zero eligible focal records; missing is not a zero effect. The isolated white-fixed, component-equal k10 sensitivity gave p=.0348 but not species-equal p=.0912, was not multiplicity controlled and was sensitive to component removal. Report it, but do not promote it to primary evidence. The current dataset contains no reproductive fitness, flower abundance or verified shared pollinator data. Frequency-dependent selection and postglacial adaptation remain untested mechanisms. Geographic components are support diagnostics, not independent biological experiments.

## S12 | Source-to-claim evidence and archive identifiers
Paths below identify source files and completed analysis records. The added BHL source is independently sourced botanical-text information on the same recorded native memberships, not a new distribution sample. The earlier v0.2 figure package used signed aggregate result tables and computes a new descriptive entropy decomposition from the signed grid counts; original code and numerical outputs remain in the named archives.

| Evidence | Repository source at fixed commit | Reproduction archive |
|---|---|---|
| Native incidence source | Actions artifact 14710329666; catalogue 14166701658; environment 14397855889 | mois_14710329666.zip; mois_14166701658.zip; mois_14397855889.zip |
| Regional congeneric transfer | docs/MOIS_REGIONAL_TAXONOMIC_COLOUR_TRANSFER_20261129.md at 4b3e9cb3a300ca8e5220c1dc1fbd26c1bb8cd9be | MOIS_regional_taxonomic_transfer_20261129.zip |
| Modern environment and heterogeneric match | docs/MOIS_HETEROGENERIC_COLOUR_MATCHING_FREQUENCY_CONTEXT_20261129.md at c973e30d7d413a36a4c2555026e380efc6d4add9 | MOIS_frequency_context_20261129.zip |
| Adjacent-cell and directional tests | docs/MOIS_NATIVE_ADJACENT_BETA_NULL_20261125.md; docs/MOIS_ADJACENT_NATIVE_COLOUR_ENVIRONMENT_NULL_20261125.md; docs/MOIS_DIRECTIONAL_NATIVE_HUE_MOISTURE_NULL_20261126.md; docs/MOIS_REGIONAL_DIRECTIONAL_MOISTURE_HETEROGENEITY_20261126.md | MOIS_native_beta_null_20261125.zip; MOIS_adjacent_environment_20261125.zip; MOIS_directional_moisture_20261126.zip; MOIS_regional_moisture_20261126.zip |
| Seasonal context | docs/MOIS_SEASONAL_HETEROGENERIC_FREQUENCY_CONTEXT_20261130.md at 60f6ca5a60bcd81958834a3459a356be32fbf953 | MOIS_seasonal_frequency_20261130.zip |
| Screened temporal null | PR #211 comment 7335228964 | MOIS_screened_temporal_conditional_null_20261202.zip |
| Four-block contribution | docs/MOIS_MACRO_FOUR_BLOCK_ATTRIBUTION_20261202.md at 4f24ab89f208b941e7bff461325d266ffc3ca05e | MOIS_macro_four_block_attribution_20261202.zip |
| Footprint / historical diagnostic | docs/MOIS_WHITE_RANGE_HISTORICAL_CLIMATE_20261202.md at a8e41cfdc55ddd603d1950054b054fc25bbdaa82 | MOIS_white_range_historical_climate_20261202.zip |
| Rarefied transfer | docs/MOIS_RECORD_STANDARDIZED_FOOTPRINT_TRANSFER_20261202.md at d046b6b6902e266b0a308093c306ece1d7cd6641 | MOIS_record_standardized_footprint_transfer_20261202.zip |
| All-colour representation, palette-conditioned transfer | docs/MOIS_ALL_COLOUR_ASSEMBLAGE_20261202.md at df30f94e14f890db9d3d38ae5ed9d313d27c3258 | MOIS_all_colour_assemblage_20261202.zip |
| Record weighting | docs/MOIS_RECORD_DENSITY_DECOMPOSITION_20261202.md at ca4ce379aaca017a6bcf80443550bc1bd8f66cf4 | MOIS_record_density_decomposition_20261202.zip |
| Botanical-text matched comparison | scripts/analysis/mois_independent_bhl_matched_turnover_20261206.py at 0e95ac32b1fd2a30aff13334b43876db338e6450; S15 | Actions run 47629252207; artifact 15978727419; exact CSVs retained in results/mois_independent_bhl_matched_turnover_20261206/ |
| Exact botanical-text summary / Figure S13 | scripts/analysis/mois_bhl_manuscript_summary_20261206.py | results/mois_independent_bhl_manuscript_20261206/verification_manifest.json |

Native incidence digest b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693. Source-level GBIF attribution is the frozen receipt's citation (1 November 2026; DOI 10.15468/dl.jeesns); confirm publication access/citation before submission. Figure source hashes and member validation are in figure_receipt.json of the accompanying local figure package. See the current figure correspondence in S13. Original archive names and numerical definitions are preserved.

### S12.1 | Fixed source documents integrated into this supplement

All following paths are pinned to the parent commit of v0.9 (20d0f15132dc45c58b96f8b7e2a854d95ae332e2); exact blob hashes recorded when fetched.

| Material | Source record | Git blob SHA |
|---|---|---|
| base | [MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v04_20261203.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v04_20261203.md) | 2d672d0c2547a1c1eb7f2efcda0fd8226d084dba |
| all | [MOIS_ALL_COLOUR_ASSEMBLAGE_20261202.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/docs/MOIS_ALL_COLOUR_ASSEMBLAGE_20261202.md) | 7ef55c44b258c31f210325e04ccf915004e86d5e |
| blocks | [MOIS_MACRO_FOUR_BLOCK_ATTRIBUTION_20261202.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/docs/MOIS_MACRO_FOUR_BLOCK_ATTRIBUTION_20261202.md) | 0eb2835bfc0599d4e5979560ec990bfab57f5840 |
| scale | [MOIS_TRAIT_TURNOVER_SCALE_SYNTHESIS_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/docs/MOIS_TRAIT_TURNOVER_SCALE_SYNTHESIS_20261204.md) | 86bcff6a84b5b7c1adac82f96f5b3fcfbff2ceef |
| genus | [MOIS_GEB_ALL_COLOUR_v05_GENUS_TURNOVER_DECOMPOSITION_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v05_GENUS_TURNOVER_DECOMPOSITION_ADDENDUM_20261204.md) | 7923090801c656499b2f5878b67d0276d38403f7 |
| buffer | [MOIS_GEB_ALL_COLOUR_v05_BUFFERED_TRANSFER_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v05_BUFFERED_TRANSFER_ADDENDUM_20261204.md) | d8d5ed7db3c1f75997850ad9e57afe309ce6b1dc |
| membership | [MOIS_GEB_ALL_COLOUR_v04_MEMBERSHIP_DIVERSITY_ADDENDUM_20261203.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v04_MEMBERSHIP_DIVERSITY_ADDENDUM_20261203.md) | c8c0a3bc66ebca0b2115c7a39c6c94a52b54ffdb |
| breadth | [MOIS_GEB_ALL_COLOUR_v04_CLIMATE_NICHE_BREADTH_ADDENDUM_20261203.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v04_CLIMATE_NICHE_BREADTH_ADDENDUM_20261203.md) | 1562dcc5a8f63d85cfd65843f99df9283839664d |
| position | [MOIS_GEB_ALL_COLOUR_v04_CLIMATE_NICHE_POSITION_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v04_CLIMATE_NICHE_POSITION_ADDENDUM_20261204.md) | 080aa37bb1b00cab9338813571b594563524466b |
| vegetation | [MOIS_GEB_ALL_COLOUR_v04_VEGETATION_NICHE_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v04_VEGETATION_NICHE_ADDENDUM_20261204.md) | 281dd2ab74dc3d41310deb3b45798989167b6c71 |
| quality | [MOIS_GEB_ALL_COLOUR_v07_PHOTO_LABEL_CONSISTENCY_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v07_PHOTO_LABEL_CONSISTENCY_ADDENDUM_20261204.md) | 1ab2bae53264bfa54056b857ada91fd91848f62b |
| selection | [MOIS_GEB_ALL_COLOUR_v08_AGREEMENT_SELECTION_ADDENDUM_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/manuscript/MOIS_GEB_ALL_COLOUR_v08_AGREEMENT_SELECTION_ADDENDUM_20261204.md) | c79092ebd7cb1713520c7c1ed693c69099440ddb |
| literature | [MOIS_LITERATURE_POSITIONING_20261204.md](https://github.com/zuizui0223/mois/blob/20d0f15132dc45c58b96f8b7e2a854d95ae332e2/docs/MOIS_LITERATURE_POSITIONING_20261204.md) | 50e9ea4796c16cd6a154a2a9581d5bf2bde49a86 |

## S13 | Figure correspondence and evidence package

The present main manuscript uses four main figures. Figures 1 and 3 reproduce the verified v0.6 files unchanged; Figure 4 preserves the v0.9 summary. Figure 2 is replaced with the reviewer-audit comparison of absolute and relative growth under archived global, genus and strict expectations. The earlier v0.6 Figure 4 is now Figure S1. This supplement uses the following current names. Historical figure identifiers in source-verification text above remain provenance.

| Current figure | File stem (PNG and SVG) | Content and source |
|---|---|---|
| Fig. 1 | figures/Fig1_turnover | Species and colour TV, conditional expectation across lags; v0.6 Fig1 |
| Fig. 2 | figures/Fig2_taxonomic_null_context | Observed and expected absolute contrast growth and relative B shares; S4.1 |
| Fig. 3 | figures/Fig3_buffered_transfer | Guarded transfer and signed contrast error decomposition; v0.6 Fig3 |
| Fig. 4 | figures/Fig4_label_selection | New summary of label/selection sensitivities from S7–S8 |
| Fig. S1 | supplementary/FigS1_realized_contrasts | Earlier v0.6 Fig4; exact contrast magnitudes under shared-key and independent-cell expectations |
| Fig. S2 | supplementary/FigS2_membership_conditioned_diversity | Membership-conditioned alpha and beta diagnostics |
| Fig. S3 | supplementary/FigS3_colour_niche_breadth | Climate breadth |
| Fig. S4 | supplementary/FigS4_colour_climate_position | Climate position |
| Fig. S5 | supplementary/FigS5_colour_vegetation_niche | Vegetation position and breadth |
| Fig. S6 | supplementary/FigS6_turnover_across_scales | Original detailed multi-lag analysis |
| Fig. S7 | supplementary/FigS7_contrast_growth | Nested conditional expectation growth |
| Fig. S8 | supplementary/FigS8_genus_turnover_decomposition | Full observed/expected and predictive-error components |
| Fig. S9 | supplementary/FigS9_label_quality | Detailed repeated-photo sensitivity |
| Fig. S10 | supplementary/FigS10_agreement_selection | Detailed matched selection and fixed-target MSE |
| Fig. S11 | supplementary/FigS11_stochastic_assembly | Earlier v0.4 Fig6; shared-key JS realizations and exact squared contrasts |
| Fig. S12 | supplementary/FigS12_spatial_prediction_limits | Earlier v0.3 Fig5; mean prediction and spatial calibration |
| Fig. S13 | figures/mois_independent_bhl_20261206/FigS13_independent_bhl | Four-class botanical-text/photograph comparison; S15; PDF/SVG/PNG |

### Supplementary figure captions

**Figure S1.** Exact full9 contrast magnitude under the buffered geographic designs. (a) Ratios of mean-probability, shared-key and independent-cell expected Q to observed Q, at projected lags of 100–1,000 km, for both guards. (b) Shared-key expected Q for global, genus and full probabilities at the 500-km guard. Ratios are not explained variance or point accuracy; pair sets change with lag.

**Figure S2.** Within-cell distinct-species colour diversity and membership-normalized between-cell squared contrast versus global, genus and genus/footprint/affinity fixed-count nulls. Full9 and fixed7 preserve their observed retained memberships; intervals are conditional permutation quantiles.

**Figure S3.** Recorded geographic and climatic breadth and climate-breadth residual scores by hue. RMS metrics are based on complete occupied cells. Geography-conditioned excess is displayed against marginal conditional null ranges, not effect confidence intervals.

**Figure S4.** Recorded temperature and precipitation positions by hue, including genus-only descriptive differences and geography-conditioned residual excess. Null quantiles are marginal; corrected significance is assessed across hue-axis scores.

**Figure S5.** Recorded NPP, NDVI and woody AGB niche positions and breadths. Standardized departures from conditional nulls are not biological effect sizes. Stars indicate within-cohort maxT-adjusted p<.05. Original source units and complete-cell criteria retained.

**Figure S6.** Original multi-lag species/colour contrasts and conditional-null and held-out prediction diagnostics. Lags are projected cardinal offsets. All-pair and common-anchor supports differ, and fixed7 observed-count analysis differs from conditional7 prediction.

**Figure S7.** Exact arithmetic components of mean squared-contrast growth, 100 to 2,000 km: global membership/count expectation, additional stratified expectation and residual, by palette and geographic support. Not a causal variance allocation.

**Figure S8.** Observed and strict expected B, W and cross terms and the corresponding decomposition of incremental full-model prediction gain. Retain the negative cross terms and fixed-prediction total resampling intervals; no separate component-specific significance test.

**Figure S9.** Repeated-photo sensitivity: observed B/W/cross growth shares across label cohorts, buffered cell composition MSE gains, and full-minus-genus signed-contrast gain by lag. Broad agreement is not independent botanical authentication; retained keys differ by cohort.

**Figure S10.** Matched-selection comparisons: B share versus 99 conditional reference selections per design; change in additional predictive gain with distance under three train/target designs; absolute full-model MSE on fixed actual targets. Nineteen prediction reference selections; central ranges describe conditional selections, not independent-region confidence intervals.

**Figure S11.** Shared-species categorical realizations in the original six-sector folds, with 499 draws per model/fold and a separate observed-count conditional null. Mean adjacent JS relative to observation in full9 and conditional7; exact full9 squared-contrast identity contrasts mean probabilities, shared species and independent cells. Quantiles are conditional simulation ranges; the observed-count null uses target label counts.

**Figure S12.** Original scale-specific point-prediction evaluation: relative MSE gains for entropy, within-sector centered entropy, signed adjacent composition and signed adjacent entropy; predicted versus observed adjacent JS divergence. Plug-in entropy and divergence describe mean probabilities rather than realized labels. Fixed-loss spatial-block resample intervals do not capture model refit uncertainty.

Sources for Figures 1-4 and S1-S12 are pinned in the earlier v0.9 receipt and the v0.10 reviewer-audit package. Figure S13 is a separate v0.12 addition with its own aggregate-input verification manifest (S15); the older ZIP is not described as containing it. The new archive MOIS_v010_review_figures_and_evidence_20261205.zip (3,437,153 bytes, SHA256 c69764eaecd7701ddefc99276f43aad892dda94f68345377afbed470a643312b, 53 verified manifest entries) contains four main and twelve supplementary PNG/SVG figure pairs, the reviewer audit scripts, component comparison tables, provenance checks and prior figure receipts. Fifteen figure pairs are unchanged; only Fig. 2 is replaced. All 16 PNGs verified and SVG XML parsed. No raw images or individual records. Figure 4 panels explicitly use distinct spatial supports: original eligible cells, 3,225 common cells, 38 tiles/3,305 cells, and 32 common endpoint tiles within 35 tiles. The package includes four main and twelve supplementary figures in PNG/SVG, the new figure's extracted aggregate input tables and the build script. It is not a public deposit. The complete earlier v0.2 atlas package is still unavailable in the working directory; its older geographic maps are not represented as recovered figure assets. The all-colour geographic composition and representation results remain in S2 and source records.

## S14 | Remaining submission gates

v0.18 adds S28: all 15 folds and 96 four-loss reference tests completed. The earlier common-predictor and BHL tree-null archives were independently byte-verified in the four-loss run, in addition to the verified Baseflor archive. The three new result ZIPs have not been separately byte-verified. No universal signed advantage or causal interpretation, and the global six-sector Baseflor gate remains HOLD. Permanent reviewer access and independent phenotype and occurrence validation are still open.

v0.17 adds S26 and preserves the older technical detail in S27. The previous BHL signed and northern Baseflor result archives and all 14 CSVs were byte-verified in the common-predictor workflow; its new result archive is not separately verified. Identical predictors now support the bounded Baseflor mean-bias dissociation, not a universal advantage of signed prediction. Independent occurrence/phenotype validation and global six-sector source support remain open.

The v0.16 addition (S24–S25) qualifies a separately compiled general-flower source and reproduces constrained-tree information for signed prediction on a distinct northern target. The positive absolute genus-prior cell result does not reproduce. Global six-sector replication remains HOLD. The recovered Baseflor workbook and qualification ZIP/member hashes were verified in execution; new result archive bytes, source reuse terms, independent occurrence/phenotype validation and permanent reviewer access remain open.

The v0.15 addition (S18–S22) completes the retrospective exact-tip analysis chain on the selected matched labels. It does not close expert phenotype validation, independent geographic sampling, tree uncertainty, or the source-selection limitation. All five result archives have reported hashes in their original receipts; independent ZIP/member verification and permanent reviewer access are pending. The new main-text Table 3 summarizes the signed donor and constrained-tree comparisons; earlier figures are unchanged.

The previous revision integrated independent botanical-text information on matched memberships and verified full-precision BHL aggregates. The current revision adds the completed accepted-identity replay and conditional spatial block resampling in S16; original labels, target memberships and turnover estimates are unchanged. The subsequent S17 analysis adds matched environmental fits and conditional fixed-loss resampling; it adds no causal tests or source-difference significance tests. The original nine-class source catalogue still records botanical_petal_hue_validated=false and flower_color_at_occurrence_measured=false; these source flags are unchanged and do not measure misclassification. External text agreement does not convert them to validated labels.

The completed BHL workflow checks source hashes and replays the native-assignment totals; it provides neither expert flower-organ assessment nor independently sampled geographic assemblages. Its text-derived cohort is selected by label eligibility. The accepted-identity audit in S16 verifies zero overlapping WCVP IDs and unchanged prediction gains after both matched-pool and parent-pool guards. Its conditional fixed-loss intervals exclude refitting and label uncertainty. The additional spatial buffer in the photographic tile design must not be attributed to the BHL sector design.

Exact original image-to-modal-label thresholds and tie rules, complete environmental product metadata, GBIF contributing-dataset attribution and licence checks, anonymous reproduction access, final typesetting, full-text literature comparisons and author/coauthor approval remain open. The NHM botanical-source title, contributors, DOI and stated Attribution licence have been verified; this does not close the other source-product attribution gates. Do not claim a systematic literature review, a complete flora census, expert-validated colour labels, a new general beta-diversity index, causal taxonomic/environmental mechanisms, neutral evolution or a universally transferable distance rule. Previous manuscripts remain available as versioned records.

## S15 | Botanical-text comparison on matched recorded memberships

### S15.1 | Source, parser and exact-name eligibility

The NHM dataset *Angiosperm functional traits extracted from botanical descriptions* (Araujo, Hartley & Brummit, 2026; https://doi.org/10.5519/p3dm31kc) describes automated extraction with the ADEPT pipeline. We used the BHL-derived evidence table archived in the island repository at ecb9ec4444d81cbad2f5e0ef421bdd8aa94a2194, path data/v2/staging/traits/direct_llm_pilot/20260808_nhm_adept_bhl/nhm_adept_bhl_evidence.csv.gz. This frozen derivative, not the complete current NHM dataset, defines the analysis input. The portal's title, contributor names, year, DOI and listed Creative Commons Attribution licence were checked on 6 December 2026 at https://data.nhm.ac.uk/dataset/angiosperm-functional-traits-extracted-from-botanical-descriptions. Contributor spelling follows its citation. The portal contains other source datasets; they are not pooled here.

The source gzip SHA256 is e392e51671a11438f054d332616a81741bccd6e61c6b000790efef264d36f39a. The prior source inventory verified 701,079 compressed bytes, gzip integrity, 27,095 total evidence rows, and 21,712 rows with trait_name=flower_primary_color for 7,966 species. Rows are extracted evidence entries rather than independent specimens or expert assessments. Both this archive and every original native-membership source were fixed before the completed comparison.

| Reference | Eligible evidence rows | Species with relevant fields | One resolved broad class | Multiple classes | Unresolved | Unparsed fields |
| --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla | 11,280 | 4,601 | 2,345 | 1,395 | 861 | 1,581 |
| Plus generic flower | 21,325 | 7,852 | 3,654 | 2,129 | 2,069 | 4,012 |

The primary code identifier explicit_perianth admits only petal/corolla fields; the sensitivity additionally admits generic flower fields. Labellum-only descriptions are excluded; sepal and tepal fields are not recognized by this parser. Source text is split into eligible semicolon-delimited fields and comma-delimited colour terms. Every term in an eligible field must be in the following fixed vocabulary.

| Broad class | Accepted terms |
|---|---|
| white | white, whitish, cream, creamy, ivory |
| yellow_orange | yellow, yellowish, orange, orangish, golden, gold, straw, stramineous, ochre |
| red_pink | red, reddish, pink, pinkish, rose, roseate, maroon, scarlet, crimson, magenta, fuchsia, peach, cherry, coral |
| blue_purple | blue, bluish, azure, purple, purplish, violet, violaceous, lilac, mauve, mauvish, lavender, plum |

Any eligible field with an unknown or out-of-palette token marks the species unresolved, even when another field for that species resolves successfully. Green, brown, black, compound expressions and unmatched qualifiers are not silently assigned to a broad class. Otherwise, class sets are combined over all retained records. One resulting class is an operational single-class description; multiple original shades can collapse into one broad class. A species with several broad classes is excluded from turnover/prediction but retained for resolved-set compatibility. These decisions do not establish biological monomorphism.

Exact binomials are joined to unique photographic catalogue names; every duplicated MOIS name is excluded. No BHL synonym reconciliation is performed. Photographic yellow/orange, red/pink/magenta and blue/purple categories are collapsed as above; bronze has no mapping. The broad text and photograph class need not agree for inclusion. The generic-flower cohort overlaps the primary cohort and is a sensitivity, not an independent second replication.

### S15.2 | Agreement denominators and category distributions

Agreement and compatibility are computed before the native-support filter. The single-class denominator requires one resolved text class and a mappable photograph class. Compatibility asks whether the photograph class occurs in any resolved text class set and includes multiple-class descriptions. Unresolved sets and unmappable photograph labels are excluded from that compatibility denominator.

| Reference | Exact matched names | Single-class comparison N | Agreement | Resolved-set comparison N | Set compatibility | Photograph white | Text white |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla | 2670 | 1177 | 729/1177 (61.94%) | 2042 | 1435/2042 (70.27%) | 705 (59.90%) | 394 (33.47%) |
| Plus generic flower | 4441 | 1798 | 1149/1798 (63.90%) | 3125 | 2250/3125 (72.00%) | 1067 (59.34%) | 606 (33.70%) |

The two full confusion tables retain off-diagonal disagreements. Rows are botanical-text classes; columns are photograph classes. They are cross-source agreement tables, not accuracy tables, because neither axis is independently authenticated truth.

**Petal/corolla**

| Text class / photograph class | white | yellow_orange | red_pink | blue_purple | Text row total |
| --- | --- | --- | --- | --- | --- |
| white | 363 | 14 | 12 | 5 | 394 |
| yellow_orange | 82 | 233 | 11 | 5 | 331 |
| red_pink | 97 | 7 | 54 | 9 | 167 |
| blue_purple | 163 | 10 | 33 | 79 | 285 |
| Photograph column total | 705 | 264 | 110 | 98 | 1177 |

**Plus generic flower**

| Text class / photograph class | white | yellow_orange | red_pink | blue_purple | Text row total |
| --- | --- | --- | --- | --- | --- |
| white | 558 | 21 | 16 | 11 | 606 |
| yellow_orange | 140 | 407 | 11 | 6 | 564 |
| red_pink | 125 | 6 | 77 | 15 | 223 |
| blue_purple | 244 | 10 | 44 | 107 | 405 |
| Photograph column total | 1067 | 444 | 148 | 139 | 1798 |

In the primary matched-name pool, photograph white is 59.90% and text white is 33.47%. These differences cannot be generalized to worldwide flower frequencies. They may combine source errors, extraction conventions, phenotype variation and differences between the recorded organs or phenotypic summaries. Their causes were not distinguished in this comparison. The archive duplicates each reference's confusion matrix under the 20- and 50-key filenames because agreement is calculated before cell thresholds; the duplicate SHA256s are expected.

### S15.3 | Native pool, geographic support and exact expectations

The completed workflow replayed the frozen 25-subpoint TDWG3 assignment and recovered 9,288 strict and 10,391 moderate-assigned source cells. The strict native-membership checks recovered 34,781 parent keys, 2,271,852 incidences, 179,284,871 records, 9,195 nonempty cells and 5,389 parent cells with at least 100 keys. This is a source consistency replay, not an independent native-status validation.

For each reference, the native pool includes all matched source keys with native membership. The pool's incidence total covers its complete recorded footprint. Eligible evaluation cells require at least 100 keys in the parent native catalogue and at least 20 or 50 matched keys. The reported pool incidences are not the counts within the eligible evaluation cells, and the aggregate output does not report the latter counts. A key is not renamed or merged through the WCVP accepted identifier.

| Reference / matched-key threshold | Native pool keys | Full-pool native incidences | Eligible cells | Common anchor-directions | 100-km pairs | 2,000-km pairs |
| --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla, >=20 | 1129 | 175,115 | 2987 | 127 | 3411 | 756 |
| Petal/corolla, >=50 | 1129 | 175,115 | 1044 | 12 | 1069 | 169 |
| Plus generic flower, >=20 | 1732 | 252,856 | 3707 | 191 | 4407 | 1061 |
| Plus generic flower, >=50 | 1732 | 252,856 | 1724 | 32 | 1832 | 319 |

Pairs run in positive x/y directions at offsets of 1, 2, 5, 10 or 20 cells in EPSG:6933. They remain in the same coarse geographic sector. Thus the term all_pairs denotes all eligible axial pairs in this construction, not all pairs in geodesic-distance bins. The six sectors combine three longitude bands (<-30 degrees, -30 to <60 degrees, and >=60 degrees) with hemisphere. Common support retains origin-direction combinations with a valid endpoint at every offset; one origin may supply both directions. These are repeated spatial comparisons, not independent sites at every offset.

Species memberships, palette and eligible edges are identical between label sources within a cohort. The global expectation uses each source's own four-class marginal counts over its complete matched native pool. Genus and strict expectations retain each source's own stratum counts. Strict strata combine genus, full native footprint bins (1, 2-5, 6-20, 21-100, 101+ cells) and sector affinity (at least 65% of incidences in one sector, otherwise mixed). The exact finite-count formula is the same as main Section 2.2. The conditional nulls use observed stratum counts throughout the pool and are descriptive expectations, not withheld-label predictions.

**Primary reference: total variation at all five offsets.**

| Support | Projected offset (km) | Pairs | Species TV | Photograph colour TV | Text colour TV |
| --- | --- | --- | --- | --- | --- |
| Eligible axial pairs | 100 | 3411 | 0.349481 | 0.064647 | 0.079581 |
| Eligible axial pairs | 200 | 2665 | 0.403444 | 0.070038 | 0.087817 |
| Eligible axial pairs | 500 | 1946 | 0.511165 | 0.083140 | 0.102484 |
| Eligible axial pairs | 1000 | 1455 | 0.614911 | 0.095243 | 0.116283 |
| Eligible axial pairs | 2000 | 756 | 0.719526 | 0.113599 | 0.121734 |
| Common anchor-directions | 100 | 127 | 0.305283 | 0.050624 | 0.060929 |
| Common anchor-directions | 200 | 127 | 0.382941 | 0.061312 | 0.074294 |
| Common anchor-directions | 500 | 127 | 0.480214 | 0.074394 | 0.085340 |
| Common anchor-directions | 1000 | 127 | 0.588274 | 0.084567 | 0.103368 |
| Common anchor-directions | 2000 | 127 | 0.731647 | 0.112696 | 0.120318 |

**Primary reference: observed and global-expected squared contrasts.**

| Support | Offset (km) | Photograph Q | Photograph E_global(Q) | Text Q | Text E_global(Q) |
| --- | --- | --- | --- | --- | --- |
| Eligible axial pairs | 100 | 0.008727 | 0.009003 | 0.012192 | 0.011460 |
| Eligible axial pairs | 200 | 0.010115 | 0.010456 | 0.014454 | 0.013309 |
| Eligible axial pairs | 500 | 0.013980 | 0.013617 | 0.019070 | 0.017333 |
| Eligible axial pairs | 1000 | 0.017699 | 0.016730 | 0.023619 | 0.021295 |
| Eligible axial pairs | 2000 | 0.024811 | 0.020100 | 0.026267 | 0.025585 |
| Common anchor-directions | 100 | 0.005186 | 0.006226 | 0.007333 | 0.007926 |
| Common anchor-directions | 200 | 0.008025 | 0.008148 | 0.009723 | 0.010372 |
| Common anchor-directions | 500 | 0.010830 | 0.010990 | 0.013099 | 0.013989 |
| Common anchor-directions | 1000 | 0.015466 | 0.014126 | 0.019478 | 0.017981 |
| Common anchor-directions | 2000 | 0.025015 | 0.019709 | 0.026044 | 0.025088 |

For every reference, source and support, endpoint growth is delta Q = mean Q(2,000 km) - mean Q(100 km); the global expected growth is formed analogously. The observed/global ratio is a ratio of these differences. It is not the TV ratio, a fitted slope, a comparison with the expectation at 2,000 km alone, or a percentage of variance explained. The genus/observed and strict/observed ratios can exceed one.

| Reference / threshold | Source | Pair support | Observed Q growth | Global expected growth | Observed / global | Genus / observed | Strict / observed |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla, >=20 | Photograph | Eligible axial pairs | 0.016084 | 0.011096 | 1.449516 | 0.878524 | 1.128054 |
| Petal/corolla, >=20 | Photograph | Common anchor-directions | 0.019829 | 0.013483 | 1.470727 | 0.967962 | 1.196123 |
| Petal/corolla, >=20 | Botanical text | Eligible axial pairs | 0.014075 | 0.014124 | 0.996519 | 1.123775 | 1.064680 |
| Petal/corolla, >=20 | Botanical text | Common anchor-directions | 0.018711 | 0.017162 | 1.090252 | 1.179493 | 1.133215 |
| Petal/corolla, >=50 | Photograph | Eligible axial pairs | 0.011815 | 0.005872 | 2.012120 | 0.818469 | 1.070897 |
| Petal/corolla, >=50 | Photograph | Common anchor-directions | 0.005050 | 0.004491 | 1.124421 | 0.866831 | 1.182770 |
| Petal/corolla, >=50 | Botanical text | Eligible axial pairs | 0.009120 | 0.007474 | 1.220183 | 1.232296 | 1.182366 |
| Petal/corolla, >=50 | Botanical text | Common anchor-directions | 0.008783 | 0.005716 | 1.536392 | 0.966145 | 1.020820 |
| Plus generic flower, >=20 | Photograph | Eligible axial pairs | 0.012831 | 0.009599 | 1.336634 | 1.046926 | 1.082117 |
| Plus generic flower, >=20 | Photograph | Common anchor-directions | 0.012344 | 0.010654 | 1.158596 | 1.263294 | 1.274196 |
| Plus generic flower, >=20 | Botanical text | Eligible axial pairs | 0.014695 | 0.012153 | 1.209126 | 0.970523 | 1.001462 |
| Plus generic flower, >=20 | Botanical text | Common anchor-directions | 0.017655 | 0.013488 | 1.308894 | 1.019077 | 1.013738 |
| Plus generic flower, >=50 | Photograph | Eligible axial pairs | 0.007336 | 0.004754 | 1.543052 | 1.225674 | 1.245593 |
| Plus generic flower, >=50 | Photograph | Common anchor-directions | 0.005683 | 0.004327 | 1.313320 | 1.070569 | 1.183098 |
| Plus generic flower, >=50 | Botanical text | Eligible axial pairs | 0.007471 | 0.006019 | 1.241356 | 1.042426 | 1.063891 |
| Plus generic flower, >=50 | Botanical text | Common anchor-directions | 0.010852 | 0.005478 | 1.981040 | 0.805761 | 0.983739 |

The primary all-pair ratios are 1.449516 for photographs and 0.996519 for text; common anchors give 1.470727 and 1.090252. The text result therefore lacks the pronounced excess magnitude of the broad full9 catalogue, on this selected four-class support. The approximately unit ratio is not evidence from an equivalence test. The contrasts were not accompanied by new permutation tests, confidence intervals, or a test of the source difference. At the 50-key threshold, only 12 primary or 32 generic-flower origin-directions remain on common support. The larger ratios in some selected supports should not be given the same geographic scope as the broader comparisons.

### S15.4 | Sector prediction, pooled loss and negative sensitivities

For each target sector, every source key with any recorded native incidence in that sector is removed from training, including keys occurring only in low-richness cells. Training-only global priors use a half-count per colour; genus priors add five observations distributed as that global prior and fall back to it for unseen genera. The two label sources are fitted and scored separately. This is not training on photographs and testing on text. Prediction averages label probabilities over known target memberships; species occurrence is not predicted.

The pooled gain is 1 - sum_z(n_z MSE_genus,z)/sum_z(n_z MSE_global,z). Each cell's loss averages across four class proportions, so this equals the relative reduction in pooled cell-level loss. It is not the arithmetic mean of regional percentage gains. Absolute MSE and percentage gains from different label sources are not direct tests of measurement accuracy because response distributions differ.

| Reference / threshold | Source | Cells | Pooled global MSE | Pooled genus MSE | Relative gain | Improved sectors / eligible | Smallest sector cells |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla, >=20 | Photograph | 2987 | 0.005632038 | 0.004895367 | 13.08% | 6/6 | 56 |
| Petal/corolla, >=20 | Botanical text | 2987 | 0.005748800 | 0.004848881 | 15.65% | 6/6 | 56 |
| Petal/corolla, >=50 | Photograph | 1044 | 0.003774407 | 0.003482819 | 7.73% | 4/5 | 1 |
| Petal/corolla, >=50 | Botanical text | 1044 | 0.002843726 | 0.002438703 | 14.24% | 5/5 | 1 |
| Plus generic flower, >=20 | Photograph | 3707 | 0.005778576 | 0.005203073 | 9.96% | 6/6 | 96 |
| Plus generic flower, >=20 | Botanical text | 3707 | 0.006575084 | 0.005746370 | 12.60% | 6/6 | 96 |
| Plus generic flower, >=50 | Photograph | 1724 | 0.003764452 | 0.003468449 | 7.86% | 5/6 | 9 |
| Plus generic flower, >=50 | Botanical text | 1724 | 0.004567033 | 0.004036493 | 11.62% | 4/6 | 9 |

**Primary reference, >=20 matched keys: all sector losses.** Target keys and keys with a training congener count the complete sector footprint, not just keys occurring in eligible evaluation cells.

| Sector code | Source | Cells | Train keys | Target-sector keys | Target keys with training congener | Global MSE | Genus MSE | Gain |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | Photograph | 1094 | 472 | 657 | 261 | 0.006791497 | 0.006424305 | 5.41% |
| 0 | Botanical text | 1094 | 472 | 657 | 261 | 0.006272541 | 0.005639703 | 10.09% |
| 1 | Photograph | 398 | 891 | 238 | 108 | 0.005494639 | 0.005345536 | 2.71% |
| 1 | Botanical text | 398 | 891 | 238 | 108 | 0.006157401 | 0.005394912 | 12.38% |
| 2 | Photograph | 693 | 808 | 321 | 157 | 0.003151294 | 0.002718189 | 13.74% |
| 2 | Botanical text | 693 | 808 | 321 | 157 | 0.003088436 | 0.002508603 | 18.77% |
| 3 | Photograph | 56 | 1013 | 116 | 60 | 0.005887248 | 0.004916770 | 16.48% |
| 3 | Botanical text | 56 | 1013 | 116 | 60 | 0.009128958 | 0.005822706 | 36.22% |
| 4 | Photograph | 683 | 763 | 366 | 168 | 0.004936911 | 0.003808537 | 22.86% |
| 4 | Botanical text | 683 | 763 | 366 | 168 | 0.006502539 | 0.005340766 | 17.87% |
| 5 | Photograph | 63 | 990 | 139 | 60 | 0.020963321 | 0.011213859 | 46.51% |
| 5 | Botanical text | 63 | 990 | 139 | 60 | 0.012160625 | 0.007211437 | 40.70% |

**All negative sector-gain sensitivities.** These rows are retained alongside the positive pooled gains. Full sector results, including all positive rows, are in sector_transfer.csv.

| Reference / threshold | Sector code | Source | Cells | Gain |
| --- | --- | --- | --- | --- |
| Petal/corolla, >=50 | 1 | Photograph | 88 | -8.47% |
| Plus generic flower, >=50 | 1 | Photograph | 143 | -1.95% |
| Plus generic flower, >=50 | 1 | Botanical text | 143 | -2.87% |
| Plus generic flower, >=50 | 5 | Botanical text | 25 | -22.62% |

The primary comparison improves all six sectors for both sources. The >=50 primary reference has no eligible cells in one sector and only one in another. Folds overlap in their training sets and are not six independent experiments. No spatial guard is applied in this supplementary design. The original design excluded source keys rather than accepted identities. The subsequent S16 audit verifies no accepted-ID overlap under the frozen crosswalk and unchanged gains under a parent-catalogue identity guard. Cohort membership is determined using full text and mappable photograph labels before prediction splits. The comparison remains conditional on selected taxa and known memberships, not blind external validation or independent geographic sampling.

### S15.5 | Figure S13 and interpretation

**Figure S13.** Botanical-text and photographic labels on matched native records

**(A)** Mean species and four-class colour total variation across 100, 200, 500, 1,000 and 2,000 km cardinal grid offsets in EPSG:6933, using the primary petal/corolla cohort and at least 20 matched keys per evaluation cell. The matched native pool contains 1,129 source keys and 175,115 incidences across its full native footprint. Evaluation is restricted to 2,987 cells that also contained at least 100 keys in the original native catalogue; the 175,115 incidences are not all within those eligible cells. Positive horizontal/vertical pairs must remain within the same coordinate sector. Pair counts decrease from 3,411 to 756 between the endpoint offsets. These are projected offsets, not geodesic distance bins, and “all pairs” refers only to those eligible axial pairs. Categorical aggregation necessarily contracts total variation; a low colour/species ratio alone does not demonstrate ecological equivalence.

**(B)** Observed growth in pair-mean squared colour contrast, delta Q = mean Q(2,000) − mean Q(100), divided by the corresponding growth under the global fixed-count label expectation. Colours identify the label source; filled circles show all eligible axial pairs and open squares the origin–direction combinations valid at every lag. Horizontal connecting segments link the two support definitions and are not uncertainty intervals. The vertical dashed line marks a ratio of one, not a significance threshold. Cohorts differ by botanical field eligibility and the minimum number of matched keys per evaluation cell (20 or 50). Common-anchor counts are 127 and 12 for petal/corolla, and 191 and 32 when generic flower fields are included. An origin can contribute two directions. The primary photo/BHL ratios are 1.449516/0.996519 for all eligible pairs and 1.470727/1.090252 on common anchor-directions.

**(C)** Pooled cell-composition prediction error reduction from training-only genus priors relative to training-only global priors, computed as 1 − sum_z(n_z MSE_genus,z)/sum_z(n_z MSE_global,z). The four cohorts contain 2,987, 1,044, 3,707 and 1,724 evaluation cells, respectively. These are ratios of pooled losses, not means of the six sector gains. The two label sources share exactly the same species memberships and evaluation cells within each cohort.

**(D)** The corresponding primary-cohort gains separately for each of the six coarse coordinate sectors; n gives the eligible cell count. Every source key recorded anywhere within a target sector is excluded from that sector's training set. The original figure shows source-key exclusion; the subsequent audit in S16 found zero mapped accepted-identity overlap and unchanged gains under stricter identity exclusion. The same key and its label can still be used in other folds, and folds are not independent. Predictions concern unknown labels conditional on known target memberships; occurrences are not predicted. The six sectors are coordinate subdivisions, not formal biogeographic realms, and this comparison has no additional spatial buffer.

The broad palette is white, yellow/orange, red/pink/magenta and blue/purple; bronze photographic labels have no mapping. The primary external cohort requires petal/corolla fields to resolve to a single broad class across all relevant records. Any unrecognized or out-of-palette relevant field makes the species unresolved. The secondary cohort additionally admits generic flower fields. Labellum-only descriptions are excluded. Matched-cohort eligibility is selected using the full botanical-text labels before the geographic prediction splits; the held-out task is conditional on that selected cohort. BHL evidence was previously extracted by NLP and is an independent information source, not expert image truth. No new model fits, permutation draws, significance tests or confidence intervals were produced for this figure. The saved successful analysis is summarized without changing its inputs or outputs. Relative gain sizes cannot be compared as a test of which label source is more accurate because their response distributions differ.

Source: [completed workflow](https://github.com/zuizui0223/mois/actions/runs/47629252207), [artifact 15978727419](https://github.com/zuizui0223/mois/actions/runs/47629252207/artifacts/15978727419), workflow commit 0e95ac32b1fd2a30aff13334b43876db338e6450. Artifact ZIP SHA256: 8673a54ea186977b0ec75f35d98fbf7bedf316ee8d61fcb5f961accd177127b2. The 12 source CSV hashes and receipt bytes were checked before summarization. Source tables are in results/mois_independent_bhl_matched_turnover_20261206/; all plotted numerical summaries and a verification manifest are in results/mois_independent_bhl_manuscript_20261206/. Reproduce with scripts/analysis/mois_bhl_manuscript_summary_20261206.py. Numerical summaries use the full stored CSV precision rather than rounded workflow-log printouts.


The original S15 BHL comparison does not estimate the midpoint B/W decomposition, environmental increments, stochastic contrast calibration or the buffered-tile prediction effect; S17 separately evaluates environmental increments in the matched sector design. It adds independent botanical-text information to a shared distribution frame. It does not supply an independent geographic sample, expert flower-image truth, a nine-class validation, a causal genus mechanism, ecological equivalence or evolutionary convergence.

### S15.6 | Artifact verification and numerical revision

Executed analysis commit: 0e95ac32b1fd2a30aff13334b43876db338e6450. Successful workflow: https://github.com/zuizui0223/mois/actions/runs/47629252207. Job: 146017726444. Artifact: 15978727419, 11,658 bytes, SHA256 8673a54ea186977b0ec75f35d98fbf7bedf316ee8d61fcb5f961accd177127b2. This revision downloaded the original ZIP, checked its SHA256 and CRC, matched all 13 file bytes, and verified all 12 CSV digests in the original receipt. The preserved receipt SHA256 is 61af486161b3e132f05e62f00e0dbd2d9e4502b1081b1c6b68d0392463e2de37.

The earlier report used six-decimal workflow-log numbers. Summarizing full-precision CSVs changes a few final rounded digits: primary all-pair growth 1.449/0.996 becomes 1.450/0.997 at three decimals; explicit >=50 text gain 14.26% becomes 14.24%; generic >=20 text gain 12.61% becomes 12.60%; generic >=50 photograph/text gains 7.85%/11.61% become 7.86%/11.62%. These are rounding corrections, not analysis changes. Main conclusions are unaffected.

The exact aggregate source files are retained in [results/mois_independent_bhl_matched_turnover_20261206](../results/mois_independent_bhl_matched_turnover_20261206/). The [summary directory](../results/mois_independent_bhl_manuscript_20261206/) contains 80 turnover rows, 46 sector-loss rows, 16 endpoint-growth comparisons, eight pooled-loss comparisons, two agreement summaries and 32 confusion cells. Its verification manifest records hashes. The [summary/figure script](../scripts/analysis/mois_bhl_manuscript_summary_20261206.py) reads only those archived aggregates and produces Figure S13 in PDF, SVG and PNG. It performs no source analysis, model fits or significance tests.

## S16 | Accepted-identity withholding audit and fixed-loss spatial uncertainty

Completed 8 December 2026. [Workflow run 48074314661](https://github.com/zuizui0223/mois/actions/runs/48074314661) and job 147505120175 succeeded, including original input digest checks, replay and artifact upload. [Artifact 16174516461](https://github.com/zuizui0223/mois/actions/runs/48074314661/artifacts/16174516461) is 6,486 bytes; GitHub reports ZIP SHA256 a229d18ccbac3a26c2ae83bd0ee6cbc60c952d1482034b0c15b48a0835e2486b. The result receipt was recovered from the successful job log, not independently downloaded and byte-verified in this turn; [log-derived receipt](../results/source_receipts/mois_bhl_accepted_identity_guard_20261208_log_receipt.json) preserves its numeric values and per-CSV digests. The archived original four reference/threshold combinations and all 12 original CSV hashes were checked in the workflow. See [analysis code](../scripts/analysis/mois_bhl_accepted_identity_guard_20261208.py) and [workflow](../.github/workflows/mois-bhl-accepted-identity-guard-20261208.yml).

### S16.1 | Accepted identity rather than source-key separation

We reconstructed the frozen native membership and joined the original WCVP accepted plant-name ID mapping. The complete native pool contains 34,781 source keys representing 34,749 uniquely matched WCVP accepted IDs. For each matched cohort and each evaluable sector, we held the same targets, labels, equal-key cell weights, four-category palette and smoothing parameters as S15. Three training masks were compared: (1) original source-key exclusion, (2) exclusion of every source key whose WCVP accepted ID was represented anywhere in the matched target sector, and (3) a stricter exclusion of every training key whose WCVP accepted ID was represented anywhere in the entire parent native catalogue in the target sector, including cells not eligible for evaluation. Source-key separation and the corresponding accepted-ID separation were asserted. All 46 archived sector-loss rows were replayed, with maximum absolute discrepancy 1.9013e-15. These are comparisons of the same data, not independent biological replications.

| Cohort | Matched keys | Accepted IDs | IDs represented by multiple matched keys | Eligible cells | Original sector-loss rows replayed |
|---|---:|---:|---:|---:|---:|
| explicit_perianth_20 | 1129 | 1129 | 0 | 2987 | 12 |
| explicit_perianth_50 | 1129 | 1129 | 0 | 1044 | 10 |
| include_generic_flower_20 | 1732 | 1732 | 0 | 3707 | 12 |
| include_generic_flower_50 | 1732 | 1732 | 0 | 1724 | 12 |

Across 23 cohort-sector combinations (overlapping sensitivity cohorts), the original training/test accepted-ID overlap was zero. Both added guards excluded zero additional training keys, including the guard based on the entire parent catalogue. Every pooled gain remained exactly unchanged; all matched-pool identities were unique. This closes the specific WCVP synonym-split concern for the botanical-text comparison, conditional on the frozen WCVP mapping. It does not authenticate all taxonomic names independently, validate all occurrence records, or eliminate other sources of measurement, selection or geographic dependence. The full9 parent catalogue still has source-key collisions; its previously disclosed limitations remain.

### S16.2 | Spatial resampling of the fixed prediction losses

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

## S17 | Matched botanical-text environmental transfer

### Design and source lineage

A new analysis on 8 December 2026 used the same two matched botanical-text reference cohorts, target thresholds (20 and 50 matched species keys per cell), native memberships, four classes and six coordinate sectors as S15–S16. We kept the strict parent-catalogue WCVP accepted-ID exclusion, confirmed that no additional exclusions were necessary, and replayed the original global and genus-only losses before comparing environmental predictors. The environmental source was the frozen 12,295 complete-cell frame from the original November ecological analysis (artifact 14397855889; ZIP SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6); outer and inner digests were checked. All 1,129 primary matched keys and 1,732 generic-flower matched keys have at least one complete environmental cell, and median complete-footprint fraction is one in each cohort. Range means use equal occupied native cells with all seven covariates complete.

Four blocks are genus membership (training-only smoothed prior), present temperature and log(1+precipitation), vegetation (NPP, NDVI, log(1+woody AGB)), and LGM-to-present temperature and log-precipitation changes. We fit all 16 fixed subsets separately by source and sector, with 0.5 global pseudocount per class, genus smoothing 5, leave-one-key-out global and genus training offsets, and training-only feature standardization. The ridge multinomial slope penalty is 0.01/2 times the squared coefficient norm; no intercept is fitted and no held-out outcomes select tuning or models. This intercept-free design is a new comparison of environmental additions in the matched four-class sample, not an exact replay of the older full9 environmental models. Known distributions supply the range means, including held-out taxa's recorded ranges; this is conditional trait-composition prediction, not forecasting previously unknown occurrences or future climate responses.

All 644 ridge fits converged, maximum gradient 3.14532e-7. The 92 original prior loss values replayed to maximum absolute error 1.49186e-16. For uncertainty, 9,999 within-sector resamples of fixed losses in sector-specific 500-km projected blocks were used, sharing draws across the 16 models and two sources within cohort. These central 95% ranges do not include refitting, dependence among overlapping training folds, source-label uncertainty or cohort selection. No new significance tests of source differences were conducted. The primary comparison is adding all environmental blocks to genus alone; single-block, last-added-block, component and Shapley results are descriptive diagnostics of the fixed model family.

### Primary results (1,129 matched keys; 2,987 cells; 459 blocks)

Positive gain = lower held-out pooled cell-composition MSE. Single additions and the full environmental addition use genus-only as baseline; last-added contrasts instead use the model containing all other blocks. Ranges are conditional fixed-loss 95% resampling ranges.

| Added block | Photograph gain [range] | Botanical-text gain [range] |
|---|---:|---:|
| Modern climate | +7.02% [+4.31 to +9.61%] | -21.11% [-26.92 to -15.69%] |
| Vegetation | +13.69% [+11.01 to +16.22%] | -9.95% [-15.01 to -4.92%] |
| Historical climate | -19.11% [-23.28 to -15.17%] | -47.66% [-57.96 to -37.93%] |
| All environment | -15.55% [-27.42 to -4.50%] | -23.53% [-29.44 to -17.84%] |
| Modern climate added last | -22.54% [-35.45 to -10.65%] | +8.18% [+3.50 to +12.41%] |
| Vegetation added last | -7.11% [-12.62 to -1.70%] | -6.17% [-9.24 to -3.21%] |
| Historical climate added last | -31.09% [-43.39 to -19.77%] | +6.34% [+4.40 to +8.24%] |

Genus-only relative to global frequencies retains 13.08% (10.66–15.53%) and 15.65% (13.39–18.01%) gains. The full environmental model increases genus-only MSE from 0.004895367 to 0.005656622 in photographs, and from 0.004848881 to 0.005990014 in text. Full-vs-global gains are -0.44% and -4.20%, respectively. The full model improves four of six photographic sectors and one of six text sectors relative to genus alone. Pooled losses need not follow a majority of sectors because the losses and numbers of cells differ. Environment-only (without genus) gains relative to global frequencies are -66.10% and -45.65%. No source-accuracy comparison follows.

### Cohort sensitivity

| Cohort | Source | Modern alone over genus | Vegetation alone over genus | Historical alone over genus | All environment over genus | Historical added last |
|---|---|---:|---:|---:|---:|---:|
| explicit_perianth_20 | Photograph | +7.02% | +13.69% | -19.11% | -15.55% | -31.09% |
| explicit_perianth_20 | Botanical text | -21.11% | -9.95% | -47.66% | -23.53% | +6.34% |
| explicit_perianth_50 | Photograph | +11.93% | +12.96% | -5.58% | -41.53% | -59.69% |
| explicit_perianth_50 | Botanical text | -34.65% | -29.16% | -100.50% | -43.81% | +11.78% |
| include_generic_flower_20 | Photograph | +29.23% | +26.30% | -7.14% | +26.72% | -11.03% |
| include_generic_flower_20 | Botanical text | +13.31% | +12.46% | -57.53% | -34.62% | -52.71% |
| include_generic_flower_50 | Photograph | +36.69% | +29.99% | -8.64% | +37.14% | -12.45% |
| include_generic_flower_50 | Botanical text | +20.09% | +10.95% | -73.98% | -28.70% | -60.00% |

Contemporary climate and vegetation have positive increments for both sources when generic flower descriptions are admitted (overlapping, more inclusive cohort), but not for botanical text in the stricter petal/corolla-only cohort. Historical climate alone over genus is negative in all eight cohort-source comparisons, with the primary two fixed-loss ranges below zero. Adding it last is negative in six of eight comparisons but positive for botanical text in both strict petal/corolla thresholds; these positive increments improve an otherwise poorly performing modern+vegetation model and do not establish a universal historical effect. All-environment addition is negative in all four botanical-text comparisons and two of four photo comparisons. The model with best retrospective performance is not promoted to a newly tested primary model.

### Distinguishing spatial scale and species prediction

| Cohort | Source | Modern+vegetation vs genus (cell MSE) | All environment vs genus (sector mean-error MSE) | All environment vs genus (within-sector centered MSE) | All environment vs genus (species-sector log loss) |
|---|---|---:|---:|---:|---:|
| explicit_perianth_20 | Photograph | +11.85% | -25.09% | -10.78% | -0.88% |
| explicit_perianth_20 | Botanical text | -31.89% | -74.65% | -10.50% | -0.80% |
| explicit_perianth_50 | Photograph | +11.37% | -30.94% | -51.43% | -0.61% |
| explicit_perianth_50 | Botanical text | -63.02% | -64.44% | -32.88% | -0.70% |
| include_generic_flower_20 | Photograph | +34.00% | +42.70% | +18.50% | +0.04% |
| include_generic_flower_20 | Botanical text | +11.85% | -70.43% | -17.06% | -0.67% |
| include_generic_flower_50 | Photograph | +44.10% | +50.99% | +23.83% | +0.04% |
| include_generic_flower_50 | Botanical text | +19.56% | -29.29% | -28.14% | -0.67% |

All-environment failure in the primary comparison includes both increased regional mean error and increased within-sector centered error. For botanical text, the primary relative gain is -16.04% for the white component and -26.93% for the other three components evaluated in the original four-class proportions, not renormalized conditional nonwhite composition. This is not a white-only effect. The full model worsens species-sector log loss in the primary cohort for both sources by less than one percent while composition errors worsen more substantially. Cell composition aggregation and species prediction are different outcomes. No source difference is formally tested here.

### Predictive loss attribution across fixed subsets

Shapley attribution averages differences in cell MSE across all 24 predictor-addition orders. Values are absolute gains divided by the global-model MSE; negative values are possible, and the four contributions sum to the full-model gain relative to global frequencies. They are not causal contributions or fractions of explained biological variance.

| Source | Block | Relative-to-global attribution | Fixed-loss range |
|---|---|---:|---:|
| Photograph | genus | +36.35% | +30.67 to +42.31% |
| Photograph | modern_climate | -6.25% | -11.02 to -1.71% |
| Photograph | vegetation | +5.76% | +3.01 to +8.45% |
| Photograph | historical_climate | -36.30% | -46.23 to -27.33% |
| Botanical text | genus | +30.91% | +26.83 to +35.13% |
| Botanical text | modern_climate | -1.53% | -5.65 to +2.36% |
| Botanical text | vegetation | -6.31% | -9.03 to -3.52% |
| Botanical text | historical_climate | -27.27% | -33.36 to -21.67% |

### Interpretation and reproducibility

The strongest cross-source result is geographic transfer of genus-associated colour information under known membership and accepted-ID separation. The all-environment model does not deliver a stable additional gain in the matched botanical-text data; positive contemporary-climate and vegetation increments occur only in the more inclusive text reference. This narrows the interpretation of the broader photographic environmental results. It does not show that climate or vegetation have no biological role. The comparison may reflect cohort selection, differences in colour representation, extrapolation, nonlinearities, feature correlations or model misspecification; these explanations are not identified. NPP/AGB are properties of occupied cells, not floral biomass or reproductive allocation. LGM differences are historical climate proxies, not a direct test of refugia or migration paths. No new spatially buffered text model, independent geographic sample, causal selection experiment or local flower phenotype validation was performed.

[Successful workflow](https://github.com/zuizui0223/mois/actions/runs/48076502680), job 147512789940, [artifact 16174957106](https://github.com/zuizui0223/mois/actions/runs/48076502680/artifacts/16174957106), reported ZIP digest sha256:63d28dd4a664055e117910e50ebb89cc50ffcd0dde2d1b8493502680ae338b29, 73861 bytes. Analysis and workflow commits 2bd4935f0b34b1f94e8cb83f109fb9f9eea05603 and 4db7859dbd5f7d9ebad599f64ccf781183e73143. The [analysis code](../scripts/analysis/mois_bhl_environment_transfer_20261208.py) pins the original sources. This integration used the full-precision structured results emitted by the successful job logs; the new artifact ZIP and its five output CSVs were not independently downloaded/byte-verified in this turn. The [log-derived receipt](../results/source_receipts/mois_bhl_environment_transfer_20261208_log_receipt.json) contains the 96 contrasts, 128 pooled model summaries, 32 Shapley entries and reported CSV hashes. Recomputed 232 contrast, additive-closure and component identities from those logged values (maximum absolute discrepancy 1.77636e-15). Original photo labels, target memberships, figures and old manuscript versions are unchanged.


## S18 | Exact backbone and family memory

The exact TPL source, Git blob identities, family eligibility, positive-offset geographic supports and noncongeneric donor rule are given in the pinned report. The primary comparison uses 732 tips and 114 represented families, of which nine qualify for the original broad-four memory test; the inclusive cohort uses 1,149 tips and 157 families, of which 12 qualify. Patristic distance versus 0/1 mismatch uses whole-tip permutations, not independent pairs. Weighted branch TV is a different metric from species and colour TV. The noncongeneric donor model uses exp(-distance/50) and five pseudo-observations. The genus-conditioned reference reproduces the primary mean gradient; additional donor gains depend on reference eligibility. The later common-resolution test uses different family support (S19).

[Full methods, source and execution report](../docs/MOIS_CROSSREPO_PHYLOGENETIC_MEMORY_RESULTS_20261209.md) · [full-precision log-derived receipt](../results/source_receipts/mois_crossrepo_phylogenetic_memory_20261209_log_receipt.json) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48281613247). Tables below reproduce the archived report tables verbatim (rounding and source terminology retained). The pinned report, rather than this transcription, supplies the complete design and audit trail.

### Exact-name geographic support

| Cohort | Native matched keys before tree | Exact tree matches | Families represented | Native incidences | Eligible geographic cells |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 1129 | 732 (64.84%) | 114 | 135405 | 2381 |
| generic_flower | 1732 | 1149 (66.34%) | 157 | 198135 | 3069 |

### Broad-four family mean memory

| Cohort | Label source | Families/tips | Mean rho | Positive families | Family shuffle p | Genus-shuffle mean rho | Observed-minus-genus expectation | Genus shuffle p |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | photo | 9/318 | 0.114 | 5/9 | 0.001 | 0.115 | -0.001 | 0.539 |
| explicit_perianth | external | 9/318 | 0.139 | 9/9 | 0.001 | 0.140 | -0.001 | 0.668 |
| generic_flower | photo | 12/565 | 0.071 | 7/12 | 0.002 | 0.065 | +0.006 | 0.026 |
| generic_flower | external | 12/565 | 0.110 | 8/12 | 0.001 | 0.111 | -0.001 | 0.572 |

### Primary qualifying families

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

### Geographic contrast by lag

| Lag km | Pairs | Species TV | Branch-weighted TV | Photo colour TV | Botanical-text colour TV |
|---:|---:|---:|---:|---:|---:|
| 100 | 2594 | 0.297 | 0.182 | 0.058 | 0.073 |
| 200 | 1998 | 0.347 | 0.209 | 0.063 | 0.079 |
| 500 | 1414 | 0.452 | 0.266 | 0.073 | 0.092 |
| 1000 | 1041 | 0.559 | 0.324 | 0.086 | 0.108 |
| 2000 | 527 | 0.670 | 0.387 | 0.106 | 0.117 |

### Noncongeneric prior transfer

| Cohort | Label source | Cells | Genus vs global | Noncongeneric phylogeny vs global | Genus+phylogeny vs genus |
|---|---|---:|---:|---:|---:|
| explicit_perianth | photo | 2381 | 11.60% | 4.21% | 3.69% |
| explicit_perianth | external | 2381 | 15.43% | -0.47% | -2.51% |
| generic_flower | photo | 3069 | 13.11% | 18.30% | 16.36% |
| generic_flower | external | 3069 | 15.99% | 16.36% | 13.53% |


## S19 | Nested visible-colour representations

Use the identical exact-tip pools and geographic pairs. Marginal 2/4/8 photographic and 2/4 botanical-text states use common qualified families. Child-state tests preserve the parent and optionally genus assignment. AUC means different-state pairs farther than same-state pairs, ties half weighted; the conditional parent null need not center at .5. All permutations preserve nested labels and pair dependence. Geographic expectations fix membership and class counts; the parent-conditioned null additionally fixes observed coarse assignments, not a held-out predictive model. Finer TV is algebraically nondecreasing. Fine photo classes and variable within-genus parent strata are sparse. Holm-corrected results support text 2-to-4 within-parent structure, not photo 4-to-8 or additional genus-conditioned structure.

[Full methods, source and execution report](../docs/MOIS_CHUN_NESTED_COLOUR_RESOLUTION_RESULTS_20261209.md) · [full-precision log-derived receipt](../results/source_receipts/mois_nested_colour_resolution_20261209_log_receipt.json) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48297419066). Tables below reproduce the archived report tables verbatim (rounding and source terminology retained). The pinned report, rather than this transcription, supplies the complete design and audit trail.

### Common support

| Cohort | Exact tips | Full native incidences | Eligible cells | Common origin-directions | Common marginal families | Common family tips |
|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 76 | 8 | 297 |
| generic_flower | 1149 | 198135 | 3069 | 135 | 12 | 565 |

### Marginal memory

| Cohort | Representation | Families | Mean AUC | Mean rho | Family null Holm p | Genus residual AUC | Genus null Holm p | Potentially mobile genus tips |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | external2 | 8 | 0.5495 | 0.0787 | 0.008 | -0.00141 | 1.000 | 66 |
| explicit_perianth | external4 | 8 | 0.5515 | 0.0890 | 0.005 | -0.00071 | 1.000 | 90 |
| explicit_perianth | photo2 | 8 | 0.5233 | 0.0417 | 0.111 | -0.00116 | 1.000 | 68 |
| explicit_perianth | photo4 | 8 | 0.5316 | 0.0560 | 0.111 | -0.00099 | 1.000 | 68 |
| explicit_perianth | photo8 | 8 | 0.5265 | 0.0472 | 0.111 | -0.00112 | 1.000 | 72 |
| generic_flower | external2 | 12 | 0.5488 | 0.0802 | 0.005 | -0.00041 | 1.000 | 127 |
| generic_flower | external4 | 12 | 0.5635 | 0.1101 | 0.005 | -0.00039 | 1.000 | 184 |
| generic_flower | photo2 | 12 | 0.5201 | 0.0359 | 0.042 | +0.00341 | 0.100 | 155 |
| generic_flower | photo4 | 12 | 0.5406 | 0.0708 | 0.009 | +0.00349 | 0.112 | 167 |
| generic_flower | photo8 | 12 | 0.5400 | 0.0699 | 0.009 | +0.00363 | 0.112 | 173 |

### Paired marginal resolution changes

| Cohort | Refinement | Mean paired AUC change | Families increased/decreased/tied | Central range under family-exchangeable labels |
|---|---|---:|---|---|
| explicit_perianth | photo2->photo4 | +0.00823 | 5/2/1 | -0.00984, +0.01134 |
| explicit_perianth | photo4->photo8 | -0.00509 | 1/4/3 | -0.00744, +0.00719 |
| explicit_perianth | external2->external4 | +0.00201 | 5/3/0 | -0.02781, +0.02802 |
| generic_flower | photo2->photo4 | +0.02050 | 4/6/2 | -0.01311, +0.01287 |
| generic_flower | photo4->photo8 | -0.00055 | 4/4/4 | -0.00330, +0.00328 |
| generic_flower | external2->external4 | +0.01471 | 6/6/0 | -0.02276, +0.02309 |

### Conditional child-state information

| Cohort | Refinement | Families/tips | Parent-matched pairs | AUC | Parent-null AUC | Parent-null Holm p | Genus×parent excess | Genus×parent Holm p | Potentially mobile tips parent/genus×parent |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | external2->external4 | 8/297 | 4354 | 0.5758 | 0.5059 | 0.003 | -0.00023 | 1.000 | 197/42 |
| explicit_perianth | photo2->photo4 | 4/174 | 2201 | 0.6307 | 0.5502 | 0.182 | -0.00020 | 1.000 | 76/5 |
| explicit_perianth | photo4->photo8 | 4/174 | 1772 | 0.4764 | 0.4940 | 0.649 | +0.00122 | 1.000 | 44/7 |
| generic_flower | external2->external4 | 12/565 | 13062 | 0.5693 | 0.4956 | 0.003 | -0.00090 | 1.000 | 385/81 |
| generic_flower | photo2->photo4 | 10/491 | 9157 | 0.5370 | 0.4920 | 0.016 | -0.00074 | 1.000 | 218/33 |
| generic_flower | photo4->photo8 | 4/300 | 5791 | 0.5131 | 0.5199 | 0.540 | +0.00120 | 0.981 | 100/9 |

### Geographic growth and nested expectations

| Cohort | Pair support | Representation | TV100 | TV2000 | Q growth / global expectation | Growth residual vs genus | vs parent | vs genus×parent |
|---|---|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | all_pairs | photo2 | 0.0418 | 0.0788 | 1.605 | +0.00229 | — | — |
| explicit_perianth | all_pairs | photo4 | 0.0584 | 0.1062 | 1.381 | +0.00040 | -0.00036 | -0.00066 |
| explicit_perianth | all_pairs | photo8 | 0.0643 | 0.1207 | 1.335 | +0.00025 | -0.00032 | +0.00009 |
| explicit_perianth | all_pairs | external2 | 0.0429 | 0.0620 | 0.627 | -0.00003 | — | — |
| explicit_perianth | all_pairs | external4 | 0.0726 | 0.1172 | 0.935 | -0.00070 | +0.00098 | -0.00095 |
| explicit_perianth | common_anchors | photo2 | 0.0289 | 0.0742 | 1.479 | -0.00025 | — | — |
| explicit_perianth | common_anchors | photo4 | 0.0449 | 0.1019 | 1.349 | -0.00244 | -0.00002 | -0.00050 |
| explicit_perianth | common_anchors | photo8 | 0.0526 | 0.1219 | 1.354 | -0.00225 | +0.00046 | +0.00043 |
| explicit_perianth | common_anchors | external2 | 0.0344 | 0.0652 | 1.004 | +0.00093 | — | — |
| explicit_perianth | common_anchors | external4 | 0.0579 | 0.1151 | 0.985 | -0.00051 | -0.00070 | -0.00072 |
| generic_flower | all_pairs | photo2 | 0.0437 | 0.0772 | 1.517 | -0.00365 | — | — |
| generic_flower | all_pairs | photo4 | 0.0602 | 0.1073 | 1.521 | -0.00277 | +0.00144 | +0.00021 |
| generic_flower | all_pairs | photo8 | 0.0658 | 0.1211 | 1.487 | -0.00326 | +0.00023 | +0.00001 |
| generic_flower | all_pairs | external2 | 0.0445 | 0.0725 | 1.370 | +0.00063 | — | — |
| generic_flower | all_pairs | external4 | 0.0740 | 0.1210 | 1.293 | -0.00019 | +0.00124 | -0.00111 |
| generic_flower | common_anchors | photo2 | 0.0338 | 0.0754 | 1.259 | -0.00538 | — | — |
| generic_flower | common_anchors | photo4 | 0.0482 | 0.1018 | 1.277 | -0.00517 | +0.00090 | -0.00017 |
| generic_flower | common_anchors | photo8 | 0.0544 | 0.1165 | 1.257 | -0.00543 | +0.00034 | +0.00020 |
| generic_flower | common_anchors | external2 | 0.0358 | 0.0676 | 1.027 | -0.00144 | — | — |
| generic_flower | common_anchors | external4 | 0.0615 | 0.1145 | 1.132 | -0.00093 | +0.00159 | -0.00035 |


## S20 | Scalar geographic turnover prediction

The scalar task predicts TV magnitude from fixed geometry, optionally genus/family TV and/or branch TV. Training-only ridge .01, clipping to species TV and the same targets in six-sector and 500-km guarded folds. Crossed endpoint-block multiplier ranges use fixed losses (4,999 draws), not refits. Species can recur in training/target edges. The common-anchor panels cover three sectors and are sensitivities on fixed predictions. Additional four-colour branch information after taxonomic TV is not robust in this task. This does not contradict genus-based label imputation or signed prediction.

[Full methods, source and execution report](../docs/MOIS_PHYLOGENETIC_GEOGRAPHIC_TRANSFER_RESULTS_20261209.md) · [full-precision log-derived receipt](../results/source_receipts/mois_phylogenetic_geographic_transfer_20261209_log_receipt.json) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48306927393). Tables below reproduce the archived report tables verbatim (rounding and source terminology retained). The pinned report, rather than this transcription, supplies the complete design and audit trail.

### Fixed supports

| Cohort | Exact tree tips | Full native incidences | Eligible cells | Evaluated pairs across five lags | Common origin-directions |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 7574 | 76 |
| generic_flower | 1149 | 198135 | 3069 | 10700 | 135 |

### Guarded four-colour primary results

| Cohort | Representation | Branch over geometry [range] | Improved sectors | Taxonomy over geometry [range] | Branch over taxonomy [range] | Improved sectors |
|---|---|---:|---:|---:|---:|---:|
| explicit_perianth | photo4 | +1.008% [+0.259 to +1.684%] | 5/6 | -0.621% [-1.747 to +0.423%] | +0.422% [-0.024 to +0.841%] | 4/6 |
| explicit_perianth | text4 | -1.616% [-3.358 to -0.340%] | 4/6 | -1.309% [-2.786 to -0.135%] | +0.012% [-0.165 to +0.197%] | 1/6 |
| generic_flower | photo4 | +2.383% [+0.744 to +4.174%] | 6/6 | +1.612% [+0.072 to +3.157%] | +0.227% [-0.540 to +0.953%] | 3/6 |
| generic_flower | text4 | +2.649% [+0.887 to +4.394%] | 5/6 | +1.425% [+0.020 to +2.792%] | +0.715% [-0.431 to +1.951%] | 4/6 |

### Unguarded comparisons

| Cohort | Representation | Branch over geometry [range] | Branch over taxonomy [range] |
|---|---|---:|---:|
| explicit_perianth | photo4 | +1.032% [+0.277 to +1.711%] | +0.394% [-0.012 to +0.771%] |
| explicit_perianth | text4 | -1.618% [-3.395 to -0.335%] | +0.049% [-0.132 to +0.262%] |
| generic_flower | photo4 | +2.355% [+0.716 to +4.150%] | +0.240% [-0.536 to +0.972%] |
| generic_flower | text4 | +2.679% [+0.911 to +4.430%] | +0.721% [-0.405 to +1.941%] |

### Guarded sensitivity across representations and supports

| Cohort | Support | Representation | Pairs/blocks | Branch over geometry [range] | Improved sectors | Branch over taxonomy [range] | Improved sectors |
|---|---|---|---:|---:|---:|---:|
| explicit_perianth | all_pairs | photo2 | 7574/361 | +0.741% [+0.242 to +1.195%] | 5/6 | +0.372% [-0.029 to +0.764%] | 5/6 |
| explicit_perianth | all_pairs | photo4 | 7574/361 | +1.008% [+0.259 to +1.684%] | 5/6 | +0.422% [-0.024 to +0.841%] | 4/6 |
| explicit_perianth | all_pairs | photo8 | 7574/361 | +1.000% [+0.243 to +1.709%] | 5/6 | +0.268% [-0.369 to +0.863%] | 3/6 |
| explicit_perianth | all_pairs | text2 | 7574/361 | -0.370% [-1.057 to +0.265%] | 3/6 | -0.190% [-0.689 to +0.247%] | 3/6 |
| explicit_perianth | all_pairs | text4 | 7574/361 | -1.616% [-3.358 to -0.340%] | 4/6 | +0.012% [-0.165 to +0.197%] | 1/6 |
| explicit_perianth | common_anchors | photo2 | 380/91 | +1.257% [+0.123 to +2.309%] | 2/3 | +0.727% [-0.921 to +2.169%] | 2/3 |
| explicit_perianth | common_anchors | photo4 | 380/91 | +1.986% [-0.143 to +3.896%] | 2/3 | +0.757% [-1.063 to +2.610%] | 2/3 |
| explicit_perianth | common_anchors | photo8 | 380/91 | +1.995% [-0.205 to +3.927%] | 2/3 | +0.758% [-2.106 to +3.475%] | 2/3 |
| explicit_perianth | common_anchors | text2 | 380/91 | -1.495% [-4.128 to -0.016%] | 0/3 | -0.432% [-1.459 to +0.829%] | 1/3 |
| explicit_perianth | common_anchors | text4 | 380/91 | -3.989% [-9.565 to +0.530%] | 1/3 | +0.243% [-0.149 to +0.720%] | 3/3 |
| generic_flower | all_pairs | photo2 | 10700/436 | +1.937% [+0.682 to +3.294%] | 5/6 | +0.212% [-0.435 to +0.853%] | 3/6 |
| generic_flower | all_pairs | photo4 | 10700/436 | +2.383% [+0.744 to +4.174%] | 6/6 | +0.227% [-0.540 to +0.953%] | 3/6 |
| generic_flower | all_pairs | photo8 | 10700/436 | +2.093% [+0.213 to +4.136%] | 6/6 | -0.334% [-0.999 to +0.204%] | 3/6 |
| generic_flower | all_pairs | text2 | 10700/436 | +1.926% [+0.306 to +3.532%] | 6/6 | +1.418% [+0.266 to +2.616%] | 4/6 |
| generic_flower | all_pairs | text4 | 10700/436 | +2.649% [+0.887 to +4.394%] | 5/6 | +0.715% [-0.431 to +1.951%] | 4/6 |
| generic_flower | common_anchors | photo2 | 675/128 | -0.494% [-4.749 to +3.847%] | 1/3 | -0.949% [-3.655 to +1.468%] | 2/3 |
| generic_flower | common_anchors | photo4 | 675/128 | -0.492% [-5.022 to +4.076%] | 2/3 | -0.640% [-3.985 to +2.813%] | 2/3 |
| generic_flower | common_anchors | photo8 | 675/128 | -0.393% [-5.282 to +4.088%] | 1/3 | -0.947% [-4.106 to +2.311%] | 2/3 |
| generic_flower | common_anchors | text2 | 675/128 | +2.961% [-4.534 to +10.172%] | 3/3 | +2.566% [-2.066 to +7.538%] | 2/3 |
| generic_flower | common_anchors | text4 | 675/128 | +2.264% [-3.994 to +7.848%] | 2/3 | +1.283% [-3.252 to +5.372%] | 2/3 |


## S21 | Signed geographic differences with strict donor withholding

Let D be the signed species-membership difference and Y the one-hot trait matrix. Observed signed differences are DY. Identity, shared source genus, shared TPL family and branch shared-root-path covariance are training-normalized; fixed ridge .01. The scaled taxonomy control matches total normalized prior variance of the combined covariance. The edge-learning task holds target edges/cells geographically out but can share species. The strict donor-label task excludes accepted IDs in the entire target sector and endpoint buffers; no target labels enter fitting. Known memberships are inputs. Predictions are centered within palettes and constrained to species-TV bounds, not per-cell probability fits. Fixed-loss multiplier intervals are conditional. Absolute magnitude is strongly shrunk despite directional agreement. The new tree-position controls are in S22.

[Full methods, source and execution report](../docs/MOIS_SIGNED_LINEAGE_TRANSFER_RESULTS_20261209.md) · [full-precision log-derived receipt](../results/source_receipts/mois_signed_lineage_transfer_20261209_log_receipt.json) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48309194604). Tables below reproduce the archived report tables verbatim (rounding and source terminology retained). The pinned report, rather than this transcription, supplies the complete design and audit trail.

### Exact support

| Cohort | Exact tips | Native incidences | Cells | Edges | Common origin-directions |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 7574 | 76 |
| generic_flower | 1149 | 198135 | 3069 | 10700 | 135 |

### Strict donor primary four-colour prediction

| Cohort | Representation | Taxonomy vs zero, % | Taxonomy+branch vs zero, % | Branch over taxonomy, % | Branch over scaled taxonomy, % | Sectors improved, last comparison |
|---|---|---:|---:|---:|---:|---:|
| explicit_perianth | photo4 | 10.58 [6.74, 14.70] | 12.39 [8.28, 16.81] | 2.03 [1.04, 3.09] | 1.88 [1.03, 2.77] | 4/6 |
| explicit_perianth | external4 | 10.70 [7.49, 13.66] | 11.31 [7.57, 14.69] | 0.69 [-0.49, 1.72] | 0.49 [-0.54, 1.38] | 4/6 |
| generic_flower | photo4 | 13.97 [10.90, 17.11] | 16.34 [12.92, 19.86] | 2.75 [1.83, 3.72] | 1.90 [1.17, 2.67] | 5/6 |
| generic_flower | external4 | 19.55 [17.16, 22.04] | 23.59 [20.76, 26.34] | 5.02 [4.04, 6.05] | 3.59 [2.72, 4.43] | 5/6 |

### Common-origin sensitivity

| Cohort | Representation | Pairs | Sectors | Branch over taxonomy, % | Branch over scaled taxonomy, % |
|---|---|---:|---:|---:|---:|
| explicit_perianth | photo4 | 380 | 3 | 2.65 [0.30, 4.89] | 2.25 [0.35, 4.15] |
| explicit_perianth | external4 | 380 | 3 | -0.01 [-5.84, 4.14] | 0.25 [-5.00, 3.67] |
| generic_flower | photo4 | 675 | 3 | 3.77 [0.65, 6.81] | 2.52 [-0.05, 4.88] |
| generic_flower | external4 | 675 | 3 | 5.34 [1.63, 8.35] | 4.18 [1.00, 6.76] |

### Separate shared-species edge-learning task

| Cohort | Representation | Taxonomy+branch vs zero, % | Branch over taxonomy, % | Branch over scaled taxonomy, % |
|---|---|---:|---:|---:|
| explicit_perianth | photo4 | 36.44 [32.14, 40.75] | 5.25 [4.17, 6.41] | 1.62 [0.36, 3.08] |
| explicit_perianth | external4 | 33.80 [29.26, 38.25] | 3.04 [1.66, 4.26] | -0.41 [-1.38, 0.46] |
| generic_flower | photo4 | 30.91 [27.64, 34.14] | 3.76 [2.83, 4.62] | 0.30 [-0.50, 1.13] |
| generic_flower | external4 | 40.69 [37.35, 44.13] | 5.54 [4.23, 6.70] | 1.12 [0.12, 2.05] |

### Sign agreement and magnitude calibration

| Cohort | Representation | Nonzero observed components | Taxonomy sign agreement, % | Taxonomy+branch sign agreement, % | Observed mean TV | Predicted mean TV | Predicted/observed mean TV, % |
|---|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | photo4 | 28727 | 60.12 | 60.71 | 0.070 | 0.026 | 37.52 |
| explicit_perianth | external4 | 29812 | 60.83 | 61.64 | 0.086 | 0.036 | 41.70 |
| generic_flower | photo4 | 41127 | 60.39 | 60.96 | 0.072 | 0.024 | 32.91 |
| generic_flower | external4 | 42303 | 64.26 | 65.37 | 0.088 | 0.034 | 38.21 |

### Per-colour descriptive diagnostics

| Cohort | Representation | Colour | Branch over taxonomy MSE gain, % | Branch over scaled taxonomy MSE gain, % | Combined sign agreement, % |
|---|---|---|---:|---:|---:|
| explicit_perianth | photo4 | white | 1.85 | 1.93 | 59.14 |
| explicit_perianth | photo4 | yellow_orange | 4.01 | 3.25 | 65.90 |
| explicit_perianth | photo4 | red_pink | -0.14 | 0.63 | 59.01 |
| explicit_perianth | photo4 | blue_purple | -0.65 | -0.96 | 58.53 |
| explicit_perianth | external4 | white | 0.90 | 0.34 | 62.98 |
| explicit_perianth | external4 | yellow_orange | 4.01 | 3.29 | 66.73 |
| explicit_perianth | external4 | red_pink | 0.43 | 1.16 | 55.97 |
| explicit_perianth | external4 | blue_purple | -2.70 | -2.52 | 60.86 |
| generic_flower | photo4 | white | 3.34 | 2.51 | 61.37 |
| generic_flower | photo4 | yellow_orange | 3.32 | 2.08 | 65.49 |
| generic_flower | photo4 | red_pink | -0.13 | 0.20 | 56.93 |
| generic_flower | photo4 | blue_purple | 0.60 | 0.08 | 59.68 |
| generic_flower | external4 | white | 6.61 | 4.60 | 68.67 |
| generic_flower | external4 | yellow_orange | 6.16 | 4.75 | 68.24 |
| generic_flower | external4 | red_pink | 1.55 | 1.18 | 59.63 |
| generic_flower | external4 | blue_purple | 3.00 | 1.84 | 64.91 |

### Nested representation sensitivity

| Cohort | Representation | Branch over taxonomy, % | Branch over scaled taxonomy, % |
|---|---|---:|---:|
| explicit_perianth | photo2 | 1.85 [0.62, 3.12] | 1.93 [0.94, 2.96] |
| explicit_perianth | photo4 | 2.03 [1.04, 3.09] | 1.88 [1.03, 2.77] |
| explicit_perianth | photo8 | 1.27 [0.40, 2.21] | 1.36 [0.62, 2.19] |
| explicit_perianth | external2 | 0.90 [-0.86, 2.58] | 0.34 [-1.36, 1.88] |
| explicit_perianth | external4 | 0.69 [-0.49, 1.72] | 0.49 [-0.54, 1.38] |
| generic_flower | photo2 | 3.34 [2.10, 4.59] | 2.51 [1.49, 3.50] |
| generic_flower | photo4 | 2.75 [1.83, 3.72] | 1.90 [1.17, 2.67] |
| generic_flower | photo8 | 2.50 [1.64, 3.40] | 1.76 [1.09, 2.49] |
| generic_flower | external2 | 6.61 [5.01, 8.27] | 4.60 [3.30, 5.95] |
| generic_flower | external4 | 5.02 [4.04, 6.05] | 3.59 [2.72, 4.43] |


## S22 | Taxonomy-preserving tree-position nulls

Both nulls keep the actual source labels, memberships, folds, taxonomic kernels, unlabelled TPL topology and branch lengths. Within-genus/family exchanges and whole equal-size genus-block exchanges within families change only tip assignment to the tree. The broader null also randomizes within blocks. Refits share each permutation across folds, with training-only normalization. 199 draws per null/cohort; one-sided tie-conservative rank with Holm across eight all-pair four-colour tests. The two text whole-block tests pass correction, all photo and within-genus tests do not. The strict text real-over-taxonomy gain is uncertain under the previous fixed-loss reference, a different estimand. Restricted covariance mobility is small and nulls have unequal perturbation scales. No causal genus-position effect, new tree topology simulation, or independent replication is established.

[Full methods, source and execution report](../docs/MOIS_TAXONOMY_PRESERVING_TREE_NULL_RESULTS_20261209.md) · [full-precision log-derived receipt](../results/source_receipts/mois_taxonomy_preserving_tree_null_20261209_log_receipt.json) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48314336383). Tables below reproduce the archived report tables verbatim (rounding and source terminology retained). The pinned report, rather than this transcription, supplies the complete design and audit trail.

### Fixed supports

| Cohort | Exact tips | Native incidences | Eligible cells | Edges | Common origins-directions |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 7574 | 76 |
| generic_flower | 1149 | 198135 | 3069 | 10700 | 135 |

### Primary four-colour tree-position null tests

| Cohort | Representation | Null | Pairs | Real gain (%) | Mean null gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm-8 p |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | photo4 | within_genus_family | 7574 | +1.876 | +1.922 [+1.778, +2.123] | -0.045 | 134/199 | 0.675 | 1.000 |
| explicit_perianth | external4 | within_genus_family | 7574 | +0.494 | +0.324 [+0.205, +0.443] | +0.170 | 1/199 | 0.010 | 0.060 |
| explicit_perianth | photo4 | equal_size_genus_blocks | 7574 | +1.876 | +0.787 [-0.161, +1.836] | +1.089 | 5/199 | 0.030 | 0.120 |
| explicit_perianth | external4 | equal_size_genus_blocks | 7574 | +0.494 | -0.958 [-1.812, -0.082] | +1.452 | 0/199 | 0.005 | 0.040 |
| generic_flower | photo4 | within_genus_family | 10700 | +1.905 | +1.902 [+1.791, +2.019] | +0.003 | 102/199 | 0.515 | 1.000 |
| generic_flower | external4 | within_genus_family | 10700 | +3.591 | +3.540 [+3.467, +3.624] | +0.051 | 24/199 | 0.125 | 0.375 |
| generic_flower | photo4 | equal_size_genus_blocks | 10700 | +1.905 | +0.839 [+0.181, +1.622] | +1.065 | 3/199 | 0.020 | 0.100 |
| generic_flower | external4 | equal_size_genus_blocks | 10700 | +3.591 | +1.948 [+1.335, +2.635] | +1.643 | 0/199 | 0.005 | 0.040 |

### Permutation mobility

| Cohort | Null | Tips | Strata | Singleton strata | Tips in multi-tip strata | Tips in exchangeable blocks | Mean moved tips | Mean relative covariance change (%) | Distinct draws |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | within_genus_family | 732 | 455 | 345 | 387 | 376 | 276.4 | 1.406 | 199 |
| explicit_perianth | equal_size_genus_blocks | 732 | 455 | 345 | 387 | 376 | 543.0 | 9.679 | 199 |
| generic_flower | within_genus_family | 1149 | 691 | 506 | 643 | 693 | 457.5 | 1.098 | 199 |
| generic_flower | equal_size_genus_blocks | 1149 | 691 | 506 | 643 | 693 | 887.3 | 9.231 | 199 |

### Secondary representations and common-origin results

| Cohort | Representation | Null | Pairs | Real gain (%) | Mean null gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm-8 p |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | photo2 | within_genus_family | 7574 | +1.930 | +2.010 [+1.806, +2.288] | -0.080 | 148/199 | 0.745 | — |
| explicit_perianth | photo8 | within_genus_family | 7574 | +1.361 | +1.398 [+1.254, +1.610] | -0.037 | 122/199 | 0.615 | — |
| explicit_perianth | external2 | within_genus_family | 7574 | +0.345 | +0.116 [-0.129, +0.337] | +0.228 | 3/199 | 0.020 | — |
| explicit_perianth | photo2 | within_genus_family | 380 | +1.950 | +2.501 [+2.079, +3.036] | -0.551 | 197/199 | 0.990 | — |
| explicit_perianth | photo4 | within_genus_family | 380 | +2.247 | +2.711 [+2.372, +3.078] | -0.464 | 197/199 | 0.990 | — |
| explicit_perianth | photo8 | within_genus_family | 380 | +1.628 | +2.104 [+1.767, +2.510] | -0.476 | 197/199 | 0.990 | — |
| explicit_perianth | external2 | within_genus_family | 380 | -1.672 | -2.026 [-2.510, -1.577] | +0.354 | 12/199 | 0.065 | — |
| explicit_perianth | external4 | within_genus_family | 380 | +0.249 | +0.090 [-0.143, +0.286] | +0.159 | 14/199 | 0.075 | — |
| explicit_perianth | photo2 | equal_size_genus_blocks | 7574 | +1.930 | +0.842 [-0.459, +2.139] | +1.088 | 12/199 | 0.065 | — |
| explicit_perianth | photo8 | equal_size_genus_blocks | 7574 | +1.361 | +0.418 [-0.426, +1.430] | +0.943 | 6/199 | 0.035 | — |
| explicit_perianth | external2 | equal_size_genus_blocks | 7574 | +0.345 | -2.018 [-3.455, -0.640] | +2.362 | 0/199 | 0.005 | — |
| explicit_perianth | photo2 | equal_size_genus_blocks | 380 | +1.950 | +1.894 [-0.532, +4.397] | +0.056 | 92/199 | 0.465 | — |
| explicit_perianth | photo4 | equal_size_genus_blocks | 380 | +2.247 | +1.809 [-0.027, +3.708] | +0.438 | 65/199 | 0.330 | — |
| explicit_perianth | photo8 | equal_size_genus_blocks | 380 | +1.628 | +1.263 [-0.465, +3.064] | +0.365 | 66/199 | 0.335 | — |
| explicit_perianth | external2 | equal_size_genus_blocks | 380 | -1.672 | -5.760 [-9.101, -2.948] | +4.088 | 0/199 | 0.005 | — |
| explicit_perianth | external4 | equal_size_genus_blocks | 380 | +0.249 | -2.502 [-3.909, -0.988] | +2.751 | 0/199 | 0.005 | — |
| generic_flower | photo2 | within_genus_family | 10700 | +2.505 | +2.512 [+2.373, +2.649] | -0.007 | 116/199 | 0.585 | — |
| generic_flower | photo8 | within_genus_family | 10700 | +1.764 | +1.759 [+1.647, +1.881] | +0.005 | 103/199 | 0.520 | — |
| generic_flower | external2 | within_genus_family | 10700 | +4.598 | +4.464 [+4.356, +4.575] | +0.134 | 0/199 | 0.005 | — |
| generic_flower | photo2 | within_genus_family | 675 | +1.987 | +2.179 [+1.950, +2.432] | -0.192 | 188/199 | 0.945 | — |
| generic_flower | photo4 | within_genus_family | 675 | +2.516 | +2.647 [+2.451, +2.835] | -0.131 | 174/199 | 0.875 | — |
| generic_flower | photo8 | within_genus_family | 675 | +2.469 | +2.620 [+2.424, +2.801] | -0.151 | 185/199 | 0.930 | — |
| generic_flower | external2 | within_genus_family | 675 | +4.254 | +4.082 [+3.850, +4.308] | +0.173 | 18/199 | 0.095 | — |
| generic_flower | external4 | within_genus_family | 675 | +4.185 | +4.194 [+4.042, +4.351] | -0.009 | 106/199 | 0.535 | — |
| generic_flower | photo2 | equal_size_genus_blocks | 10700 | +2.505 | +1.370 [+0.427, +2.357] | +1.136 | 2/199 | 0.015 | — |
| generic_flower | photo8 | equal_size_genus_blocks | 10700 | +1.764 | +0.698 [+0.097, +1.464] | +1.066 | 3/199 | 0.020 | — |
| generic_flower | external2 | equal_size_genus_blocks | 10700 | +4.598 | +3.157 [+2.360, +4.160] | +1.441 | 0/199 | 0.005 | — |
| generic_flower | photo2 | equal_size_genus_blocks | 675 | +1.987 | +1.005 [-0.768, +2.840] | +0.983 | 23/199 | 0.120 | — |
| generic_flower | photo4 | equal_size_genus_blocks | 675 | +2.516 | +1.099 [-0.149, +2.397] | +1.417 | 5/199 | 0.030 | — |
| generic_flower | photo8 | equal_size_genus_blocks | 675 | +2.469 | +1.086 [-0.099, +2.431] | +1.382 | 4/199 | 0.025 | — |
| generic_flower | external2 | equal_size_genus_blocks | 675 | +4.254 | +2.839 [+1.368, +4.188] | +1.415 | 3/199 | 0.020 | — |
| generic_flower | external4 | equal_size_genus_blocks | 675 | +4.185 | +1.055 [-0.296, +2.209] | +3.130 | 0/199 | 0.005 | — |


## S23 | Cross-programme scope and independent-replication boundary

The [CHUN/turnover bridge](../docs/MOIS_CHUN_TURNOVER_CROSS_SCALE_BRIDGE_20261209.md) links recoverable information across phenotype representations, lineage contexts and geographic aggregation. CHUN molecular/visible systems and turnover BIEN continuous traits remain separate sources and estimands. No pooling or molecular join was performed. Their original manuscripts and frozen prospective gates are unchanged. Baseflor adds a new general-flower compilation and mapped-identity-disjoint sample; it does not pass the global six-sector structural gate. The northern results distinguish recurrent genus-position information in signed differences from non-replication of the original absolute-composition gain. The identical-model comparison is now completed in S26: Baseflor's genus-prior level/contrast dissociation is accounted for arithmetically by increased sector mean error, but there is no general signed advantage of phylogeny. This does not establish a biological cause of regional bias. The broader four-loss test (S28) retains signed evidence for inclusive BHL and northern Baseflor and additional absolute/centered endpoints in the latter; strict BHL does not pass the expanded correction. This does not identify differential effects between tasks or a universal direction of transfer. The existing tree and occurrence source are shared, and independent local phenotype validation remains necessary.

## S24 | Independent flora source qualification

The exact October 2023 Baseflor workbook was recovered from the archived source; SHA256 ffdb16bc5f9ca45b94994ba2205cc8c0661bf1c306bffd71c1c3ff2cff40629b. The original source audit re-parsed the complete species-level colour field, rejected unrecognized/multiple categories, matched exact native photo keys and TPL tips, and excluded all previous BHL colour names and mapped accepted IDs. The incremental island archive is separately selected and cannot be summed with the full workbook. FloraBase was not a full crawl. Both candidate sources are generic flower rather than strict petal/corolla. The full workbook provides 686 exact tips, but only three of six geographic sectors qualify; the global gate remains HOLD. No predictions were opened in the qualification run.

[Source report](../docs/MOIS_INDEPENDENT_FLORA_SUPPORT_RESULTS_20261209.md) · [design](../docs/MOIS_INDEPENDENT_FLORA_SUPPORT_DESIGN_20261209.md) · [receipt](../results/source_receipts/mois_independent_flora_support_20261209_log_receipt.json) · [run](https://github.com/zuizui0223/mois/actions/runs/48318775619). The following tables preserve source-report rounding and labels.

### Source inventory and eligibility

| Provider / frame | Flower-colour rows | Binomials | Single / multiple / unresolved | Exact photo names | Native single-class matched keys | Excluded previous BHL | Duplicate accepted keys flagged | New native keys | Exact TPL tips |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| baseflor_2023_10 / island_incremental_archive | 648 | 648 | 472 / 53 / 123 | 180 | 124 | 0 | 0 | 124 | 84 |
| florabase_western_australia / island_incremental_archive | 694 | 694 | 245 / 165 / 284 | 206 | 73 | 0 | 0 | 73 | 25 |
| baseflor_2023_10 / full_exact_workbook | 5287 | 4189 | 3138 / 306 / 745 | 2030 | 1511 | 588 | 2 | 923 | 686 |

### Geographic support and global gate

| Provider / frame | TPL tips | Families | Native incidences | Eligible cells | Edges | Common origin-directions | Supported sectors / 6 | Decision |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| baseflor_2023_10 / island_incremental_archive | 84 | 26 | 5424 | 87 | 216 | 0 | 0/6 | HOLD |
| florabase_western_australia / island_incremental_archive | 25 | 19 | 1779 | 0 | 0 | 0 | 0/6 | HOLD |
| baseflor_2023_10 / full_exact_workbook | 686 | 64 | 141155 | 1147 | 3948 | 45 | 3/6 | HOLD |

### Full-workbook sector support

| Sector | Eligible cells | Test pairs | Target-sector keys | Strict donor keys | Target keys with training congener | Four donor classes in both? | Pass |
|---|---:|---:|---:|---:|---:|---|---|
| 0: Northern western sector (longitude < -30) | 60 | 80 | 52 | 634 | 19 | yes | yes |
| 1: Southern western sector | 0 | 0 | 11 | 675 | 4 | yes | no |
| 2: Northern central sector (-30 <= longitude < 60) | 732 | 3031 | 662 | 24 | 46 | yes | yes |
| 3: Southern central sector | 0 | 0 | 26 | 660 | 8 | yes | no |
| 4: Northern eastern sector (longitude >=60) | 355 | 837 | 237 | 432 | 113 | yes | yes |
| 5: Southern eastern sector | 0 | 0 | 6 | 680 | 1 | yes | no |

## S25 | Northern Baseflor transfer and conditional tree-position tests

All three qualifying northern sectors were fixed before prediction outcomes. The complete qualification ZIP and all four CSV hashes were reverified; exact identity and all structural counts reproduced. Fixed accepted-identity and 500-km square guards, same palettes, ridge and kernels as S21–S22. Evaluate absolute cell proportions using the old smoothed global/genus prior, separately from signed edge predictions relative to zero and taxonomy. Pooled and equal-sector model MSEs use different weights, not independent data. Equal-sector MSE is formed before the gain ratio. The signed loss intervals use 4,999 fixed-loss multiplier draws over 167 blocks. Each null has 199 mappings and three fold refits per draw; the eight source × null × weighting tests receive Holm correction. All four genus-block tests pass; both photo within-genus tests pass, neither text within-genus test passes. Positive absolute genus-prior gains fail to reproduce. The distinct baselines and models prevent a formal comparison of intrinsic predictability. Central donor support is only 24 species; all northern sectors remain included. No geographic independence or expert phenotype authentication.

[Complete result report](../docs/MOIS_BASEFLOR_NORTHERN_REPLICATION_RESULTS_20261209.md) · [fixed design](../docs/MOIS_BASEFLOR_NORTHERN_REPLICATION_DESIGN_20261209.md) · [numeric receipt](../results/source_receipts/mois_baseflor_northern_replication_20261209_log_receipt.json) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48325868908). These tables are transcribed verbatim from the source report. The 225 common-origin edges occur only in central/eastern sectors; descriptive scaled-taxonomy branch gains are photo -2.54%/+2.85% and Baseflor -1.26%/+4.87%. Source report and receipt supply full precision and methods. The result archive has not been independently byte-verified.

### Fixed support

| Exact TPL tips | Families | Native incidences | Eligible cells | Edge pairs | Common origin-directions |
|---:|---:|---:|---:|---:|---:|
| 686 | 64 | 141,155 | 1,147 | 3,948 | 45 |

### Strict donor folds and solver check

| Sector | Strict label donors | Test pairs | Target endpoint cells | Primal/dual maximum difference |
|---|---:|---:|---:|---:|
| 0 | 634 | 80 | 52 | 4.0801e-15 |
| 2 | 24 | 3031 | 728 | 1.3878e-15 |
| 4 | 432 | 837 | 342 | 4.0384e-15 |

### Pooled and equal-sector signed loss

| Weighting | Source | Taxonomy vs zero (%) | Taxonomy+branch vs zero (%) | Branch over taxonomy (%) | Branch over scaled taxonomy (%) |
|---|---|---:|---:|---:|---:|
| Pooled edges | Photograph | +9.05 [-0.32, +16.78] | +9.68 [-0.89, +18.45] | +0.70 [-1.30, +2.59] | +0.47 [-1.40, +2.19] |
| Pooled edges | Baseflor | +14.68 [+11.29, +18.20] | +15.97 [+11.87, +20.32] | +1.52 [-0.02, +3.07] | +1.27 [-0.19, +2.69] |
| Equal sector | Photograph | +14.66 [+7.25, +21.89] | +16.86 [+9.30, +24.36] | +2.58 [+0.97, +4.13] | +2.10 [+0.56, +3.54] |
| Equal sector | Baseflor | +14.64 [+10.33, +18.57] | +17.51 [+12.90, +21.75] | +3.37 [+2.29, +4.47] | +2.93 [+1.91, +3.94] |

### Sector-level signed results and calibration

| Sector | Source | Pairs | Combined vs zero MSE gain (%) | Branch over scaled taxonomy (%) | Combined sign agreement (%) | Predicted/observed mean TV (%) |
|---|---|---:|---:|---:|---:|---:|
| 0 | Photograph | 80 | +14.27 | +1.14 | 62.56 | 67.96 |
| 0 | Baseflor | 80 | +5.53 | +3.05 | 59.93 | 44.47 |
| 2 | Photograph | 3031 | +1.66 | -1.16 | 58.48 | 37.93 |
| 2 | Baseflor | 3031 | +11.37 | -0.37 | 57.83 | 33.81 |
| 4 | Photograph | 837 | +26.32 | +4.75 | 67.79 | 53.07 |
| 4 | Baseflor | 837 | +25.71 | +4.96 | 67.12 | 41.79 |

### Constrained tree-position tests

| Null | Weighting | Source | Real gain (%) | Mean null gain [central 95%] (%) | Real-minus-null (pp) | Null as good or better | Raw p | Holm8 p |
|---|---|---|---:|---:|---:|---:|---:|---:|
| within_genus_family | Pooled edges | Photograph | +0.47 | +0.15 [-0.02, +0.29] | +0.33 | 0/199 | 0.005 | 0.040 |
| within_genus_family | Pooled edges | Baseflor | +1.27 | +1.24 [+1.17, +1.32] | +0.03 | 39/199 | 0.200 | 0.200 |
| within_genus_family | Equal sector | Photograph | +2.10 | +1.25 [+0.82, +1.72] | +0.85 | 0/199 | 0.005 | 0.040 |
| within_genus_family | Equal sector | Baseflor | +2.93 | +2.80 [+2.66, +2.94] | +0.13 | 6/199 | 0.035 | 0.070 |
| equal_size_genus_blocks | Pooled edges | Photograph | +0.47 | -1.11 [-1.89, +0.04] | +1.58 | 1/199 | 0.010 | 0.040 |
| equal_size_genus_blocks | Pooled edges | Baseflor | +1.27 | +0.67 [+0.23, +1.19] | +0.61 | 1/199 | 0.010 | 0.040 |
| equal_size_genus_blocks | Equal sector | Photograph | +2.10 | -0.60 [-1.70, +0.68] | +2.70 | 0/199 | 0.005 | 0.040 |
| equal_size_genus_blocks | Equal sector | Baseflor | +2.93 | +1.46 [+0.60, +2.43] | +1.47 | 0/199 | 0.005 | 0.040 |

### Permutation mobility

| Null | Distinct draws | Mean moved tips | Mean covariance change (%) | Changed target–donor covariance entries, mean (zones 0/2/4) |
|---|---:|---:|---:|---|
| within_genus_family | 199 | 345.1 | 1.51 | 78.8 / 75.8 / 337.0 |
| equal_size_genus_blocks | 199 | 553.7 | 7.84 | 686.3 / 575.6 / 3242.9 |

### Absolute cell composition summaries

| Weighting | Source | Global MSE | Genus MSE | MSE reduction (%) |
|---|---|---:|---:|---:|
| pooled_cells | Photograph | 0.00760328 | 0.00839370 | -10.40 |
| equal_sector | Photograph | 0.00890332 | 0.01118188 | -25.59 |
| pooled_cells | Baseflor | 0.02082409 | 0.02150300 | -3.26 |
| equal_sector | Baseflor | 0.01584776 | 0.01603270 | -1.17 |

### Absolute composition by sector

| Sector | Source | Eligible cells | Genus vs global MSE reduction (%) |
|---|---|---:|---:|
| 0 | Photograph | 60 | -57.66 |
| 0 | Baseflor | 60 | +9.45 |
| 2 | Photograph | 732 | +4.03 |
| 2 | Baseflor | 732 | -3.37 |
| 4 | Photograph | 355 | -15.59 |
| 4 | Baseflor | 355 | -4.35 |


## S26 | Common-predictor absolute and signed error decomposition

All 15 strict donor folds retain the prior exact-tip memberships and target edges. The original clipped signed and all-cell Baseflor losses (12 each) replay. The BHL signed and northern Baseflor result ZIPs, their 14 CSVs and the qualification archive/four CSVs were independently byte-verified. Four fixed predictors (smoothed global, genus prior, variance-scaled taxonomy ridge and taxonomy+branch ridge) supply the same tip scores for both endpoints. Restore the training-only ridge intercept; primary simplex projection and raw affine sensitivity coincide to roundoff because all target scores were already valid. No new clipping of individual edges. Endpoint-weighted L, signed Q, cross C and midpoint M obey Q=2L−2C and L=M+Q/4. Within-sector mean error contributes ||mu||² to both L and C; centered L and centered C retain the rest. The mean-error fraction and cancellation ratio are distinct. No target-label recalibration is used. The level metric counts paired endpoints rather than once per cell; both pooled and equal-sector MSEs are reported. Shared fixed-loss multiplier ranges recompute sector means; no new tree-position test, multiplicity correction or independent-region/refit interval.

[Full report](../docs/MOIS_COMMON_PREDICTOR_ERROR_DECOMPOSITION_RESULTS_20261210.md) · [design](../docs/MOIS_COMMON_PREDICTOR_ERROR_DECOMPOSITION_DESIGN_20261210.md) · [receipt and six full-precision parts](../results/source_receipts/mois_common_predictor_error_decomposition_20261210_log_receipt.json) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48456345807). The following tables are transcribed verbatim from the completed report. All 96 metric rows, 72 comparisons, 240 sector rows, 120 score-validity rows, 15 folds and 24 anchor rows remain in the receipt index. No new fitting during integration.

### Fixed support

| Cohort | Exact tips | Native incidences | Eligible cells | Edges | Common origin-directions |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 7574 | 76 |
| generic_flower | 1149 | 198135 | 3069 | 10700 | 135 |
| baseflor_north | 686 | 141155 | 1147 | 3948 | 45 |

### Genus versus global on common endpoints

| Cohort | Weighting | Source | Level gain % [range] | Signed gain % [range] | Signed minus level (pp) [range] | Centered level gain % |
|---|---|---|---:|---:|---:|---:|
| explicit_perianth | Pooled edges | Photo | +11.31 [+6.87, +16.00] | +4.86 [+1.81, +7.69] | -6.45 [-10.77, -2.02] | +1.31 |
| explicit_perianth | Pooled edges | Text | +16.33 [+12.57, +20.24] | +6.81 [+4.77, +8.57] | -9.52 [-13.16, -5.92] | +5.78 |
| explicit_perianth | Equal sector | Photo | +12.82 [+8.65, +16.51] | +11.94 [+7.01, +15.39] | -0.87 [-7.44, +3.27] | +8.44 |
| explicit_perianth | Equal sector | Text | +13.93 [+10.96, +17.32] | +7.46 [+5.59, +11.16] | -6.48 [-8.86, -3.70] | +8.88 |
| generic_flower | Pooled edges | Photo | +12.73 [+9.55, +16.16] | +7.65 [+5.83, +9.52] | -5.08 [-8.54, -2.05] | +9.27 |
| generic_flower | Pooled edges | Text | +15.51 [+12.61, +18.83] | +11.00 [+9.42, +12.55] | -4.51 [-7.85, -1.56] | +13.78 |
| generic_flower | Equal sector | Photo | +8.97 [+1.00, +12.57] | +5.56 [+3.30, +7.30] | -3.41 [-7.40, +3.81] | +4.28 |
| generic_flower | Equal sector | Text | +11.90 [+7.25, +14.66] | +10.74 [+9.28, +12.03] | -1.16 [-4.06, +3.42] | +11.76 |
| baseflor_north | Pooled edges | Photo | -5.65 [-9.80, -2.13] | +3.01 [-0.36, +6.41] | +8.67 [+3.32, +14.97] | +0.04 |
| baseflor_north | Pooled edges | Text | -3.00 [-3.77, -2.32] | +4.80 [+3.07, +7.03] | +7.79 [+5.88, +10.10] | +2.68 |
| baseflor_north | Equal sector | Photo | -28.75 [-31.71, -25.10] | +8.44 [+4.34, +12.60] | +37.19 [+31.85, +42.14] | +4.67 |
| baseflor_north | Equal sector | Text | -0.66 [-2.21, +0.42] | +7.00 [+3.88, +9.78] | +7.66 [+4.47, +10.82] | +3.72 |

### Baseflor regional-bias decomposition

| Baseflor weighting | Source | Global L | Genus L | Increase mean-bias MSE | Increase centered L | Genus bias share of L (%) | Genus cancellation C/L (%) |
|---|---|---:|---:|---:|---:|---:|---:|
| Pooled edges | Photo | 0.00602947 | 0.00637033 | 0.00034141 | -0.00000055 | 77.26 | 87.39 |
| Pooled edges | Text | 0.02289324 | 0.02357896 | 0.00076744 | -0.00008173 | 87.43 | 94.20 |
| Equal sector | Photo | 0.00760775 | 0.00979499 | 0.00225431 | -0.00006707 | 86.03 | 92.78 |
| Equal sector | Text | 0.01571654 | 0.01582045 | 0.00020137 | -0.00009746 | 84.08 | 91.53 |

### Combined taxonomy+branch versus global

| Cohort | Weighting | Source | Level gain % [range] | Signed gain % [range] | Signed minus level (pp) [range] | Centered level gain % |
|---|---|---|---:|---:|---:|---:|
| explicit_perianth | Pooled edges | Photo | +22.37 [+15.67, +28.78] | +12.39 [+8.28, +16.81] | -9.97 [-15.84, -4.43] | +15.67 |
| explicit_perianth | Pooled edges | Text | +27.09 [+20.69, +33.53] | +11.31 [+7.57, +14.69] | -15.77 [-23.93, -8.26] | +8.65 |
| explicit_perianth | Equal sector | Photo | +13.17 [+9.16, +18.16] | +20.38 [+11.59, +25.49] | +7.21 [-2.16, +12.55] | +18.61 |
| explicit_perianth | Equal sector | Text | +17.88 [+12.77, +21.70] | +12.96 [+0.82, +18.49] | -4.92 [-13.69, -0.12] | +13.74 |
| generic_flower | Pooled edges | Photo | +35.88 [+31.12, +40.49] | +16.34 [+12.92, +19.86] | -19.55 [-23.79, -15.39] | +30.09 |
| generic_flower | Pooled edges | Text | +40.03 [+36.51, +43.59] | +23.59 [+20.76, +26.34] | -16.44 [-19.92, -12.76] | +28.70 |
| generic_flower | Equal sector | Photo | +24.25 [+18.36, +27.83] | +12.47 [+8.74, +15.41] | -11.78 [-16.54, -5.23] | +18.96 |
| generic_flower | Equal sector | Text | +28.56 [+24.50, +31.44] | +23.14 [+19.89, +26.27] | -5.42 [-9.76, -0.66] | +27.11 |
| baseflor_north | Pooled edges | Photo | +22.05 [+13.18, +29.95] | +9.68 [-0.89, +18.45] | -12.37 [-21.30, -4.88] | +17.27 |
| baseflor_north | Pooled edges | Text | +22.24 [+17.13, +26.63] | +15.97 [+11.87, +20.32] | -6.27 [-11.49, -0.67] | +18.87 |
| baseflor_north | Equal sector | Photo | +24.45 [+18.47, +31.90] | +16.86 [+9.30, +24.36] | -7.59 [-16.65, +0.08] | +28.98 |
| baseflor_north | Equal sector | Text | +18.12 [+14.17, +21.55] | +17.51 [+12.90, +21.75] | -0.60 [-5.81, +4.56] | +18.43 |

### Incremental branch versus variance-scaled taxonomy

| Cohort | Weighting | Source | Level gain % [range] | Signed gain % [range] | Signed minus level (pp) [range] | Centered level gain % |
|---|---|---|---:|---:|---:|---:|
| explicit_perianth | Pooled edges | Photo | +0.84 [-1.09, +2.88] | +1.88 [+1.03, +2.77] | +1.04 [-0.75, +2.63] | +2.55 |
| explicit_perianth | Pooled edges | Text | -0.42 [-2.63, +2.16] | +0.49 [-0.54, +1.38] | +0.91 [-1.54, +3.12] | -0.38 |
| explicit_perianth | Equal sector | Photo | +0.18 [-0.81, +1.09] | +0.96 [-0.51, +1.77] | +0.78 [-1.19, +2.12] | +1.45 |
| explicit_perianth | Equal sector | Text | -2.96 [-4.94, -0.77] | -0.51 [-2.73, +0.76] | +2.45 [-0.07, +4.17] | -1.22 |
| generic_flower | Pooled edges | Photo | +2.47 [+0.70, +4.42] | +1.90 [+1.17, +2.67] | -0.56 [-2.46, +1.12] | +3.82 |
| generic_flower | Pooled edges | Text | +5.47 [+4.14, +6.74] | +3.59 [+2.72, +4.43] | -1.88 [-3.22, -0.59] | +4.69 |
| generic_flower | Equal sector | Photo | +0.39 [-0.44, +1.07] | +1.09 [+0.51, +1.61] | +0.70 [-0.10, +1.56] | +1.44 |
| generic_flower | Equal sector | Text | +3.41 [+2.31, +4.50] | +2.87 [+1.75, +3.81] | -0.54 [-1.77, +0.70] | +3.05 |
| baseflor_north | Pooled edges | Photo | -1.32 [-4.98, +2.44] | +0.47 [-1.40, +2.19] | +1.80 [-1.43, +4.95] | +1.52 |
| baseflor_north | Pooled edges | Text | -1.20 [-2.92, +0.77] | +1.27 [-0.19, +2.69] | +2.48 [+0.74, +4.08] | +3.26 |
| baseflor_north | Equal sector | Photo | +8.94 [+7.59, +10.35] | +2.10 [+0.56, +3.54] | -6.84 [-8.64, -5.12] | +3.69 |
| baseflor_north | Equal sector | Text | +3.34 [+2.09, +4.24] | +2.93 [+1.91, +3.94] | -0.41 [-1.65, +1.13] | +4.01 |

The Baseflor genus-prior dissociation survives common-predictor evaluation and the increased sector mean-error term accounts for absolute deterioration. In BHL genus priors improve both tasks. Combined and incremental branch comparisons do not establish a general signed advantage. The prior constrained tree-position results apply only to signed prediction. This is an algebraic decomposition of prediction error, not an explanation of the biological origin of bias.

## S27 | Earlier detailed methods and results retained from v0.16

The following passages are preserved verbatim from [v0.16](MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v016_20261210.md) because the v0.17 main narrative is shortened. Historical section numbers, figure pointers and interpretations refer to that version. These are not new analyses. For current synthesis and limits see v0.17 and S26.

### 2.3 | Between- and within-genus components

For genus g, let a_g,b_g be its cell masses and p_g,q_g its local colour vectors. Applying the symmetric midpoint identity coordinatewise (Kitagawa, 1955),

B=sum_g (a_g-b_g)(p_g+q_g)/2,

W=sum_g (a_g+b_g)(p_g-q_g)/2.

For a genus absent at one endpoint, assign both colour vectors the composition of the occupied endpoint, giving zero within-genus change for that genus. Then Ld=B+W and Q=||B||²+||W||²+2 B·W. The allocation is symmetric but not orthogonal or causal; B depends on local colour composition as well as genus masses. Its share of contrast growth is the change in mean squared B divided by the change in mean Q. Values may exceed 100% when other terms offset growth. We computed each component on the original pair sets and common anchors, and evaluated its finite-count expectation using the linear species weights of B and W. To contextualize the observed B share, we also compare the absolute 100–2,000-km change in mean Q and its components under global, genus and strict exchangeability with the observed change. Expected shares are ratios of changes in expected component means, not expectations of simulated shares. This is an arithmetic re-evaluation of archived exact expectations; we did not conduct new component-wise permutation tests.

### 2.4 | Geographically buffered prediction and realized contrast

The original six-sector transfer excludes every key present in the target sector from training. The global prior is estimated from unique training keys with a half-count per category. The genus prior adds five pseudo-observations distributed according to that global prior, reverting to it if no training congener is available. Multinomial ridge models (penalty .01) add seven range-mean predictors: current temperature and log precipitation, NPP, NDVI, log woody biomass and LGM-to-present temperature and precipitation changes. The environmental frame uses WorldClim v1.4 current climate, three-GCM LGM-to-current climate contrasts, MOD17 mean NPP for 2001–2023, MODIS mean NDVI for 2001–2021, and ESA woody AGB for 2020. Means use the known native membership of each key and 12,295 complete-environment cells; complete product-version and source-processing metadata remain to be verified before submission. Standardization and coefficient estimation use training data; missing standardized values are zero. Training genus offsets exclude the focal key. The 16 four-block combinations and separate historical diagnostics are documented in Supporting Information.

We further evaluated 48 nonoverlapping 20×20-cell tiles (4,983 of 5,389 original evaluation cells), requiring at least 30 cells with ≥100 recorded keys per tile. Training excludes all keys in the tile and surrounding square guard of five or ten cells (500 or 1,000 projected km), including low-richness cells and keys matching a uniquely identified WCVP accepted identity in the guarded area. Longitude indices wrap. The same model specifications generated 192 fits; no tuning. Known target distributions remain predictors, and training sets overlap among folds. These are alternative splits of existing data, not independent external replication.

For each test key we predict a categorical probability vector and average over known cell members. Cell MSE is mean squared error across the K proportions. Relative reduction compares each model to the corresponding training-only global prior. Conditional7 recloses observed and predicted vectors after removing white and bronze; no observed target labels select prediction keys. Signed pair differences were evaluated at four projected lags within both tile and sector (6,259, 5,013, 3,275, 1,697 pairs). The common-tile endpoint design retains 47 tiles and 6,211/1,697 pairs at 100/1,000 km, not identical origin-directions. We decomposed prediction errors into B, W and cross terms by replaying 96 full fits. Under conditional7, reclosure can alter predicted genus masses, unlike full9. Resampling intervals (10,000 tile resamples) are conditional on fixed losses and do not account for all fold dependence or refitting uncertainty.

Prediction of a mean composition is distinct from recovery of realized variability. Let Z_s be one independent categorical vector with mean p_s for each key s, shared across all cells in a fold. Then

E(||sum_s d_s Z_s||²)=||sum_s d_s p_s||²+sum_s d_s²(1-||p_s||²).

Independent draws per cell would replace d_s² by a_is²+a_js², losing shared-species covariance. The variance term also adds to expected squared prediction error relative to a fixed observed contrast. We previously evaluated 499 draws per model per original sector and the exact full9 identity on the new tiles. These draws represent uncertainty about fixed labels, not flower-colour dynamics or neutral evolution. Restricted palettes with random retained denominators require separate calculations. Recovery of mean divergence is not calibration of a complete predictive distribution.

### 2.5 | Repeated-photo and selection sensitivities

The existing canonical-observation join retains one photo per distinct observation ID. Restricting historical_main, strict9-valid four-hue classifications and exact iNaturalist taxon matches yields 275,976 observations associated with native-recorded keys. Map catalogue labels to four broad classes (white, yellow/orange, red/pink/magenta, blue/purple); bronze has no direct mapping. The photos may overlap catalogue construction. Broad agreement does not validate a fine nine-category label or flower-organ identity.

Among the 4,557 nonbronze keys with at least five observations (repeat5), 2,469 have agreement ≥80% (agreement80); the ≥10 observation, ≥90% sensitivity contains 1,577 keys. We also inspect catalogue status subsets and compare catalogue broad labels with unique observed broad modes for the same 4,499 repeat5 keys. Retain cells with at least 20 selected keys and compare parent memberships on identical eligible edges. Recompute the genus decomposition and strict expectation; no new hue permutations. Separately, 114 eight-category full fits compare nonbronze, repeat5 and agreement80 on 3,305 common cells in 38 tiles, with the 1,000-km guard and previous model settings.

To distinguish consistency selection from membership selection, we generate conditional reference cohorts of 2,469 repeat5 keys, preserving selected counts by original catalogue hue, geographic affinity and bins of valid photo count, occupied cells and native record count; a second design additionally retains genus. There are 99 draws per design. All observed and reference cohorts retain ≥20 keys in 3,225 common cells. For prediction we use the first 19 primary-reference cohorts, 35 common tiles (2,927 cells), and the same guard. The 735 full fits include 70 replays and 665 new reference fits. We compare coupled training/target selection, fixed actual targets with different training selections, and fixed repeat5 training with different target selections. Thirty-two tiles support both endpoint lags (3,462 and 880 pairs). These overlapping conditional reference ranges are descriptive, not random assignments of measurement accuracy or equivalence tests. Full bin definitions, seed, supports and source hashes are in Supporting Information.

### 2.7 | Matched four-block environmental transfer

On both reference cohorts and richness thresholds from Section 2.6, we used the same accepted-identity sector guards and fixed target memberships. Seven environmental summaries are the equal-occupied-cell native range means of present temperature, log precipitation, NPP, NDVI, log woody AGB and LGM temperature and log precipitation changes, computed from the archived 12,295 complete-cell frame. Four blocks comprise genus, contemporary climate, vegetation and historical climate. All 16 predictor subsets were fitted separately for each label source and sector. We retained the 0.5 global pseudocount and genus smoothing of five, used leave-one-key-out training offsets, standardized covariates from training taxa only, and fitted intercept-free ridge multinomial environmental slopes with penalty 0.01. This design is a matched-cohort comparison, not a replay of the previous full9 environmental models. We evaluated the additional pooled cell-MSE gain relative to genus alone, single-block and last-added-block gains, species-sector log loss and four-block Shapley loss attribution. The 9,999 shared within-sector 500-km block resamples use fixed predictions and do not include refitting or selection uncertainty. All original prior losses were replayed before interpretation; no model was selected using held-out outcomes (Supporting Information S17).

### 2.8 | Exact-tip phylogeny and representation

We matched the two botanical-text reference pools to the fixed GBOTB.extended.TPL backbone of V.PhyloMaker2 (Jin & Qian, 2022; 74,529 original tips). Matching used exact source binomials after underscore normalization; no missing tips were grafted. Backbone tips may themselves have inferred placements. The tree-matched pools retained the original membership thresholds (at least 20 matched and 100 parent native keys per evaluation cell). On identical tips, photo states form a nested white/nonwhite, four-class and eight-class hierarchy; botanical text supplies only the first two resolutions. Families with at least 20 matched tips, varying patristic distances and at least 10 matching and 10 mismatching pairs in every representation entered the common marginal comparison. We calculated equal-family mean Spearman correlations and AUCs (the probability that a mismatching pair has greater patristic distance than a matching pair, with half credit for ties). The earlier broad-four comparison used its less restrictive eligibility. We used 999 whole-label permutations within families or genus strata. Refinement tests restricted pairs to a shared parent colour and shuffled child labels within parent or genus × parent; their eligible families differ. Holm correction applies within each cohort, comparison family and null family. For geographic contrasts we retained identical edges across resolutions, with exact global, genus and parent-conditioned Q expectations. These are label-association and descriptive contrast diagnostics, not evolutionary rates (SI S18–S19).

### 3.2 | Absolute contrast growth and taxonomic component shares (Figure 2)

For full9, mean squared B increases from .001761 to .006764 between 100 and 2,000 km, squared W from .000651 to .001135, and cross from -.000140 to +.000407. The respective shares of observed growth in mean Q are 82.92%, 8.02% and 9.07%; fixed7 shares are 88.01%, 4.37% and 7.62%. Between-genus shares are 84.30% and 84.34% on common anchors.

However, large B shares also arise under globally exchangeable labels. In the full9 all-pair analysis the global, genus and strict expected B shares are 82.76%, 94.25% and 88.57%, respectively. In fixed7 they are 83.99%, 95.46% and 93.93%. The observed dominance of B is therefore not by itself evidence that real colours are taxonomically structured.

The absolute changes differ more strongly. Full9 observed mean Q increases by .006034, compared with .002029 under global exchangeability, .004407 under genus exchangeability and .005220 under strict exchangeability. These expected changes correspond to 33.62%, 73.03% and 86.51% of observed growth. Fixed7 observed growth is .016734, compared with .008171, .013438 and .015230; observed/global growth ratios are 2.97 and 2.05 for full9 and fixed7. On common anchors these ratios are 3.07 and 1.82, respectively. These are descriptive ratios of endpoint changes in mean contrasts, not new significance tests or fractions of variance explained.

The residual beyond strict expected growth is a different quantity. In the full9 all-pair analysis its arithmetic components are 46.64% squared B, -0.04% squared W and 53.40% cross; fixed7 gives 28.07%, 3.38% and 68.55%. Alignment of between- and within-genus changes therefore matters to the pooled residual. At the 2,000-km lag itself, rather than the endpoint growth, the cross shares of observed-minus-expected Q are 56.03% and 67.41%. The original residual tests are sensitive to geographic support, and the present calculations do not establish independent component effects.

### 3.3 | Geographic transfer and contrast magnitude (Figure 3; Figures S1, S11–S12)

External congeners reduce cell MSE by 23.36% in the original six-sector folds, and the full model by 43.40%. The full model reduces conditional7 error by 45.74%. In buffered tiles, full9 genus-only gains are 25.49% and 23.91% (500/1,000-km guards); full gains are 44.87% and 41.81%, with improvements in 41/48 and 40/48 tiles. Conditional7 full gains are 49.37% and 49.91%, both improving 44/48 tiles. These gains refer to withheld catalogue labels conditional on known distributions.

In the broad catalogue, full-model signed-contrast gains increase between 100 and 1,000 km from 18.48% to 29.05% at the 500-km guard and from 17.62% to 27.60% at the 1,000-km guard. On the same 47 tiles, the additional full-over-genus gain grows by 4.675 and 4.266 percentage points, of which 2.884 and 2.785 points correspond to between-genus error reductions. The fixed-loss ranges for those B growth components exclude zero ([.841,4.715] and [.839,4.807] pp), while corresponding W ranges include zero. The growth of the incremental gain is thus concentrated in the B and cross terms in the original cohort, not an estimated causal environmental effect.

In original adjacent pairs, the mean-probability full model produces only 6.8% of observed mean JS divergence, whereas shared-species realizations produce 92.85% (89.89% from the global prior). In buffered tiles, the exact shared-species full9 expectation is 94.95% of observed squared contrast at 100 km and 69.87% at 1,000 km under the 500-km guard; corresponding ratios for the 1,000-km guard are 95.03% and 69.57%. Incorrect independent-cell draws instead yield approximately 192% and 89% at the first guard endpoints. A stochastic realization does not improve expected squared point prediction; the original full9 expected realized error was 1.988 times the mean prediction error. These comparisons distinguish contrast magnitude from the prediction of individual signed changes.

### 3.4 | Photo-label consistency and matched species selection (Figure 4; Figures S9–S10)

Only 2,555 native-recorded keys are sampling-consensus-single, 97.34% white or yellow; just 74 original cells retain 100 such keys. Agreement80 retains all eight nonbronze labels, albeit with sparse rare categories. The between-genus share of mean Q growth is 83.58% for all nonbronze keys, 90.36% for repeat5, 94.17% for agreement80 and 95.42% for agreement90. On identical memberships of 4,499 repeat5 keys with unique broad modes, 440 labels differ between representations, yet the corresponding shares are 90.52% using the mapped catalogue and 87.58% using observed broad modes. The observed decomposition remains B-dominated across these operational sensitivities. As the global expectations in Section 3.2 show, this is descriptive robustness, not an independent test of taxonomic colour structure.

Selected membership and geography change simultaneously with agreement. Within repeat5, agreement80 keys have more valid photos (median 65 versus 47) but fewer occupied cells (94 versus 108.5) than nonagreement keys. On 3,225 common cells the agreement80 B share is 93.67%, compared with means of 94.72% and 94.40% in support-matched and genus-plus-support-matched references; both central ranges contain the actual value. Mean replacement is about 742 and 85 keys respectively. Thus the greater B share in the selected cohort does not require a measurement-quality explanation; the strict reference has limited exchangeability. These selection comparisons do not test whether B predominance exceeds a global-label baseline. Broad-lag residuals also weaken in the selected and reference cohorts.

On 3,305 common cells, buffered genus-only MSE gains for all nonbronze, repeat5 and agreement80 are 31.44%, 23.38% and 20.33%, while full gains are 30.06%, 24.69% and 22.09%. This retains transferable genus information but not a large universal environmental increment. At common tiles, agreement80 full-minus-genus gain changes from +1.25 to -.18 pp between 100 and 1,000 km, whereas all nonbronze changes from +2.57 to +7.74 pp. The repeat5 and agreement80 exact shared-key amplitude ratios also show little decline with lag (agreement80: 104.94% to 99.23%), unlike the broad catalogue.

In the matched-selection prediction design (2,927 common cells), the observed change in incremental gain lies within all three reference ranges (coupled actual -2.12 pp, reference mean -.01; fixed actual targets -2.12 versus -1.41; fixed repeat5 training +.42 versus +1.32). With identical actual targets, full-model MSE is .001752 using agreement80 training versus mean .002128 across the 19 reference trainings; 18 reference trainings have higher loss and one lower. These comparisons suggest that selected training cohorts differ in predictability, but do not isolate label accuracy. They do not establish equivalence of cohorts or a causal reliability effect.

### 3.6 | Environmental prediction on matched label sources (Supporting Information S17)

All 644 ridge fits converged, and 92 original prior losses were reproduced (maximum absolute discrepancy 1.50 × 10^-16). Adding modern climate or vegetation individually to genus improved primary photographic prediction by 7.02% or 13.69%, but worsened botanical-text prediction by 21.11% or 9.95%. Historical climate alone over genus worsened both sources (19.11% and 47.66%). The full environmental model increased error relative to genus alone by 15.55% in photographs (conditional fixed-loss range for gain -27.42 to -4.50%) and 23.53% in text (-29.44 to -17.84%). Both regional mean-error and within-sector centered MSE increased under the full model. The 1,732-key generic-flower reference yielded positive single additions of modern climate and vegetation in both label sources, at both thresholds. All-environment addition improved the photographic but not the text predictions in that more inclusive reference. Historical-climate-only additions over genus were negative in all eight source-by-cohort comparisons; the last-added historical block was positive for the two stricter text thresholds but negative in the other six. These retrospective diagnostics support a cohort- and model-dependent environmental increment, not a general causal environmental rule.



## S28 | Common-predictor four-loss tree-position comparison

All 15 previously fixed donor folds and labels were retained. Prior common-predictor, BHL tree-null and northern Baseflor ZIPs and their CSVs were independently verified before fitting. The 999 mappings per cohort/null extend the original 199 with fixed generators and seeds. All 3,184 archived clipped signed losses and 96 real-model losses replayed. The new estimator restores the same training intercept and simplex projection before aggregation for every fit; edge clipping is used only for historical replay. Losses are absolute L, signed Q, squared sector mean error and centered L. Gains use variance-scaled taxonomy. Both fixed weights aggregate loss before ratios. Each cohort has one Holm32 family, distinct from earlier signed-only families. BHL cohorts overlap and shared distributions do not constitute independent replication. No formal test of differences between outcomes or across sources; centered loss is diagnostic. All 5,994 mappings and 29,970 refits completed. The three latest result ZIP/member bytes remain unverified independently.

[Final report](../docs/MOIS_TREE_POSITION_ERROR_PARTITION_RESULTS_20261210.md) · [design](../docs/MOIS_TREE_POSITION_ERROR_PARTITION_DESIGN_20261210.md) · [workflow](https://github.com/zuizui0223/mois/actions/runs/48483613860). Full-precision receipts: [explicit_perianth](../results/source_receipts/mois_tree_position_error_partition_20261210_explicit_perianth.json) · [generic_flower](../results/source_receipts/mois_tree_position_error_partition_20261210_generic_flower.json) · [baseflor_north](../results/source_receipts/mois_tree_position_error_partition_20261210_baseflor_north.json). All tables below are preserved verbatim from the final report; no new testing during integration.

### Three-cohort support and correction summary

| Cohort | Tips | Edges | Holm p < .05 | Holm p = .05 | Minimum Holm p | Historical null loss replays |
|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 7574 | 0 | 0 | 0.064 | 796 |
| generic_flower | 1149 | 10700 | 2 | 0 | 0.032 | 796 |
| baseflor_north | 686 | 3948 | 7 | 2 | 0.032 | 1592 |

### Comparisons at or below .05

| Cohort | Null | Weighting | Source | Loss | Holm32 p |
|---|---|---|---|---|---:|
| generic_flower | equal_size_genus_blocks | pooled_edges | external4 | signed_mse | 0.032 |
| generic_flower | equal_size_genus_blocks | equal_sector | external4 | signed_mse | 0.032 |
| baseflor_north | within_genus_family | pooled_edges | photo4 | signed_mse | 0.032 |
| baseflor_north | within_genus_family | pooled_edges | photo4 | centered_level_mse | 0.032 |
| baseflor_north | within_genus_family | equal_sector | photo4 | signed_mse | 0.050 |
| baseflor_north | within_genus_family | equal_sector | photo4 | centered_level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | photo4 | signed_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | signed_mse | 0.050 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | 0.032 |

### BHL explicit perianth: all 32 comparisons

| Null | Weighting | Source | Loss | Real gain (%) | Null mean gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm32 p |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| within_genus_family | pooled_edges | photo4 | level_mse | +0.841 | +1.341 [+0.869, +1.888] | -0.499 | 982/999 | 0.983 | 1.000 |
| within_genus_family | pooled_edges | photo4 | signed_mse | +1.876 | +1.911 [+1.742, +2.114] | -0.034 | 623/999 | 0.624 | 1.000 |
| within_genus_family | pooled_edges | photo4 | sector_mean_bias_mse | -1.455 | -0.489 [-1.484, +0.473] | -0.965 | 968/999 | 0.969 | 1.000 |
| within_genus_family | pooled_edges | photo4 | centered_level_mse | +2.548 | +2.701 [+2.444, +3.029] | -0.153 | 850/999 | 0.851 | 1.000 |
| within_genus_family | pooled_edges | external4 | level_mse | -0.417 | -0.307 [-0.733, +0.097] | -0.110 | 718/999 | 0.719 | 1.000 |
| within_genus_family | pooled_edges | external4 | signed_mse | +0.494 | +0.320 [+0.205, +0.429] | +0.174 | 4/999 | 0.005 | 0.145 |
| within_genus_family | pooled_edges | external4 | sector_mean_bias_mse | -0.496 | -0.041 [-1.176, +0.969] | -0.455 | 816/999 | 0.817 | 1.000 |
| within_genus_family | pooled_edges | external4 | centered_level_mse | -0.380 | -0.434 [-0.634, -0.209] | +0.054 | 304/999 | 0.305 | 1.000 |
| within_genus_family | equal_sector | photo4 | level_mse | +0.179 | +0.464 [+0.153, +0.792] | -0.284 | 962/999 | 0.963 | 1.000 |
| within_genus_family | equal_sector | photo4 | signed_mse | +0.963 | +0.978 [+0.742, +1.196] | -0.015 | 556/999 | 0.557 | 1.000 |
| within_genus_family | equal_sector | photo4 | sector_mean_bias_mse | -0.692 | -0.252 [-0.709, +0.266] | -0.440 | 967/999 | 0.968 | 1.000 |
| within_genus_family | equal_sector | photo4 | centered_level_mse | +1.449 | +1.507 [+1.299, +1.709] | -0.057 | 703/999 | 0.704 | 1.000 |
| within_genus_family | equal_sector | external4 | level_mse | -2.959 | -3.030 [-3.255, -2.798] | +0.071 | 257/999 | 0.258 | 1.000 |
| within_genus_family | equal_sector | external4 | signed_mse | -0.507 | -0.610 [-0.715, -0.492] | +0.103 | 46/999 | 0.047 | 1.000 |
| within_genus_family | equal_sector | external4 | sector_mean_bias_mse | -5.745 | -5.834 [-6.273, -5.381] | +0.089 | 344/999 | 0.345 | 1.000 |
| within_genus_family | equal_sector | external4 | centered_level_mse | -1.218 | -1.277 [-1.424, -1.099] | +0.059 | 236/999 | 0.237 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | level_mse | +0.841 | -0.361 [-2.275, +1.333] | +1.202 | 89/999 | 0.090 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | signed_mse | +1.876 | +0.724 [-0.220, +1.760] | +1.152 | 13/999 | 0.014 | 0.378 |
| equal_size_genus_blocks | pooled_edges | photo4 | sector_mean_bias_mse | -1.455 | -2.090 [-5.263, +1.074] | +0.635 | 341/999 | 0.342 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | centered_level_mse | +2.548 | +0.925 [-0.541, +2.323] | +1.623 | 11/999 | 0.012 | 0.336 |
| equal_size_genus_blocks | pooled_edges | external4 | level_mse | -0.417 | -1.759 [-3.606, +0.201] | +1.341 | 81/999 | 0.082 | 1.000 |
| equal_size_genus_blocks | pooled_edges | external4 | signed_mse | +0.494 | -1.027 [-1.883, -0.167] | +1.522 | 1/999 | 0.002 | 0.064 |
| equal_size_genus_blocks | pooled_edges | external4 | sector_mean_bias_mse | -0.496 | -1.569 [-5.627, +2.703] | +1.073 | 298/999 | 0.299 | 1.000 |
| equal_size_genus_blocks | pooled_edges | external4 | centered_level_mse | -0.380 | -1.848 [-3.140, -0.379] | +1.469 | 25/999 | 0.026 | 0.650 |
| equal_size_genus_blocks | equal_sector | photo4 | level_mse | +0.179 | -2.734 [-4.713, -0.780] | +2.913 | 1/999 | 0.002 | 0.064 |
| equal_size_genus_blocks | equal_sector | photo4 | signed_mse | +0.963 | -0.473 [-2.370, +1.679] | +1.436 | 90/999 | 0.091 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | sector_mean_bias_mse | -0.692 | -4.628 [-7.777, -1.693] | +3.936 | 2/999 | 0.003 | 0.090 |
| equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | +1.449 | +0.028 [-1.724, +1.991] | +1.421 | 67/999 | 0.068 | 1.000 |
| equal_size_genus_blocks | equal_sector | external4 | level_mse | -2.959 | -2.230 [-4.213, +0.000] | -0.729 | 750/999 | 0.751 | 1.000 |
| equal_size_genus_blocks | equal_sector | external4 | signed_mse | -0.507 | -1.451 [-2.254, -0.552] | +0.944 | 19/999 | 0.020 | 0.520 |
| equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | -5.745 | -4.082 [-8.671, +1.151] | -1.663 | 743/999 | 0.744 | 1.000 |
| equal_size_genus_blocks | equal_sector | external4 | centered_level_mse | -1.218 | -1.072 [-2.360, +0.146] | -0.145 | 596/999 | 0.597 | 1.000 |

### BHL inclusive generic flower: all 32 comparisons

| Null | Weighting | Source | Loss | Real gain (%) | Null mean gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm32 p |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| within_genus_family | pooled_edges | photo4 | level_mse | +2.466 | +2.561 [+2.255, +2.904] | -0.095 | 728/999 | 0.729 | 1.000 |
| within_genus_family | pooled_edges | photo4 | signed_mse | +1.905 | +1.900 [+1.795, +2.018] | +0.005 | 454/999 | 0.455 | 1.000 |
| within_genus_family | pooled_edges | photo4 | sector_mean_bias_mse | +0.965 | +1.104 [+0.629, +1.623] | -0.139 | 711/999 | 0.712 | 1.000 |
| within_genus_family | pooled_edges | photo4 | centered_level_mse | +3.819 | +3.875 [+3.660, +4.092] | -0.056 | 690/999 | 0.691 | 1.000 |
| within_genus_family | pooled_edges | external4 | level_mse | +5.473 | +5.389 [+5.170, +5.631] | +0.084 | 230/999 | 0.231 | 1.000 |
| within_genus_family | pooled_edges | external4 | signed_mse | +3.591 | +3.539 [+3.463, +3.620] | +0.052 | 105/999 | 0.106 | 1.000 |
| within_genus_family | pooled_edges | external4 | sector_mean_bias_mse | +6.433 | +6.233 [+5.879, +6.627] | +0.201 | 133/999 | 0.134 | 1.000 |
| within_genus_family | pooled_edges | external4 | centered_level_mse | +4.690 | +4.701 [+4.539, +4.868] | -0.011 | 538/999 | 0.539 | 1.000 |
| within_genus_family | equal_sector | photo4 | level_mse | +0.386 | +0.267 [-0.044, +0.568] | +0.120 | 308/999 | 0.309 | 1.000 |
| within_genus_family | equal_sector | photo4 | signed_mse | +1.086 | +1.065 [+0.932, +1.202] | +0.021 | 388/999 | 0.389 | 1.000 |
| within_genus_family | equal_sector | photo4 | sector_mean_bias_mse | -0.760 | -0.968 [-1.453, -0.495] | +0.208 | 254/999 | 0.255 | 1.000 |
| within_genus_family | equal_sector | photo4 | centered_level_mse | +1.442 | +1.404 [+1.210, +1.610] | +0.038 | 380/999 | 0.381 | 1.000 |
| within_genus_family | equal_sector | external4 | level_mse | +3.412 | +3.333 [+3.187, +3.489] | +0.079 | 137/999 | 0.138 | 1.000 |
| within_genus_family | equal_sector | external4 | signed_mse | +2.870 | +2.821 [+2.749, +2.887] | +0.049 | 85/999 | 0.086 | 1.000 |
| within_genus_family | equal_sector | external4 | sector_mean_bias_mse | +3.780 | +3.606 [+3.367, +3.854] | +0.175 | 76/999 | 0.077 | 1.000 |
| within_genus_family | equal_sector | external4 | centered_level_mse | +3.054 | +3.068 [+2.951, +3.179] | -0.013 | 573/999 | 0.574 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | level_mse | +2.466 | +1.544 [-0.872, +3.810] | +0.922 | 229/999 | 0.230 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | signed_mse | +1.905 | +0.856 [+0.113, +1.668] | +1.048 | 8/999 | 0.009 | 0.225 |
| equal_size_genus_blocks | pooled_edges | photo4 | sector_mean_bias_mse | +0.965 | +1.397 [-2.836, +5.234] | -0.432 | 583/999 | 0.584 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | centered_level_mse | +3.819 | +1.677 [+0.173, +3.149] | +2.142 | 2/999 | 0.003 | 0.090 |
| equal_size_genus_blocks | pooled_edges | external4 | level_mse | +5.473 | +2.659 [+0.947, +4.343] | +2.814 | 3/999 | 0.004 | 0.116 |
| equal_size_genus_blocks | pooled_edges | external4 | signed_mse | +3.591 | +1.952 [+1.271, +2.685] | +1.639 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | pooled_edges | external4 | sector_mean_bias_mse | +6.433 | +2.065 [-0.839, +4.782] | +4.368 | 3/999 | 0.004 | 0.116 |
| equal_size_genus_blocks | pooled_edges | external4 | centered_level_mse | +4.690 | +3.142 [+1.932, +4.462] | +1.548 | 10/999 | 0.011 | 0.264 |
| equal_size_genus_blocks | equal_sector | photo4 | level_mse | +0.386 | -0.417 [-2.452, +1.485] | +0.803 | 211/999 | 0.212 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | signed_mse | +1.086 | +0.087 [-0.704, +0.960] | +0.999 | 13/999 | 0.014 | 0.322 |
| equal_size_genus_blocks | equal_sector | photo4 | sector_mean_bias_mse | -0.760 | -1.628 [-5.478, +1.782] | +0.868 | 325/999 | 0.326 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | +1.442 | +0.699 [-0.351, +1.814] | +0.743 | 100/999 | 0.101 | 1.000 |
| equal_size_genus_blocks | equal_sector | external4 | level_mse | +3.412 | +0.372 [-1.341, +2.481] | +3.040 | 3/999 | 0.004 | 0.116 |
| equal_size_genus_blocks | equal_sector | external4 | signed_mse | +2.870 | +1.168 [+0.526, +1.828] | +1.702 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | +3.780 | -1.309 [-4.306, +2.368] | +5.090 | 5/999 | 0.006 | 0.156 |
| equal_size_genus_blocks | equal_sector | external4 | centered_level_mse | +3.054 | +2.004 [+0.979, +3.033] | +1.050 | 23/999 | 0.024 | 0.528 |

### Baseflor northern target: all 32 comparisons

| Null | Weighting | Source | Loss | Real gain (%) | Null mean gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm32 p |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| within_genus_family | pooled_edges | photo4 | level_mse | -1.323 | -1.545 [-2.548, -0.661] | +0.222 | 429/999 | 0.430 | 1.000 |
| within_genus_family | pooled_edges | photo4 | signed_mse | +0.474 | +0.147 [-0.021, +0.307] | +0.327 | 0/999 | 0.001 | 0.032 |
| within_genus_family | pooled_edges | photo4 | sector_mean_bias_mse | -2.335 | -2.450 [-3.803, -1.244] | +0.115 | 498/999 | 0.499 | 1.000 |
| within_genus_family | pooled_edges | photo4 | centered_level_mse | +1.520 | +0.996 [+0.757, +1.266] | +0.524 | 0/999 | 0.001 | 0.032 |
| within_genus_family | pooled_edges | external4 | level_mse | -1.201 | -1.434 [-1.811, -1.020] | +0.233 | 144/999 | 0.145 | 1.000 |
| within_genus_family | pooled_edges | external4 | signed_mse | +1.274 | +1.247 [+1.164, +1.332] | +0.027 | 245/999 | 0.246 | 1.000 |
| within_genus_family | pooled_edges | external4 | sector_mean_bias_mse | -1.959 | -2.233 [-2.676, -1.752] | +0.274 | 146/999 | 0.147 | 1.000 |
| within_genus_family | pooled_edges | external4 | centered_level_mse | +3.259 | +3.271 [+3.174, +3.387] | -0.012 | 570/999 | 0.571 | 1.000 |
| within_genus_family | equal_sector | photo4 | level_mse | +8.935 | +7.383 [+6.303, +8.477] | +1.552 | 4/999 | 0.005 | 0.115 |
| within_genus_family | equal_sector | photo4 | signed_mse | +2.097 | +1.264 [+0.842, +1.718] | +0.833 | 1/999 | 0.002 | 0.050 |
| within_genus_family | equal_sector | photo4 | sector_mean_bias_mse | +9.992 | +8.394 [+7.061, +9.736] | +1.598 | 12/999 | 0.013 | 0.260 |
| within_genus_family | equal_sector | photo4 | centered_level_mse | +3.689 | +2.363 [+1.867, +2.944] | +1.326 | 0/999 | 0.001 | 0.032 |
| within_genus_family | equal_sector | external4 | level_mse | +3.340 | +3.178 [+2.789, +3.647] | +0.162 | 218/999 | 0.219 | 1.000 |
| within_genus_family | equal_sector | external4 | signed_mse | +2.932 | +2.807 [+2.666, +2.950] | +0.125 | 50/999 | 0.051 | 0.816 |
| within_genus_family | equal_sector | external4 | sector_mean_bias_mse | +3.206 | +3.040 [+2.586, +3.569] | +0.165 | 245/999 | 0.246 | 1.000 |
| within_genus_family | equal_sector | external4 | centered_level_mse | +4.009 | +3.867 [+3.683, +4.073] | +0.142 | 78/999 | 0.079 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | level_mse | -1.323 | -1.909 [-6.317, +5.051] | +0.586 | 343/999 | 0.344 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | signed_mse | +0.474 | -1.121 [-1.894, +0.057] | +1.595 | 6/999 | 0.007 | 0.154 |
| equal_size_genus_blocks | pooled_edges | photo4 | sector_mean_bias_mse | -2.335 | -2.447 [-8.218, +6.734] | +0.112 | 402/999 | 0.403 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | centered_level_mse | +1.520 | -0.397 [-1.665, +1.159] | +1.917 | 8/999 | 0.009 | 0.189 |
| equal_size_genus_blocks | pooled_edges | external4 | level_mse | -1.201 | -2.612 [-3.542, -1.254] | +1.411 | 23/999 | 0.024 | 0.414 |
| equal_size_genus_blocks | pooled_edges | external4 | signed_mse | +1.274 | +0.657 [+0.195, +1.208] | +0.617 | 12/999 | 0.013 | 0.260 |
| equal_size_genus_blocks | pooled_edges | external4 | sector_mean_bias_mse | -1.959 | -3.600 [-4.681, -2.010] | +1.640 | 22/999 | 0.023 | 0.414 |
| equal_size_genus_blocks | pooled_edges | external4 | centered_level_mse | +3.259 | +3.199 [+2.592, +4.001] | +0.060 | 385/999 | 0.386 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | level_mse | +8.935 | +10.904 [+6.136, +14.835] | -1.969 | 816/999 | 0.817 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | signed_mse | +2.097 | -0.631 [-1.804, +0.714] | +2.728 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | photo4 | sector_mean_bias_mse | +9.992 | +13.062 [+7.362, +17.790] | -3.070 | 871/999 | 0.872 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | +3.689 | +0.192 [-1.643, +2.048] | +3.496 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | external4 | level_mse | +3.340 | -0.517 [-2.638, +1.626] | +3.856 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | external4 | signed_mse | +2.932 | +1.451 [+0.607, +2.385] | +1.480 | 1/999 | 0.002 | 0.050 |
| equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | +3.206 | -1.283 [-3.801, +1.231] | +4.488 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | external4 | centered_level_mse | +4.009 | +3.305 [+2.384, +4.321] | +0.704 | 91/999 | 0.092 | 1.000 |

The broader tests support actual tree-position information for more than signed prediction on northern Baseflor, but not all sources and cohorts. Strict BHL has no Holm32 rejection. The two inclusive BHL text signed comparisons use overlapping observations and the northern results do not close the six-sector global HOLD. A difference between p-values is not a difference-of-effects test. Earlier signed-only results in S22/S25 and common-predictor results in S26 retain their original scopes.

## S29 | Matched-source local rainfall and genus-composition partition

The primary statistical protocol is fixed in [BHL design](../docs/MOIS_BHL_LOCAL_MOISTURE_PARTITION_DESIGN_20261211.md) and [Baseflor design](../docs/MOIS_BASEFLOR_LOCAL_MOISTURE_PARTITION_DESIGN_20261211.md). The decomposition is linear in fixed catalogue composition, distinct from the midpoint pairwise contrast decomposition in S4, and from the prediction error decomposition in S26/S28. The primary cell outcome is white proportion, with a joint four-class strict residual test; no claims of independent associations for the other three colour classes are added. This new analysis uses the full matched BHL pool, not only its exact-tree subset. Baseflor retains the previous exact-tip restriction as a fixed identity cohort. The 500-km FE model controls local temperature, elevation and matched richness, with sector-specific 1,000-km SE clusters. All 999 paired-label mappings preserve species membership, stratum and photo/text pairing. Native footprint bins and affinity use the entire matched native footprint. Primary comparisons and sensitivities retain separate Holm4 families. No source difference, meta-analysis, causal mediation or equivalence test was performed.

### S29.1 | BHL completed analysis (source result document)

The following record is reproduced as an executed-results reference; its original links resolve relative to the docs directory in the source file. The source version and links are available in [the original result report](../docs/MOIS_BHL_LOCAL_MOISTURE_PARTITION_RESULTS_20261211.md). The preserved numerical source is [the full-precision log receipt](../results/source_receipts/mois_bhl_local_moisture_partition_20261211_log_receipt.json). At execution the original v0.18 was unchanged; v0.19 now integrates the result.

#### MOIS — matched botanical-label local moisture / genus composition partition (11 Dec 2026 JST)

**Complete.** [Fixed design](../docs/MOIS_BHL_LOCAL_MOISTURE_PARTITION_DESIGN_20261211.md) · [successful run 48586510816](https://github.com/zuizui0223/mois/actions/runs/48586510816) · [code at executed commit](https://github.com/zuizui0223/mois/blob/3fd74d9c4ae7f91c85ed7ca7caf8d0815395b6d9/scripts/analysis/mois_bhl_local_moisture_partition_20261211.py). No new source or label, no outcome-based model choice. First run failed on missing transitive statsmodels dependency; second run verified all input sources but failed before any result because np.tile repeated the identity vector along columns by the species count. The corrected implementation uses (draws,1) and checks every permutation for exact bijection and stratum preservation. All frozen estimands and seed preserved.

#### 1. Primary result

On 1,129 exact matched native keys (175,115 incidences), 2,987 climate/elevation complete eligible cells and 2,903 cells in 375 nonsingleton within-sector 500-km FE groups, 148 sector-specific 1000-km SE clusters, white fractions increase with local annual log rainfall in both label sources, controlling annual temperature, elevation and log matched richness. Rainfall SD 0.616145. The positive slope is largely reproduced by genus composition with fixed genus colour frequencies in each source. All slopes in percentage points per cohort SD; intervals are conditional cluster-robust 95% intervals, not source-label or selection uncertainty.

| Source | Observed | Genus composition | Within-genus breadth/affinity | Strict residual | White null p | Joint Holm4 |
| --- | --- | --- | --- | --- | --- | --- |
| photo | 2.3576 [1.5984, 3.1167] | 2.0504 [1.4116, 2.6892] | 0.4497 [0.1297, 0.7697] | -0.1426 [-0.4322, 0.1471] | 0.4490 | 1.0000 |
| external | 1.6286 [0.6372, 2.6200] | 1.6686 [0.8084, 2.5287] | -0.0167 [-0.3161, 0.2827] | -0.0233 [-0.2041, 0.1576] | 0.8660 | 0.9880 |

For photo, observed 2.357562 = 2.050416 + 0.449703 − 0.142556; text 1.628632 = 1.668569 − 0.016682 − 0.023255. White permutation Holm4 = 1 for both, joint Holm4 = 1 / .988. The primary strict-null mobile donor subset is only 164 keys in 65 strata (14.53% of 1,129), so non-rejection cannot establish equivalence or absence of sorting. The more inclusive cohort has 264 mobile keys / 101 strata (15.24% of 1,732). Observed and genus-component slopes are conditional descriptive associations using the known full matched catalogue, not holdout predictions, evolutionary mechanisms, causal mediation, individual phenotype plasticity or independently expert-verified flower colours.

#### 2. Fixed sensitivities

| Cohort | Keys | Incidences | Complete cells | 500km cells | 500km groups | Mobile keys |
| --- | --- | --- | --- | --- | --- | --- |
| explicit_perianth_20 | 1129 | 175115 | 2987 | 2903 | 375 | 164 |
| explicit_perianth_50 | 1129 | 175115 | 1044 | 988 | 147 | 164 |
| include_generic_flower_20 | 1732 | 252856 | 3707 | 3625 | 444 | 264 |
| include_generic_flower_50 | 1732 | 252856 | 1724 | 1650 | 241 | 264 |

| Cohort | Design | Source | Total | Genus | Range/affinity | Residual | White Holm4 | Joint Holm4 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| explicit_perianth_20 | within500 | photo | 2.3576 | 2.0504 | 0.4497 | -0.1426 | 1.0000 | 1.0000 |
| explicit_perianth_20 | within500 | external | 1.6286 | 1.6686 | -0.0167 | -0.0233 | 1.0000 | 0.9880 |
| explicit_perianth_20 | within1000 | photo | 2.6889 | 2.3295 | 0.5454 | -0.1860 | 1.0000 | 1.0000 |
| explicit_perianth_20 | within1000 | external | 1.3201 | 1.4333 | -0.0884 | -0.0247 | 1.0000 | 0.6080 |
| explicit_perianth_20 | pooled | photo | 5.4175 | 4.3600 | 1.3138 | -0.2563 | 1.0000 | 1.0000 |
| explicit_perianth_20 | pooled | external | 2.4134 | 2.1020 | 0.0898 | 0.2215 | 0.8680 | 1.0000 |
| explicit_perianth_50 | within500 | photo | 1.5164 | 1.3876 | 0.4019 | -0.2730 | 0.5520 | 0.5520 |
| explicit_perianth_50 | within500 | external | 1.4039 | 1.3216 | 0.0868 | -0.0045 | 0.9770 | 0.6960 |
| explicit_perianth_50 | within1000 | photo | 1.7424 | 1.5673 | 0.4448 | -0.2697 | 0.6240 | 0.7590 |
| explicit_perianth_50 | within1000 | external | 1.2193 | 1.1308 | 0.0842 | 0.0043 | 0.9800 | 0.9800 |
| explicit_perianth_50 | pooled | photo | 4.2268 | 3.0052 | 1.4004 | -0.1788 | 0.9660 | 0.9660 |
| explicit_perianth_50 | pooled | external | 2.2734 | 2.0451 | -0.0726 | 0.3009 | 0.2040 | 0.9660 |
| include_generic_flower_20 | within500 | photo | 2.4716 | 2.2540 | 0.3297 | -0.1120 | 1.0000 | 1.0000 |
| include_generic_flower_20 | within500 | external | 2.0012 | 1.9223 | 0.0287 | 0.0502 | 1.0000 | 1.0000 |
| include_generic_flower_20 | within1000 | photo | 2.7466 | 2.4274 | 0.3571 | -0.0379 | 1.0000 | 1.0000 |
| include_generic_flower_20 | within1000 | external | 2.0536 | 2.0363 | 0.0341 | -0.0169 | 1.0000 | 1.0000 |
| include_generic_flower_20 | pooled | photo | 5.6417 | 4.9253 | 0.8423 | -0.1259 | 1.0000 | 1.0000 |
| include_generic_flower_20 | pooled | external | 4.1913 | 4.0265 | 0.1982 | -0.0333 | 1.0000 | 1.0000 |
| include_generic_flower_50 | within500 | photo | 1.8871 | 1.8291 | 0.1449 | -0.0869 | 1.0000 | 1.0000 |
| include_generic_flower_50 | within500 | external | 1.5359 | 1.6513 | -0.0412 | -0.0742 | 1.0000 | 1.0000 |
| include_generic_flower_50 | within1000 | photo | 2.0885 | 1.8778 | 0.2876 | -0.0769 | 1.0000 | 0.4600 |
| include_generic_flower_50 | within1000 | external | 1.3441 | 1.3742 | 0.0577 | -0.0878 | 1.0000 | 1.0000 |
| include_generic_flower_50 | pooled | photo | 4.8488 | 4.1522 | 0.8137 | -0.1170 | 1.0000 | 1.0000 |
| include_generic_flower_50 | pooled | external | 3.6867 | 3.4999 | 0.2947 | -0.1079 | 1.0000 | 1.0000 |

All 24 cohort × source × scale combinations have positive total and genus-component slopes, with nominal 95% cluster intervals wholly above zero in 24/24 and 24/24 respectively. Genus/total slope ratios are 71.1001–108.5699%, descriptive ratios, not fractions of causal explained variation; values above 100% arise when remaining components offset the genus slope. None of the 48 tests passes its Holm4 family (minimum adjusted p=0.204). Families overlap, not independent replications. Local-scale effects are smaller than pooled effects but sample support and SD differ across thresholds. Across the six strict-reference photo combinations the strict residual is negative in every point estimate; no corrected residual test rejects. Two nominal residual cluster intervals exclude zero (explicit50 within500 photo and pooled external); neither conditional null test rejects after adjustment, and these test different hypotheses. Do not select a favorable scale or claim no biological effect.

#### 3. Scientific consequence

The primary shared positive result is an association between moisture and floral-colour composition that is reproduced mainly by which genera constitute the recorded flora, even when colour labels come from independent botanical descriptions. This directly complements v0.18 lineage transfer, but does not measure how much of the evolutionary history of flower colour is attributable to moisture. The within-genus breadth/affinity conditioning may absorb genuine past ecological sorting; fixed memberships and label-source disagreement remain limitations. This result is not a universal effect across global plant species or true occurrence-level petals. Annual precipitation is not VPD, soil water availability or flowering-season climate. The next question is whether the shared genus-composition signal extends to a disjoint colour-source cohort, not searching more photo-only significant residuals.

#### 4. Verification

All 480 coefficients and 48 tests written in the successful run's result archive [16424004417](https://github.com/zuizui0223/mois/actions/runs/48586510816/artifacts/16424004417), reported ZIP SHA256 b371f6b38ec843d0aaffd798f59e3f451fdf23eba6c5a3bc13cc2908af593cf2, 24,321 bytes. Original source hashes and two output CSV hashes in [log-derived receipt](../results/source_receipts/mois_bhl_local_moisture_partition_20261211_log_receipt.json). The archive itself has not been independently downloaded/byte-verified in this turn. Full-precision 120 white slope rows and 48 test rows from success logs are preserved; 360 other coefficient rows remain in the reported artifact, not independently inspected. Recalculated all white additive identities and white-null cross-matches (max 9.325873406851315e-15), all 12 Holm4 adjustments (max 0). Independent 240-row synthetic check: direct fixed-effect dummy regression and statsmodels cluster SE versus the implemented within transform, discrepancies <2e-16; slope operator and component decomposition <7e-16, 999 valid simulated mappings. This is algorithm verification, not independent data validation. Main and v0.18 unchanged.


### S29.2 | Baseflor completed replication (source result document)

[Original report](../docs/MOIS_BASEFLOR_LOCAL_MOISTURE_PARTITION_RESULTS_20261211.md) · [full-precision receipt](../results/source_receipts/mois_baseflor_local_moisture_partition_20261211_log_receipt.json). The three northern sector omissions are dependent descriptive diagnostics with the full-cohort reference frequencies retained.

#### MOIS — Baseflor independent-label northern moisture replication (11 December 2026 JST)

**Completed** [frozen design](../docs/MOIS_BASEFLOR_LOCAL_MOISTURE_PARTITION_DESIGN_20261211.md) · [successful run 48649032621](https://github.com/zuizui0223/mois/actions/runs/48649032621) · [all numerical results and source receipt](../results/source_receipts/mois_baseflor_local_moisture_partition_20261211_log_receipt.json). The BHL-disjoint 686-key target, qualification ZIP and all four member digests, identity keys, source workbook parsing, two colour margins, 141,155 native incidences and 1,147 eligible cells were replayed. This reuses the BHL partition function without model or threshold selection. The earlier six-sector HOLD remains unchanged. Source label independence is not independent geography or expert phenotype validation.

#### 1. Primary results

1,109 cells in 146 within-sector 500-km FE groups, 56 sector-specific 1000-km clusters. Annual log1p precipitation SD 0.3965028423583348; control local annual temperature, elevation and log matched richness. Slopes are percentage points per cohort-specific precipitation SD, with conditional cluster 95% intervals.

| Source | Observed | Genus composition | Within-genus breadth/affinity | Strict residual | White null p |
| --- | --- | --- | --- | --- | --- |
| photo | 0.5079 [-0.1824, 1.1981] | 0.6881 [-0.1016, 1.4778] | -0.3235 [-0.6861, 0.0392] | 0.1432 [-0.1956, 0.4820] | 0.5520 |
| external | 1.7390 [0.5559, 2.9222] | 1.2359 [0.2996, 2.1722] | 0.5012 [0.2752, 0.7272] | 0.0019 [-0.3130, 0.3168] | 0.9920 |

The independent Baseflor botanical labels show a positive total slope (1.7390 [0.5559, 2.9222]) and positive genus-composition slope (1.2359 [0.2996, 2.1722]); 71.07% is their descriptive slope ratio, not causal explained variation. The remaining within-genus slope is 0.5031 [0.1365, 0.8697], nearly entirely reproduced by the range-breadth/affinity component (0.5012). The strict residual is 0.0019 [−0.3130, 0.3168]. The matched photographic estimates are positive but both total and genus cluster intervals include zero. Thus the BHL botanical-label association and its genus component replicate in this geographically restricted independent label source; equally strong local photo replication is not established. The strict null moves paired labels among 173 keys in 51 strata (25.22% of 686), so a non-rejection does not establish absence of finer sorting.

#### 2. Fixed scale sensitivity

| Design | Source | Observed | Genus | Range/affinity | Residual | White Holm4 | Joint Holm4 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| within500 | photo | 0.5079 [-0.1824, 1.1981] | 0.6881 [-0.1016, 1.4778] | -0.3235 [-0.6861, 0.0392] | 0.1432 [-0.1956, 0.4820] | 1.0000 | 1.0000 |
| within500 | external | 1.7390 [0.5559, 2.9222] | 1.2359 [0.2996, 2.1722] | 0.5012 [0.2752, 0.7272] | 0.0019 [-0.3130, 0.3168] | 1.0000 | 1.0000 |
| within1000 | photo | -0.0073 [-0.9085, 0.8940] | 0.2522 [-0.4437, 0.9481] | -0.3796 [-0.6966, -0.0626] | 0.1201 [-0.2011, 0.4413] | 1.0000 | 1.0000 |
| within1000 | external | 1.7200 [0.9109, 2.5290] | 1.1874 [0.4768, 1.8981] | 0.3648 [0.1873, 0.5423] | 0.1677 [-0.1872, 0.5227] | 1.0000 | 1.0000 |
| pooled | photo | 2.4354 [1.0963, 3.7744] | 2.7465 [1.7266, 3.7664] | -0.1154 [-0.5919, 0.3611] | -0.1957 [-0.4408, 0.0493] | 1.0000 | 1.0000 |
| pooled | external | 2.2904 [1.6701, 2.9106] | 2.0919 [1.5246, 2.6592] | 0.3387 [0.1800, 0.4974] | -0.1402 [-0.3483, 0.0678] | 1.0000 | 1.0000 |

All three Baseflor botanical-label total and genus point estimates and nominal intervals are positive. Photo total changes to −0.0073 at 1000 km, and photo local genus/total intervals include zero at both FE scales. In the pooled photo model both are positive. No one of 12 conditional white/joint tests rejects within its Holm4 family (all adjusted p=1). The 173 mobile paired keys and nested supports limit inference; this is not equivalence.

#### 3. Fixed sector omission diagnostic

| Omitted sector (0/2/4) | Fit cells | Source | Observed | Genus | Residual |
| --- | --- | --- | --- | --- | --- |
| 0 | 1055 | photo | 0.5435 [-0.1631, 1.2502] | 0.7044 [-0.0977, 1.5065] | 0.1470 [-0.1985, 0.4924] |
| 0 | 1055 | external | 1.8149 [0.5980, 3.0318] | 1.2986 [0.3357, 2.2615] | 0.0012 [-0.3200, 0.3225] |
| 2 | 388 | photo | 1.1331 [0.1057, 2.1605] | 1.5711 [0.4157, 2.7264] | 0.1679 [-0.0503, 0.3862] |
| 2 | 388 | external | 2.6117 [0.1737, 5.0497] | 2.0175 [0.1283, 3.9066] | 0.1353 [-0.5372, 0.8078] |
| 4 | 775 | photo | -0.0597 [-0.9300, 0.8106] | 0.0151 [-0.8075, 0.8377] | 0.1112 [-0.3899, 0.6123] |
| 4 | 775 | external | 0.9399 [-0.1980, 2.0779] | 0.6180 [-0.3088, 1.5448] | -0.1557 [-0.4970, 0.1856] |

All three omissions pass the structural design gate. When the dominant central sector (2; 732 original cells) is omitted, both sources have positive total and genus intervals (388 fitted cells). When the eastern sector (4) is omitted, total and genus estimates are near zero or uncertain for the photo source, and the botanical intervals span zero. The direction of botanical total/genus slopes remains positive in all three omissions, but precision and magnitudes depend on support. The omitted fits share most cells and catalogue means; no additional null testing or independent-region inference.

#### 4. Common-unit comparison with BHL

BHL and Baseflor SD units differ (0.616145 and 0.396503), so convert the fixed primary slopes and intervals to percentage points per doubling of (1 + annual rainfall in mm), by multiplying by ln(2)/SD. No new statistical tests, no causal interpretation and no formal cross-cohort difference test. The cohorts share the underlying GBIF, photo and environment sources.

| Cohort | Source | Total per doubling | Genus per doubling |
| --- | --- | --- | --- |
| BHL explicit20 | photo | 2.6522 [1.7981, 3.5062] | 2.3067 [1.5880, 3.0253] |
| BHL explicit20 | external | 1.8322 [0.7169, 2.9475] | 1.8771 [0.9094, 2.8448] |
| Baseflor north20 | photo | 0.8878 [-0.3188, 2.0945] | 1.2029 [-0.1775, 2.5834] |
| Baseflor north20 | external | 3.0400 [0.9717, 5.1084] | 2.1605 [0.5238, 3.7973] |

The new result supports a restricted macroecological statement: the positive annual-rainfall association with white-flower species composition is reproducible across BHL and Baseflor botanical colour descriptions, with a substantial genus-composition component. Additional within-genus sorting is not resolved after conditioning on native breadth and affinity. Do not convert this into a universal white-flower rule, a claim that the genus component is causal, or a claim of independently validated perianth colour. The local photo sensitivity limits the broader claim. This strengthens the biological interpretation of the MOIS lineage-composition manuscript, not an additional demonstrated predictive gain.

#### 5. Verification and status

120 slopes (all four colours), 12 null tests and 30 omission coefficients are saved at full log precision. Recalculated 120 additive, colour closure, null-match and Holm checks; maxima 5.773159728050814e-15. Original inputs and qualification ZIP were checked inside the workflow. New [artifact 16455954412](https://github.com/zuizui0223/mois/actions/runs/48649032621/artifacts/16455954412) reported SHA256 cdcb02e753011b15bc25b98e6ba66fa373ff4a21815fef7eb6fbf2f2c3639c5a, 9427 bytes; the new archive itself was not independently downloaded/byte-verified here. Source and output CSV hashes are in the receipt. No original tree recalculation, new source labels, new occurrences, manuscript v0.18 edit or main merge.


### S29.3 | Common-unit figure and numerical reconciliation

| Cohort / label source | Observed | Genus composition | Range/affinity within genus | Strict residual |
| --- | --- | --- | --- | --- |
| BHL / photo | 2.65 [1.80, 3.51] | 2.31 [1.59, 3.03] | 0.51 [0.15, 0.87] | -0.16 [-0.49, 0.17] |
| BHL / botanical text | 1.83 [0.72, 2.95] | 1.88 [0.91, 2.84] | -0.02 [-0.36, 0.32] | -0.03 [-0.23, 0.18] |
| Baseflor / photo | 0.89 [-0.32, 2.09] | 1.20 [-0.18, 2.58] | -0.57 [-1.20, 0.07] | 0.25 [-0.34, 0.84] |
| Baseflor / botanical text | 3.04 [0.97, 5.11] | 2.16 [0.52, 3.80] | 0.88 [0.48, 1.27] | 0.00 [-0.55, 0.55] |

Multiplication by ln(2)/cohort rainfall SD was applied to each beta and both interval endpoints, without refitting. Original BHL and Baseflor SDs are 0.6161450475699105 and 0.3965028423583348. All 16 plotted component estimates and 32 endpoints derive from the two log receipts; maximum additive discrepancy 5.551115123125783e-16. [Source CSV](../figures/mois_moisture_partition_20261211/Fig3_source_data.csv) · [SVG](../figures/mois_moisture_partition_20261211/Fig3_moisture_genus_partition.svg) · [figure regeneration script](../scripts/analysis/mois_v019_moisture_figure_20261211.mjs). The figure has different horizontal scales in its two panels and shows every primary source/cohort; no selective omission of the weak Baseflor photo result.

The November photograph-only adjacent-cell and directional analyses remain separate, [adjacent environmental null](../docs/MOIS_ADJACENT_NATIVE_COLOUR_ENVIRONMENT_NULL_20261125.md), [directional moisture null](../docs/MOIS_DIRECTIONAL_NATIVE_HUE_MOISTURE_NULL_20261126.md), [regional heterogeneity](../docs/MOIS_REGIONAL_DIRECTIONAL_MOISTURE_HETEROGENEITY_20261126.md). On 5,491 primary oriented adjacent edges, observed white slope .139321 vs strict expectation .119340 pp per SD of positive rain contrast, Holm9=1; all nine directional tests fail correction. The earlier unsigned rainfall result is exploratory, and the regional conditional tests do not resolve heterogeneous residual effects. Those edge estimands and exposure SDs are not the cell slope units in the new analysis.

## S30 | Fixed-model sensitivity addenda after v0.18

### S30.1 | Region omission of common-predictor gains

[Executed reanalysis, all 180 comparisons and 720 gain values](../docs/MOIS_V018_SECTOR_DELETION_LEVERAGE_20261210.md). The existing fixed full-catalogue fits are not refitted; omission removes one evaluation sector from aggregation. Both absolute and signed gains versus global are positive in 60/60 combined-model omission conditions, compared with 39/60 for the incremental branch-over-scaled-taxonomy contrast. BHL genus/global yields 48/48 both-positive; Baseflor genus/global yields 2/12 both-positive and 9/12 negative-level/positive-signed. Shared rows and overlapping supports do not constitute independent replicates. All 192 original pooled loss quantities and 120 error identities replayed exactly. The full report includes data rows and source identifiers.

### S30.2 | Conditional environmental information with genus held fixed

[Executed reanalysis of 128 pooled model rows](../docs/MOIS_V018_CONDITIONAL_ENVIRONMENT_ERROR_PARTITION_20261211.md). The original BHL four-block model family does not include the later branch kernel. Conditional Shapley marginal gains average six environmental addition orders while retaining genus and use original fixed losses. Modern climate plus vegetation improves total, mean-bias and centered MSE in 6/8 cohort/source conditions; strict text is negative in both thresholds. All environment improves 2/8 (inclusive photo). Historical attribution is negative across all eight conditional total/mean-bias/centered cases. These are not causal effects or fractional explained variance. The 288 attribution rows, 96 marginal contexts and reproduction code are in the linked record.

## S31 | v0.19 evidence crosswalk and legacy detailed material

The previous main and supporting versions are immutable archival evidence: [v0.18 main](MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v018_20261210.md) · [v0.18 SI](MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v018_20261210.md). All preceding technical sections, figures, table definitions, effect sizes, negative results and data statements remain accessible there. The updated main does not imply that every original figure binary has been recovered. S1–S28 retain historical figure captions, numbering, technical statements and archive gates; their historical references are not new v0.19 numbering. The updated Figure 3 is a new SVG, and former main Figures 3–4 are legacy supporting exhibits (original archive identifiers in S13). The following links preserve full details behind the condensed main.

| v0.19 topic | Prior v0.18 material retained | Numerical evidence |
| --- | --- | --- |
| 2.1, 3.1 | 2.1–2.3, 3.1–3.2; original Figures 1–2 and Table 1 | S1, S3–S4, S13, S27 |
| 2.3, 3.1, 3.4 | 2.6, 3.5; original Table 2 and Figure S13 | S15–S16 |
| 2.4, 3.2–3.3 | New rainfall partition and BHL-disjoint Baseflor replication | S29, Fig. 3 and Table 2 |
| 2.5, 3.4 | 2.4–2.5, 3.3–3.4; legacy Figures 3–4 | S2, S5, S7–S10, S27 |
| 2.5, 3.5 | 2.7–2.12, 3.6–3.11; original Tables 3–5 | S17–S22, S24–S28, S30 |

No old manuscript/receipt is overwritten. New scientific claims are bounded by the source label and geographic support. Remaining submission gates: independently byte-verify the new rainfall output ZIPs and full BHL non-white rows; recover and inventory the original figure/source archives, secure permanent reviewer-accessible deposits, verify licence and attribution (including original photo and occurrence sources), finish the bibliographic/full-text comparison, and obtain coauthor approval. The provisional journal and its current formatting requirements are not independently rechecked in this integration.

## S32 | v0.20 submission evidence audit

### S32.1 | Completed rainfall output verification

The independent successful [audit workflow 48668129185](https://github.com/zuizui0223/mois/actions/runs/48668129185) verified both original result ZIPs, CRCs, receipts and six CSV digests, then compared the original CSV values with the preserved successful-run receipts. The results supersede the historical unverified-output statements in S29 and S31 only for these two rainfall archives. All 480 BHL and 120 Baseflor coefficient rows are now stored in [byte-identical CSV files](../results/mois_rainfall_partition_verified_20261211/), with both original member SHA256 verified after reconstructing the exact CSV strings from audit logs. No source label, membership or fit was changed. The 60 null-test records and 30 Baseflor omission coefficient records remain in the original log receipts. The verified audit ZIP is still subject to retention; the committed tables are not an anonymous public archive.

| Cohort | Slopes | Null tests | Logged numeric checks | Closure checks | Maximum closure error | Figure checks |
|---|---:|---:|---:|---:|---:|---:|
| bhl | 480 | 48 | 1512 | 312 | 1.4099832412739488e-14 | 48 |
| baseflor | 120 | 12 | 1428 | 78 | 5.551115123125783e-15 | 48 |

[Verification receipt](../results/mois_rainfall_partition_verified_20261211/verification_receipt.json). Logged numeric values matched exactly. Figure 3 reconciliation maximum error 4.440892098500626e-16. Source CSV values preserve original full precision and include all 360 previously uninspected BHL nonwhite slopes. Their preservation is not an additional colour-specific hypothesis test; the original white and joint four-class tests remain primary.

### S32.2 | Main-figure correspondence

The historical v0.10 review package named in S13 was not recovered in the current environment. Rather than invent its unavailable graphical details, two new descriptive figures were regenerated from the already archived rounded point-summary tables in S3 and S4.1. Figure 1 shows five all-pair full9 species/colour TV values and full9/fixed7 observed/strict Q ratios. Figure 2 shows four archived support/palette rows and observed/global/genus/strict absolute Q growth and B shares. Source data contain the original table precision, not recovered raw draws; no confidence bands or common-anchor TV curves are fabricated. The full historical captions and uncertainty results remain available in S3–S4 and S13. Figure 3 remains the verified primary common-unit rainfall coefficient plot. No change to any ecological estimand.

- [Figure 1 SVG](../figures/mois_v020_turnover_20261211/Fig1_turnover.svg) and [turnover CSV](../figures/mois_v020_turnover_20261211/Fig1_source_data.csv).
- [Figure 2 SVG](../figures/mois_v020_turnover_20261211/Fig2_taxonomic_null_context.svg) and [growth CSV](../figures/mois_v020_turnover_20261211/Fig2_source_data.csv).
- [Regeneration script](../scripts/analysis/mois_v020_turnover_figures_20261211.mjs), [source JSON](../figures/mois_v020_turnover_20261211/source_data.json), [Figure 3 source CSV](../figures/mois_moisture_partition_20261211/Fig3_source_data.csv).

### S32.3 | Literature positioning and claim limits (11 December 2026)

| Closest reference | Checked source | Overlap and retained contribution |
|---|---|---|
| Wang et al. (2022), doi:10.1093/jpe/rtab083 | [Publisher article text](https://academic.oup.com/jpe/article/15/1/196/6334760) | Prior geographic flower-colour/climate analysis of 7,673 Chinese woody species, humid white-colour association, within-genus frequency variation and weak phylogenetic signal. MOIS does not claim discovery of the gradient or taxonomic association. Its specific result is the additive signed slope allocation on matched memberships and the botanical-label replication. |
| Delmas et al. (2020), doi:10.1111/geb.13065 | [Publisher abstract](https://onlinelibrary.wiley.com/doi/10.1111/geb.13065) | Prior woody rainforest flower/fruit trait geography, growth form and biogeographic origin. Broad white predominance and historical constraints are not novel. |
| Zhang et al. (2026), doi:10.1038/s41477-026-02358-w | [Publisher abstract and extended data descriptions](https://www.nature.com/articles/s41477-026-02358-w) | Prior global environmental/phylogenetic structure of taxonomic trait proportions. No claim that MOIS invents global trait geography or phylogenetic partitioning. |
| Boyko et al. (2026), doi:10.64898/2026.10.26.762001 | [Indexed preprint abstract](https://labs.sciety.org/articles/by?article_doi=10.64898%2F2026.10.26.762001) | Prior/parallel computer-vision global flower-colour geography, about 64,000 species, climate and pollination associations. Full-text/DOI retrieval did not succeed in this audit. No assertion that the preprint lacks the same decomposition or that MOIS has priority. |
| Kitagawa (1955); Lepš et al. (2011); Siefert et al. (2013) | Earlier source-pinned comparison in [literature record](../docs/MOIS_LITERATURE_POSITIONING_20261204.md) | Partition identities, conditional community trait turnover and environmental trait decompositions have precedent. Within-genus interspecific deviations are not ITV. |

The fixed genus component uses full-cohort empirical means. Its large slope is not evidence from withheld labels, and the strict residual has restricted exchangeability. Predictive transfer is separate complementary evidence. The selected populations, shared GBIF geography, source-label disagreements, uncertain northern photo slopes, and absence of phenotype ground truth preclude a global or causal selection claim. No systematic priority search or full-text exhaustive review is claimed.

### S32.4 | Submission readiness and remaining gates

The [GEB author guidelines](https://onlinelibrary.wiley.com/page/journal/14668238/homepage/forauthors.html) indexed official text confirms double-anonymous review and stable archived data/code access, explicitly not satisfied by GitHub alone. Direct full-guideline retrieval was unavailable in this audit, so exact word limits and file-format requirements must be checked again before submission. The current three main figures and three main tables have source-linked files or data; SVGs are working vector assets, not yet final publisher-format exports. Unrecovered legacy supplementary figure binaries remain a separate inventory task. This draft still contains identifying repository links and cannot be submitted unchanged. Permanent deposit with anonymized reviewer access, full image-to-label provenance, source-product/rights checks, final references and author approval remain HOLD. No new ecological analysis was needed to complete this audit.


<a id="s33"></a>

## S33 | Does the rainfall association depend on photographic white assignments?

### S33.1 | What the catalogue records

The [upstream aggregation code](https://github.com/zuizui0223/mois/blob/8c2b93c2fff89eba4e37ca81863f10c77d2183a1/scripts/analysis/mois_species_first_palette9.py) averages nine-component image vectors within source taxon and observation ID after technical screening. At the default settings an observation votes if its leading component reaches 0.60 and exceeds the runner-up by at least 0.20. The most frequent vote supplies the label, with alphabetical tie-breaking. When no known observation votes, the fallback includes classified entries indexed by photo ID. Consensus requires at least three known observations, all classifiable and unanimous. A second colour observed at least twice qualifies as sampled multicolour. Mean component scores include ambiguous entries.

The [transfer audit](../docs/MOIS_PHOTO_LABEL_AUDIT_20261218.md) found identical representative categories and status fields for all 37,104 keys across the original coverage and analysis tables. The code documents default rules. Historical runtime settings, detection quality and petal identity were not independently established by the table comparison.

**Table S33.1.** Counts on native-recorded matched keys after mapping to four broad colours. Agreement includes any exact four-class match. The two directional columns count disagreements about white. Other disagreements involve two nonwhite categories. Consensus rows are subsets.

| Source | Keys | Agreement | Both white | Photo alone white | Description alone white | Other disagreements |
|---|---:|---:|---:|---:|---:|---:|
| BHL explicit perianth | 1,129 | 700 | 352 | 327 | 31 | 71 |
| BHL consensus | 92 | 72 | 47 | 17 | 1 | 2 |
| Northern Baseflor | 686 | 455 | 193 | 205 | 8 | 18 |
| Baseflor consensus | 68 | 53 | 26 | 14 | 1 | 0 |

On identical four-class support, switching from the modal vote to the largest mean component changed matching counts from 700 to 697 of 1,127 BHL keys and from 454 to 465 of 685 Baseflor keys. Two BHL and one Baseflor keys lacked a mapped mean. We retained the original labels. The audit cannot distinguish image segmentation, variation within taxa or differences in the organs and colour terms recorded by descriptions.

### S33.2 | Paired analysis

For each cell let B denote the percentage of matched keys white in both sources, P the percentage white only in photographs and T the percentage white only in descriptions. Each percentage uses **all** matched keys in that cell. The two source outcomes are B + P and B + T. We regressed B and P − T separately on the original design matrices (S29). Linearity gives the same paired difference as subtracting source slopes. Direct regression retains covariance between labels within cells. The intersection B does not restrict the denominator to agreeing keys.

We used two-sided cluster t tests with the number of sector-specific 1,000-km clusters minus one degree of freedom. We also compared the paired difference against 999 synchronous reallocations within genus, range breadth and regional affinity strata, centring on the analytical conditional expectation. The permutation test asks whether discordant labels show additional spatial sorting along the rainfall gradient. We applied Holm adjustment separately across 15 designs for each of the three questions. The shared-white test family was added after examining point estimates. All S33 tests are exploratory. The designs share keys and cells.

**Table S33.2.** Percentage points per cohort-specific SD of log(1 + annual rainfall in mm). Brackets give nominal 95% cluster intervals. Adjusted probabilities refer to B, the paired difference D = P − T, and its conditional residual, respectively. The suffix 20 or 50 sets the minimum matched richness. The first two cohort families use BHL. Within-block designs use sector-specific fixed effects at the stated distance in km.

| Cohort | Design | Cells | B [95% CI] | B adj. p | P | T | D [95% CI] | D adj. p | Residual adj. p |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth_20 | within500 | 2903 | 1.010 [0.160, 1.860] | 0.0404 | 1.348 | 0.619 | 0.729 [-0.341, 1.799] | 1.0000 | 1.000 |
| explicit_perianth_20 | within1000 | 2966 | 0.761 [-0.033, 1.556] | 0.0601 | 1.928 | 0.559 | 1.369 [0.462, 2.276] | 0.0334 | 1.000 |
| explicit_perianth_20 | pooled | 2987 | 1.611 [0.680, 2.542] | 0.0047 | 3.806 | 0.802 | 3.004 [1.872, 4.136] | <0.0001 | 1.000 |
| explicit_perianth_50 | within500 | 988 | 1.085 [0.327, 1.842] | 0.0170 | 0.432 | 0.319 | 0.112 [-0.800, 1.025] | 1.0000 | 1.000 |
| explicit_perianth_50 | within1000 | 1032 | 1.050 [0.369, 1.731] | 0.0120 | 0.693 | 0.169 | 0.523 [-0.466, 1.513] | 1.0000 | 1.000 |
| explicit_perianth_50 | pooled | 1044 | 1.898 [1.182, 2.614] | <0.0001 | 2.329 | 0.375 | 1.953 [0.882, 3.025] | 0.0059 | 0.735 |
| include_generic_flower_20 | within500 | 3625 | 1.545 [0.845, 2.245] | 0.0002 | 0.927 | 0.456 | 0.470 [-0.290, 1.231] | 1.0000 | 1.000 |
| include_generic_flower_20 | within1000 | 3690 | 1.646 [1.066, 2.226] | <0.0001 | 1.101 | 0.408 | 0.693 [-0.171, 1.558] | 0.9234 | 1.000 |
| include_generic_flower_20 | pooled | 3707 | 3.470 [2.576, 4.364] | <0.0001 | 2.172 | 0.722 | 1.450 [0.787, 2.114] | 0.0004 | 1.000 |
| include_generic_flower_50 | within500 | 1650 | 1.165 [0.525, 1.804] | 0.0033 | 0.722 | 0.371 | 0.351 [-0.572, 1.275] | 1.0000 | 1.000 |
| include_generic_flower_50 | within1000 | 1708 | 1.123 [0.574, 1.671] | 0.0008 | 0.966 | 0.221 | 0.744 [-0.193, 1.682] | 0.9234 | 1.000 |
| include_generic_flower_50 | pooled | 1724 | 3.283 [2.411, 4.155] | <0.0001 | 1.566 | 0.404 | 1.162 [0.552, 1.773] | 0.0033 | 1.000 |
| baseflor_north_20 | within500 | 1109 | 1.789 [0.709, 2.870] | 0.0081 | -1.282 | -0.050 | -1.231 [-2.304, -0.159] | 0.2273 | 1.000 |
| baseflor_north_20 | within1000 | 1139 | 1.752 [1.007, 2.498] | 0.0002 | -1.760 | -0.032 | -1.727 [-2.795, -0.659] | 0.0219 | 1.000 |
| baseflor_north_20 | pooled | 1147 | 2.633 [2.044, 3.222] | <0.0001 | -0.197 | -0.342 | 0.145 [-1.156, 1.446] | 1.0000 | 1.000 |

All 15 shared-white estimates were positive. Fourteen passed the separate Holm correction. The exception was explicit perianth BHL at 1,000 km with at least 20 keys per cell. None of the five 500-km contrasts passed correction. Four pooled BHL contrasts and two oppositely signed 1,000-km contrasts passed. No residual contrast passed. Sparse exchangeability limits power. These patterns do not establish source equivalence, shared accuracy or a geographic cause for the difference between cohorts.

### S33.3 | Reproduction

The [grid workflow](https://github.com/zuizui0223/mois/actions/runs/50253513821) generated cell summaries. The [offline script](../scripts/analysis/mois_shared_white_20261218.py) used the [restored archives](../docs/MOIS_WHITE_RAINFALL_CONTRAST_20261218.md), the two archived slope CSVs and [paired estimates](../results/white_contrast_20261218.csv). It checked 30 source slopes, standard errors and interval limits to absolute tolerance 10⁻⁹ and reproduced all paired results before writing the [extended table](../results/white_shared_20261218.csv). Permanent archiving remains outstanding.


<a id="s34"></a>

## S34 | Single and multiple colour records

All analyses here are exploratory. They follow inspection of label disagreements and use the environmental predictors, covariate scaling, sector fixed effects and cluster intervals in S29. The hypotheses concern records at the taxon level. We cannot assign co-occurrence of colours to individual flowers or separate variation among individuals, descriptions and images.

### S34.1 | Photographic support

We retained the S33 denominator. Among keys white in both sources, we separated (i) sampled multicolour or multicolour candidate, (ii) provisional or consensus single with mean white component below 0.80 and (iii) those same single statuses with mean white component ≥0.80. The mean is a photographic component score, not a measured fraction of petal area or a measure of paleness. The 0.80 threshold follows the descriptive audit and has no validated biological interpretation.

| Primary 500-km cohort | Multiple records | Single below 0.80 | Single ≥0.80 | All shared |
|---|---:|---:|---:|---:|
| BHL explicit, 20 | 190 / +0.604 | 54 / +0.403 | 108 / +0.002 | 352 / +1.010 |
| Northern Baseflor, 20 | 120 / +1.926 | 23 / −0.105 | 50 / −0.032 | 193 / +1.789 |

Entries give cohort key count and slope in percentage points per SD of log(1 + annual rainfall). Components close before rounding. The ≥0.80 intervals were [−0.561, 0.565] and [−0.391, 0.327]. Both primary intervals included zero at all four cutoffs (0.60, 0.70, 0.80, 0.90). Across all 15 designs, respectively 5, 5, 5 and 8 slopes passed Holm correction over 60 tests. The original shared gradient was therefore sensitive to photographic support, particularly in the primary local comparisons. Removing keys of Collinsia and Stachys from the shared numerator left the shared slopes unchanged. Restriction selects taxa and reduces counts. It does not isolate measurement error.

### S34.2 | Botanical wording and broader eligibility

Requiring only the literal token “white” in eligible BHL fields retained 369 of the original 383 botanical white keys. The remaining 14 had at least one of “whitish”, “cream”, “creamy” or “ivory”. The 500-km slopes for the two groups were +1.561 [0.568, 2.555] and +0.067 [−0.061, 0.196], respectively. The original French Baseflor white mapping uses “blanc”.

We then restored 845 BHL keys with fully parsed petal or corolla records spanning several broad colour classes. All 1,974 keys met the other source, photo mapping and native membership requirements. Of these, 383 had only the white class (W), 602 had white and at least one other class (M), and 989 lacked white. W includes qualified white terms. For each cell we computed percentages W and M using all matched keys, their sum and difference, and 100 × W/(W + M). Every fitted cell contained at least one W or M key. We re-evaluated cell eligibility, log richness and scaling on this expanded frame. Direct contrasts retain covariance between components.

At the 20-key threshold within 500 km, W increased (+0.905 [0.259, 1.552]), M decreased (−0.731 [−1.384, −0.079]), and their sum was +0.174 [−0.656, 1.005]. The W − M contrast was +1.637 [0.637, 2.636]. Across all six designs the sum had adjusted p = 1 and the difference had adjusted p ≤ 0.0015. Requiring literal white alone retained a positive slope in all six (maximum adjusted p = 0.0213).

**Table S34.2.** White alone as a share of all keys mentioning white. Slopes and nominal cluster intervals are in percentage points per expanded-cohort SD of log rainfall.

| Minimum keys | Design | Cells | Estimate / lower / upper | Holm p |
|---|---|---:|---:|---:|
| 20 | within500 | 4131 | 1.401 / 0.497 / 2.304 | 0.00257 |
| 20 | within1000 | 4195 | 1.522 / 0.664 / 2.381 | 0.00212 |
| 20 | pooled | 4211 | 2.799 / 1.575 / 4.023 | 0.0000560 |
| 50 | within500 | 2179 | 1.455 / 0.646 / 2.265 | 0.00212 |
| 50 | within1000 | 2238 | 1.522 / 0.672 / 2.371 | 0.00212 |
| 50 | pooled | 2258 | 2.698 / 1.593 / 3.804 | 0.0000210 |

The conditional share was examined after seeing opposite component slopes. We adjusted within each outcome across its designs, separately for the expanded cohort and original matched cohorts. No adjustment spans all exploratory outcomes. BHL coverage, description detail and taxonomic composition could influence these contrasts. Independent botanical replication of the expanded comparison remains open.

[Grid generation](../scripts/analysis/mois_white_support_20261218.py) · [Run](https://github.com/zuizui0223/mois/actions/runs/50254954006) · [Offline models](../scripts/analysis/mois_white_support_fit_20261218.py) · [Full estimates](../results/white_support_results_20261218.csv). The white-support.zip SHA-256 was f8f8d793b234b7d5c037829ddd3d40b5689e9c85a7a5c2c5724bf48126cb25e7. The fit checked the 30 archived source slopes and their intervals. The multi-class extension applies to BHL only.
