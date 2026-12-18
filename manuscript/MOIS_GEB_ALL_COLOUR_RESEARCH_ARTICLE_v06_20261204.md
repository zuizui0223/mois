# Taxonomic turnover structures floral-colour change across spatial scales

**MOIS Research Article v0.6 | 4 December 2026 | Provisional target: Global Ecology and Biogeography**

Integrated revision of v0.5, including the alternative buffered spatial validation and between-/within-genus decomposition. Species denotes a frozen source species key; colour denotes an operational photographic category. Retrospective analysis on existing MOIS data, not a preregistered or externally replicated test. All nine categories are primary; white-specific analyses are supplementary. Not submitted.

## Abstract

**Aim:** We tested how spatial turnover of species translates into floral-colour turnover through shared membership and taxonomic composition, distinguishing prediction of mean composition from realized variability.

**Location:** Worldwide terrestrial plant records in 100-km equal-area cells.

**Time period:** Historical occurrences in the 1 November 2026 GBIF snapshot and contemporary and Last Glacial Maximum environmental summaries.

**Major taxa studied:** 34,781 native-recorded plant species keys with nine photographic colour labels.

**Methods:** Across 22,381 grid pairs at projected lags of 100–2,000 km, we derived membership-conditioned colour expectations and decomposed squared colour contrasts into between-genus, within-genus and cross terms. Geographic transfer was evaluated using six original sectors and 48 alternative tiles with 500- or 1,000-km training guards.

**Results:** Colour total variation was 9.2–10.2% of species total variation. The between-genus squared component accounted arithmetically for 82.9% of growth in mean squared colour contrast from 100 to 2,000 km (88.0% excluding white and bronze). In 48 buffered tiles, full models reduced colour-composition error by 41.8–44.9%. The additional predictive gain over genus alone increased with lag, mostly in the between-genus error component. Shared-species categorical expectations reproduced approximately 95% of observed squared contrast at 100 km but 70% at 1,000 km. Excess contrast beyond observed-count conditional expectations was sensitive to geographic support.

**Main conclusions:** Shared species and taxonomic composition jointly structure spatial colour contrasts. Broad-scale signed differences are more predictable from taxonomic–environmental information than adjacent differences, while shared membership accounts for much local contrast magnitude. These results do not identify causal selection or functional equivalence.

**Keywords:** categorical traits; species turnover; taxonomic composition; flower colour; trait biogeography; geographic transfer; shared membership.

## 1 | Introduction

Flower colour is a conspicuous component of plant reproductive diversity, relevant to visual interactions with animals and the optical and physiological properties of floral organs. Geographic variation in flower colour has been associated with biotic and abiotic conditions (Dalrymple et al., 2020; Koski & Galloway, 2020). Continental studies have related woody-flora colour composition to evolutionary history and contemporary climate (Wang et al., 2022), and recent global work has examined abiotic correlates of flower and fruit colours (Dellinger et al., 2026). A recent preprint reports computer-vision-derived colour characterization across approximately 64,000 species and a richness-standardized latitudinal evenness gradient (Boyko et al., 2026; indexed abstract). Rather than proposing the novelty of a global colour map or the largest catalogue, we ask how geographic species turnover translates into turnover of the traits those species represent.

A regional trait composition is an aggregation over the species present. Two regions can differ substantially in species identity yet contain similar proportions of traits if losses and gains of species with the same trait cancel. Conversely, different geographic representation of taxonomic groups can create systematic trait contrasts without requiring an alteration of traits within individual species. Because recorded distributions and sampling determine which species enter this aggregation, incidence and occurrence-record weights are not equivalent (Di Cecco et al., 2021). This distinction is important for all categorical traits; visible flower colour provides a globally distributed, ecologically relevant example.

Two complementary questions arise. The first is how much observed trait heterogeneity follows from membership geometry alone, and how the expected heterogeneity changes when the observed distribution of labels among taxonomic and geographic groups is retained. A global fixed-count null provides a simple membership-dependent expectation; a more restricted null introduces systematic differences among groups. These conditional expectations are not causal allocations: actual ranges and observed trait counts may themselves contain the outcomes of ecological or historical processes.

Taxonomic structure supplies a further distinction. A change in colour composition may accompany a change in the relative representation of genera or a change in the relative composition of colours among species within the same genera. These changes need not be independent, so their cross term must be retained. We use a symmetric decomposition to examine which component grows with spatial lag and which component contributes to the improvement in transferred predictions.

The second question is which geographic contrasts can be predicted using traits of species outside the target region. If related taxa share colour tendencies, geographically external congeners should help reconstruct composition. Environmental predictors may provide additional information, especially across broad gradients. However, a mean categorical probability is not a realized label. Averaging probabilities over assemblages smooths differences; drawing a label independently at each site would instead create artificial differences for species shared across sites. We therefore distinguish predicting a signed change for a particular pair, and reconstructing the distribution of change magnitudes on known species memberships.

Here we investigate (1) the contraction of species turnover into all-colour turnover and its variation across projected spatial lags; (2) departures from expectations given known memberships, finite label counts and taxonomic–geographic stratification; and (3) the between-genus, within-genus and cross components of observed colour contrasts; and (4) scale-dependent prediction of signed changes and realized variability under both the original sector holdouts and alternative geographically guarded tiles. We use existing photographic labels and native-recorded plant distributions. Sensitivities excluding white and bronze examine whether the findings depend on dominant or potentially ambiguous categories. We do not measure pollinator perception, floral abundance or fitness.

## 2 | Materials and methods

### 2.1 | Photographic catalogue and native-recorded assemblages

We used the frozen MOIS catalogue containing 37,104 accepted COLXR/GBIF source keys, each with a representative photo9 category: white, yellow, orange, red, pink, magenta, purple, blue or bronze. The underlying source workflow used flower-like regions detected and segmented from original images (YOLO11/EfficientSAM ROI-v4) and visible-image colour composition. The catalogue includes provisional single-colour, multicolour candidate, sampled multicolour and sampling-consensus-single status classes (22,001, 7,607, 4,810 and 2,686 keys, respectively). A representative category is not a demonstrated species-wide fixed phenotype, a petal reflectance spectrum or a local colour measured at every occurrence. We retain this operational outcome rather than assuming botanical truth.

We joined the catalogue to the existing 1 November 2026 GBIF occurrence snapshot (source receipt and citation in Supporting Information). The source filters required matching accepted species key and binomial, Plantae, presence, valid coordinates, absence of four severe GBIF geospatial flags, and coordinate uncertainty no greater than 50 km if known. There were 396,142,825 retained records, 36,758 keys with usable occurrences and 5,493,931 distinct key-by-cell incidences across the global source frame. We used 100 × 100 km cells in EPSG:6933. A unique exact-name WCVP crosswalk and the frozen TDWG level-3 regional assignment supplied native-status eligibility. We retained the existing strict-native subset, defined by the original geographic assignment and native regional status, not the wildness of individual plants. The original species-key unit was preserved. WCVP supplies status rather than redefining the taxonomic unit: in the native cohort, 468 incidences are excess relative to collapsing multiple source keys to WCVP accepted identities; 242 overlapping taxon-cell groups contain conflicting hue labels. Automatic collapse would require a new phenotype decision.

The strict-native cohort contains 34,781 keys, 2,271,852 distinct incidences, 9,195 nonempty cells and 179,284,871 associated records. The main cell-level evaluation uses the 5,389 cells with at least 100 recorded keys, preserving the original geographic support. This is a documented subset of the flora, not a census; missing keys, colours or incidences are not absences of plants or flowers. The alternative archived native reconstruction reproduces every signed cell-by-colour count and the previous native incidence-file digest; the original polygon overlay has not been independently rerun for this synthesis.

### 2.2 | The aggregation map and recorded trait representation

For cell i containing n_i recorded species keys, let a_i be a vector indexed by the complete catalogue, with weight 1/n_i for each recorded member and zero otherwise. Let L be the K-by-S one-hot category matrix (K=9 in the main analysis). The recorded colour composition is L a_i. We compare global species-equal, incidence-equal and record-equal category frequencies, which weight the same labels by different quantities. These frequencies are not abundance. Shannon entropy and equal-cell generalized Jensen–Shannon geographic divergence, partitioned within and among six coordinate sectors, are reported as descriptive diversity diagnostics (previous v0.4 methods and Figure S1).

For two cells, write d=a_i-a_j, m for their number of shared keys and TV(x,y)=sum|x-y|/2. With equal membership weights,

TV(a_i,a_j)=1-m/max(n_i,n_j).

The deterministic trait map contracts total variation by the triangle inequality:

TV(L a_i,L a_j) <= TV(a_i,a_j).

An exact cancellation identity makes the contraction interpretable. For category k define P_k=sum max(d_s,0) and M_k=sum max(-d_s,0), over keys with label k. The difference between species and colour TV is sum_k min(P_k,M_k). Opposing changes within a label cancel, regardless of mechanism. We report the ratio of summed colour TV to summed species TV across pairs, not the mean of pairwise ratios. The mathematical inequality holds for any categorical partition and is not a biological discovery on its own.

### 2.3 | Membership-conditioned expectation of squared contrast

Define the membership contrast T=||d||² and squared colour contrast Q=||Ld||². The former is exactly 1/n_i+1/n_j-2m/(n_i n_j). For global random exchange of observed labels, let N be the number of keys and p their category frequency vector. The finite-population expectation is

E_global(Q)=T * N/(N-1) * (1-||p||²).

This follows from covariance between distinct sampled labels when their total counts are fixed. To incorporate systematic differences among groups, partition the catalogue into strata g with N_g members, observed colour probabilities p_g, D_g=sum d_s over the stratum, and v_g=1-||p_g||². Under independent fixed-count permutations within strata,

E_strict(Q)=||sum_g D_g p_g||²
 + sum_{g:N_g>1} [v_g*N_g/(N_g-1)] * [sum_{s in g} d_s²-D_g²/N_g].

The first term is the squared contrast of expected compositions; the second accounts for categorical uncertainty and fixed-count covariance. Singleton strata have zero variance. We compare global exchangeability, genus exchangeability, and exchangeability within genus × recorded native footprint band (1, 2–5, 6–20, 21–100, 101+ cells) × geographic affinity (at least 65% of incidences in one of six sectors, otherwise mixed). These progressively constrained expectations use observed hue counts, including the target pool. They are not held-out predictions or models of trait evolution.

We evaluated all horizontal and vertical positive-direction pairs within the same coordinate sector at 100, 200, 500, 1,000 and 2,000 km projected grid lags. These are not geodesic-distance bins. The six sectors divide Americas, western Africa/Eurasia and eastern Asia/Oceania into northern and southern parts; they are not formal biogeographic realms. The analysis includes 22,381 pairs from 5,389 cells, with repeated cells and species. A common-support sensitivity retains the 366 starting-cell/direction combinations with valid same-sector endpoints at every lag. The endpoint changes, but starting location and direction remain fixed. This support is uneven across sectors (one sector has only two combinations).

The primary endpoint is sum Q/sum T for each lag; it normalizes by exact shared-membership geometry and is not a bounded diversity index. We also report the ratio of observed to expected summed Q. The main family consists of five lag-specific departures from the strict expectation, with 999 synchronized whole-key permutations shared across all lags and sectors per palette, using maximum standardized absolute deviation (maxT5). We repeat with sectors equally weighted. The fixed seven-colour sensitivity removes observed white and bronze keys before defining membership; 11,811 keys remain, and the same cells and edges are retained (minimum 11 retained keys per cell). Both palettes use 999 permutations, hence 1,998 total. This fixed-palette null is distinct from restricted held-out predictions below.

For each palette and support, we further decompose the observed change in pair-mean Q from 100 to 2,000 km using the exact identity

delta Q = delta E_global + delta(E_strict-E_global) + delta(Q-E_strict).

The first term is the change in global-count expectation on known memberships; the second is the additional change in expected contrast under stratification; the third is a residual. These are arithmetic components, not causal shares of environmental or evolutionary effects. As an exploratory check, we used the existing synchronized draws to test the corresponding change in residual Q/T between endpoints (not a fitted distance slope), with Holm8 across the two palettes, supports and weightings. The endpoints had already been inspected; these are not independent confirmatory tests.

### 2.4 | Taxonomic components of colour contrasts

Let a_g and b_g denote genus masses at the two endpoints, and p_g and q_g their local within-genus colour composition vectors. The symmetric midpoint allocation is

B = sum_g (a_g-b_g)(p_g+q_g)/2,
W = sum_g (a_g+b_g)(p_g-q_g)/2.

If a genus is absent from one endpoint, assign both local composition vectors the composition at its occupied endpoint, so W for that genus is zero. The signed contrast is exactly B+W, giving Q = ||B||² + ||W||² + 2 B·W. The cross term may be negative. B is a genus-mass contrast weighted by the mean local composition of each genus; it is not a contrast using immutable ancestral or genus-wide colours. The midpoint allocation is symmetric but is a choice of arithmetic decomposition, not an orthogonal variance partition or a causal separation of selection. The known membership weights make both B and W linear functions of species labels. We evaluated exact global/genus/strict finite-count expectations for their squared norms, deriving the expected cross term by subtraction from the total. No new permutations or component-specific significance tests were introduced. Both full9 and fixed7 retain the same pair sets and common-anchor sensitivity.

### 2.5 | Geographic transfer of conditional means

In each of six folds, all keys recorded in the target sector were excluded from training, even if present elsewhere. Unique training keys received one vote. Baseline probabilities are pooled training hue counts with a half-count per category; genus probabilities combine training congeneric counts with five pseudo-observations distributed according to the baseline, reverting to the baseline if no congeners are available. Held-out keys contribute 44,382 species-sector rows (not independent species).

We retain the original ridge multinomial models with four blocks: genus, modern temperature and log precipitation, vegetation (NPP, NDVI and log woody biomass), and LGM-to-present temperature and precipitation changes. Known native-range mean covariates use the fixed 12,295 complete environmental cells; missing standardized values are zero. Scaling and fitting use training keys only, and genus priors for training exclude the focal key. Ridge penalty is 0.01. Sixteen predictor combinations per fold include 84 fits and 12 offset-only cases. The four-block Shapley allocation averages marginal gains over all 24 addition orders (Supporting Information); it is not a causal variance partition.

Cell predictions average nine-category probability vectors over the known recorded membership. Species log loss and cell MSE (mean over nine squared proportion errors) evaluate label and composition prediction. Restricted predictions independently reclose observed and predicted vectors after dropping categories, using the original nine-colour probabilities without selecting prediction keys by observed target colours. No models are refitted for restricted palettes. We evaluate plug-in Shannon entropy, within-sector centered entropy (evaluation only), and the signed difference between predicted versus observed composition for each pair at all five lags. Relative signed-contrast gain compares squared-error loss with zero predicted contrast, the within-sector global-prior baseline. These are prediction of traits conditional on known memberships, not prediction of novel occurrence assemblages. Previously inspected folds are reused. The earlier cell and adjacent diagnostics used 10,000 spatial-block resamples of fixed predictions, not refits or new-region uncertainty; distance-specific contrasts are descriptive.

### 2.6 | Alternative buffered spatial validation and prediction-error components

We repeated the transfer using nonoverlapping 20 × 20-cell tiles with at least 30 evaluation cells, yielding 48 tiles and 4,983 of the original 5,389 cells. Geometry and richness, not performance, define eligibility. In each fold all source keys recorded within the tile and its square five- or ten-cell guard (500 or 1,000 projected km) were excluded from training, including records below the evaluation-richness threshold. We also excluded other keys matching a uniquely identified WCVP accepted taxon represented in the guarded area. Longitude indices wrap across the map. There are 102,180 target key-tile rows per guard; target ranges remain known, and keys may recur across tiles. The guards are projected-coordinate distances, not minimum geodesic separations.

The same global, genus, genus-plus-modern-environment and full models were evaluated, yielding 192 new ridge fits, with the original regularization, smoothing and training-only scaling. Signed contrasts were evaluated at 100, 200, 500 and 1,000 km for pairs within both a tile and an original sector (6,259, 5,013, 3,275 and 1,697 pairs). The common-tile endpoint comparison uses 47 tiles, with 6,211 and 1,697 pairs at the two endpoints. It matches tiles, not individual origins and directions. Conditional percentile ranges use 10,000 tile resamples of fixed losses and do not account fully for overlapping ranges, shared training information or refitting uncertainty.

To recover species probabilities for taxonomic error decomposition, we replayed the 96 full fits and reconstructed genus/global offsets. Write the signed contrast error as e_B+e_W, where e_B=B_obs-B_pred and e_W=W_obs-W_pred. Squared error is the sum of squared between- and within-genus error terms and their cross term, divided by the number of labels K. Additional full-over-genus gain for each component is its error reduction expressed in percentage points of the zero-contrast loss. Full9 uses identical observed and predicted genus masses. Conditional7 recloses the observed and predicted retained probabilities separately; predicted genus masses can therefore differ, so its B term additionally reflects predicted palette retention. Observed labels are not used to select prediction keys. This design is a retrospective alternative split of the same dataset, not independent external validation.

### 2.7 | Realized variation on shared species memberships

We retain the reproducible adjacent-scale realization analysis from v0.4. Six existing full-model specifications were refitted solely to recover the archived species probabilities (maximum absolute replay discrepancy 9.975e-17), with no tuning. Each of the global, genus and full predictions was realized 499 times per fold (8,982 model-fold draws, seed 20261203). Within each fold one categorical label was sampled per species key and used across all its cells. Realizations in different folds need not assign the same label to keys held out in multiple folds. Pooled quantiles are conditional simulation quantiles, not globally coherent joint maps or confidence intervals. A separate 499-draw globally synchronized strict observed-count permutation provides a conditional comparison.

For independent categorical vectors Z_s with probabilities p_s, E(Z_s)=p_s and trace Cov(Z_s)=1-||p_s||². Thus

E(||sum_s d_s Z_s||²)=||sum_s d_s p_s||²+sum_s d_s²(1-||p_s||²).

This identity holds for the full palette. Drawing separately within cells replaces d_s² by a_is²+a_js², omitting the covariance for shared keys. The same variance term adds to expected squared error relative to a fixed observed contrast; categorical simulation can improve amplitude calibration while worsening expected point prediction. Restricted simulated compositions are reclosed from realized counts and have random denominators; they do not obey the full-palette identity directly. Label draws represent uncertainty in fixed catalogue traits, not temporal colour dynamics or neutral evolution. For the alternative buffered tiles we computed the exact full9 mean squared contrast expectation at each lag directly from species probabilities and membership weights, without additional categorical simulations. The expected independent-cell contrast is an intentionally inappropriate comparator that omits shared-species covariance.

## 3 | Results

### 3.1 | Species representation and colour composition

Recorded species, spatial incidences and occurrence counts have different nine-colour distributions. For example, white represents 56.42% of keys, 62.34% of incidences and 69.04% of records; yellow changes from 17.36% to 17.56% and 18.24%, while red changes from 3.29% to 2.03% and .92%. All categories are retained in Figure 2; these differences are not evidence of colour-specific abundance. Record-standardized within-genus footprint contrasts remain negative for some categories including red, pink and magenta, but the higher-consensus photo cohort is sparse and measurement is not independently authenticated. Of the generalized Jensen–Shannon geographic divergence in the 5,389 cells, 79.74% lies within the six coordinate sectors; for seven categories this fraction is 85.65%. The corresponding diversity and geographic representation analyses are documented in the supporting evidence.

### 3.2 | Compositional contraction across spatial lags

| Lag (projected km) | Pairs | Species TV | Nine-colour TV | Observed / strict expected Q (nine) | Observed / strict expected Q (fixed seven) |
|---:|---:|---:|---:|---:|---:|
|100|6,944|.4673|.0437|1.0161|1.0085|
|200|5,787|.5424|.0502|1.0499|1.0371|
|500|4,404|.6521|.0600|1.0821|1.0484|
|1000|3,338|.7450|.0724|1.1289|1.0544|
|2000|1,908|.8307|.0849|1.1140|1.0679|

Across all-pair lags, the ratio of summed colour TV to species TV is .0921–.1022 for nine categories and .1520–.1671 for fixed seven. The corresponding membership changes largely cancel at the category level. This magnitude is descriptive, not evidence of adaptive functional redundancy. Unlike TV contraction, Q is not a contraction measure: the aggregation can align changes in the same category. We therefore use the membership-conditioned expectation for squared contrasts.

### 3.3 | Conditional expectations capture most of distance-related contrast growth

Observed/strict-expected squared contrast is close to one at 100 km and larger at broader lags. For nine colours, lag-specific maxT p values are .601, .014, .010, .001 and .013. The pooled joint tests across lags give p=.001 and .021 (full9 and fixed7); equal-sector p=.002 and .023. However, on the same 366 anchor-directions the pooled joint tests give p=.052 and .224, and equal-sector p=.078 and .404. The apparent broad-lag excess is therefore sensitive to support.

Between 100 and 2,000 km, the global membership/count expectation accounts arithmetically for 33.62% of the observed increase in mean Q for full9; the additional stratified expectation corresponds to 52.89%, leaving 13.49% residual. For fixed7 these shares are 48.83%, 42.18% and 8.99%. Thus the strict expectation corresponds to 86.51% and 91.01% of the increases, respectively. Common-anchor proportions are similar in total (86.93%, 89.74%), despite the narrower support. These contrasts do not show that strata or membership cause the stated percentages.

In the exploratory endpoint check of residual Q/T, full9 all-pair results remain positive under pair-T or equal-sector weighting (Holm8 p=.040 and .042). On matched anchors the corresponding values are .114 and 1.000; fixed7 does not pass Holm8 in either support. Equal-sector matched residual changes are approximately zero (-.00270 and +.00358). The data do not establish a universal residual increase with distance.

### 3.4 | Broad-lag colour contrasts predominantly increase in the between-genus component (Figure 2)

For full9, observed mean squared B increases from .001761 at 100 km to .006764 at 2,000 km, W from .000651 to .001135, and cross from -.000140 to +.000407. Of the growth in mean Q between these endpoints, 82.92% corresponds to the change in squared B, 8.02% to squared W and 9.07% to the cross term. Fixed7 gives 88.01%, 4.37% and 7.62%. The same-anchor subsets retain the predominance of B (84.30% full9; 84.34% fixed7).

These are shares of observed contrast growth, not shares of the residual above the strict null. At 2,000 km, the arithmetic composition of the pooled observed-minus-strict Q is 45.65% B, -1.68% W and 56.03% cross for full9, and 28.47%, 4.12% and 67.41% for fixed7. Thus alignment of the between- and within-genus changes contributes substantially to the excess, although the excess itself is sensitive to geographic support. We do not infer significant independent contributions from these arithmetic terms.

### 3.5 | Transferable mean composition and the scale of predictive gains (Figure 3)

In the original six-sector folds, external congeners reduce nine-colour cell MSE by 23.36%, and the full model by 43.40%; the conditional seven-colour full-model gain is 45.74%. On the alternative 48 tiles with 500- and 1,000-km guards, genus alone reduces full9 MSE by 25.49% and 23.91%, while the full model reduces it by 44.87% and 41.81%. Conditional7 full gains are 49.37% and 49.91%. The full model improves 41/48 and 40/48 tiles for full9, and 44/48 tiles for conditional7 under either guard. Conditional fixed-prediction tile-resampling ranges for full gains are 37.79–50.79%, 35.35–46.80%, 39.92–56.98% and 39.77–58.12%, respectively.

In the original folds, full-model signed contrast gains increase from 15.66% at 100 km to 37.88% at 2,000 km. In buffered tiles they increase from 18.48% to 29.05% (500-km guard) and 17.62% to 27.60% (1,000-km guard) between 100 and 1,000 km. On the same 47 tiles at both endpoints, the additional full-over-genus gain grows by 4.675 and 4.266 percentage points (pp), respectively.

The corresponding changes in full9 incremental gain are +2.884 pp for squared between-genus error, +.286 pp for within-genus error and +1.505 pp for cross error at the 500-km guard; +2.785, +.215 and +1.266 pp at the 1,000-km guard. Marginal fixed-loss resample ranges for growth in the B gain exclude zero ([.841,4.715] and [.839,4.807] pp), while W ranges include zero ([-.013,.599] and [-.111,.557]). At 1,000 km, B accounts arithmetically for 66.85% and 70.02% of the total additional gain, W for 5.30% and 4.30%, and cross for 27.85% and 25.67%. Conditional7 shows a similar B-dominated error allocation, with the palette-retention caveat. These are descriptive components of prediction errors, not estimates of the biological effects of environment on genus turnover.

### 3.6 | Shared membership recovers local contrast magnitude, not exact changes (Figure 4)

In the original folds, full-model mean probability vectors recover only 6.8% and 5.0% of observed mean adjacent Jensen–Shannon divergence for nine and conditional seven categories. Shared-species realizations recover 92.85% and 82.75%; even global-prior realizations recover 89.89% and 78.19%. The observed-count conditional null recovers 98.35% and 98.81%, but uses target stratum counts rather than predicting unknown labels. The expected squared point error of a full9 draw is 1.988 times the squared error of the conditional mean. Realized entropy also remains too high on average.

Under the alternative 500-km guard, the exact full9 shared-species expected squared contrast recovers 94.95%, 86.70%, 80.84% and 69.87% of observed Q at 100, 200, 500 and 1,000 km. At the endpoints the mean-probability contrast ratios are only 13.56% and 17.59%, whereas incorrect independent-cell expectations give 191.97% and 89.11%. The 1,000-km guard gives shared-species ratios of 95.03% and 69.57% at the endpoints. Even the global-prior shared expectation gives 91.85% at 100 km, but only 58.72% at 1,000 km (500-km guard). The alternative splits therefore retain the distinction between local realized amplitude, broad-lag attenuation and improved signed point prediction. These are ratios of squared contrast magnitudes, not explained variance or predictions of which colours change at a specific location.

## 4 | Discussion

### 4.1 | Connecting species turnover to categorical trait turnover

The aggregation map provides a direct connection between geographic species turnover and trait composition. Total-variation contraction is mathematically unavoidable when species are grouped into shared categories. Its ecological relevance lies in the magnitude of cancellation and departure from expectations on the same membership graph. High species turnover can coexist with comparatively modest change in coarse colour categories. This does not imply functional equivalence: flowers with the same human-visible category may have very different ecological roles.

Shared membership and finite categorical variation account for much local contrast magnitude. Retaining the observed taxonomic–geographic colour structure also recovers much of the growth of mean squared contrasts across spatial lags. The strict null preserves real ranges and observed label counts, which may encode historical and environmental sorting. Its agreement with observations cannot demonstrate neutral trait evolution or the absence of ecological selection.

### 4.2 | The taxonomic organization of broad-scale colour change

The observed increase in squared colour contrast at broader lags is dominated by the between-genus component in both palettes and on common anchor-directions. The important contrast is not simply that plants share colour categories, but that the regional representation of genera and their colour composition vary together. Changes within genera are smaller in this decomposition, while the cross term contributes considerably to the pooled excess over the strict expectation. The latter distinction prevents equating the dominant arithmetic contribution to overall turnover growth with the causes of unexplained turnover.

The alternative buffered fits also locate most of the increasing incremental environmental prediction gain in the between-genus error component. This remains a conditional prediction statement: B is weighted by local colour proportions and is not a pure taxonomic-only mechanism. The models receive the observed species memberships and therefore do not predict the environmental sorting of genera themselves. An evolutionary interpretation would require independent evidence about phylogenetic relationships, range formation and trait change. Our genus analysis is taxonomic rather than a measured phylogenetic decomposition.

### 4.3 | Mean prediction and the magnitude of realized variation

Geographically external congeners and environmental covariates carry useful information about withheld source labels. Alternative guarded tiles reduce one form of geographic and taxonomic leakage, including matched WCVP aliases, and retain the broad predictive pattern. However, the same dataset and range descriptors are used, so the result is not independent external replication. The increase in predictive gains with lag persists on common anchors or tiles, but the conditional-null excess is sensitive to support; these are different questions.

A smooth mean probability map can have low squared-error loss while underrepresenting the magnitude of realized spatial change. The exact shared-species identity accounts for much of this discrepancy at adjacent lags; independently drawing colours at each cell ignores shared-key covariance. At broader lags the categorical expectation itself falls increasingly below observed contrast. A separate task is therefore to calibrate the joint distribution of colour labels without sacrificing mean prediction. The existing results do not identify whether remaining differences reflect omitted biological structure, imperfect probabilities, correlated traits or recording and phenotype error.

### 4.4 | Environmental interpretation and limits

Supporting analyses of climate position and breadth, vegetation, historical climate, observation intensity and temporal colour aggregation place limits on proposed mechanisms. Within-genus climate position associations are stronger than breadth associations, but additional geographic-conditioned effects are small or sensitive to design. Vegetation effects do not robustly exceed the climate/geography-conditioned null. White-specific historical predictors overlap with record count and footprint, and local frequency-dependent selection was not established. None of these observations excludes environmental or biotic influences on original range formation.

The data are photographic labels of source keys and their documented native memberships, not independently authenticated perianth colours, population-level phenotypes, measured abundance or pollinator colour space. Spatial effort and taxonomic collisions remain incompletely resolved. The projected distances, changing pair support, unequal sectors and dependent overlapping folds restrict generalization. Fixed-count nulls and independent categorical realizations make different exchangeability assumptions; their ratios and conditional intervals are not causal percentages or complete model uncertainty. The aggregation identities extend to normalized memberships and deterministic categorical partitions, but the empirical results need separate evaluation in other traits, taxonomic resolutions and regions.

## 5 | Conclusions

The spatial representation of species, their shared membership and their taxonomic composition jointly structure observed floral-colour turnover. Between-genus terms dominate the observed growth of squared colour contrasts, and the incremental environmental prediction gain is concentrated in related error components. Shared-species categorical expectations explain the distinction between a smooth mean prediction and much of local realized variability, without recovering individual changes or fully calibrating broad-scale contrasts. This framework distinguishes mathematical aggregation, conditional description and external label prediction rather than inferring a universal ecological distance law or an advantage of any one flower colour.

## Figure captions

**Figure 1. Species-to-colour turnover across lags.** (a, c) Mean species and colour total variation in all pairs, for full9 and fixed7 (observed white/bronze keys removed before constructing memberships). (b, d) Ratio of observed to strict-null expected membership-normalized squared contrast (Q/T) in all pairs and common anchor-directions. Shading indicates marginal 2.5–97.5% permutation quantiles scaled by expected Q/T, not simultaneous confidence bands. Lags are projected cardinal offsets; full pair counts vary with lag, and common anchors are geographically imbalanced.

**Figure 2. Taxonomic decomposition of observed squared colour contrast.** (a) Mean squared between-genus B, within-genus W and cross 2B·W components for all nine labels. Cross terms may be negative. (b) Arithmetic shares of the change in mean Q from 100 to 2,000 km in both palettes and all-pair/common-anchor cohorts. Midpoint allocation is not a causal variance partition. “Common” means 366 fixed origin-direction combinations.

**Figure 3. Buffered geographic prediction.** (a) Genus and full-model reductions in cell-composition MSE for nine and conditional seven categories in 48 tiles, with two training guards. (b) Full9 signed contrast error reductions versus zero contrast at projected lags of 100–1,000 km. (c) Between-genus, within-genus and cross components of the additional full-over-genus gain on 47 common tiles at 100 and 1,000 km. Error bars in (a, c) are conditional 95% fixed-prediction tile-resample percentile ranges (total gain in c), not independent external validation intervals. In (c) bars are labelled lag/guard, both in km. Conditional7 is reclosed from original predicted vectors, not fixed7.

**Figure 4. Shared species and predicted contrast magnitude.** (a) Ratio of exact full-model expected Q to observed Q in full9, comparing mean probabilities, shared-key categorical realizations and deliberately incorrect independent cell draws. Solid and dashed lines indicate 500- and 1,000-km guards. (b) Shared-key expected Q for global, genus and full probabilities at the 500-km guard. All use known target memberships; ratios are not predictive accuracy or variance explained. The pair sets vary with lag.

Four main figures were regenerated from verified aggregate source tables for v0.6. The previous geographic atlas, representation, entropy, stochastic JS, historical and niche figures remain supporting materials; final submission supplement and complete atlas asset recovery remain pending.

## Data accessibility and references

Working source: frozen MOIS analysis records and SHA-locked archives enumerated in the companion Supporting Information/evidence ledger. GBIF.org (1 November 2026) GBIF Occurrence Download, https://doi.org/10.15468/dl.jeesns (citation from the source receipt; publication attribution and access conditions must be checked). No raw photos or private individual records are redistributed. A reviewer-anonymous permanent repository and complete provider citations remain to be prepared.

Selected references carried forward from v0.4. Dalrymple, Wang, Dellinger and Zhang were checked against public bibliographic records and available article summaries in earlier revisions; Boyko was checked against publicly indexed preprint metadata and abstract only. Full bibliographic and method-level comparison is still required:
- Dalrymple, R. L., et al. (2020). Macroecological patterns in flower colour are shaped by both biotic and abiotic factors. *New Phytologist*, 228, 1972–1985. https://doi.org/10.1111/nph.16737
- Boyko, J., et al. (2026). The global distribution of human-visible flower color diversity. *bioRxiv*, posted 28 October 2026. Preprint. https://doi.org/10.64898/2026.10.26.762001
- Dellinger, A. S., et al. (2026). Does the abiotic environment influence the distribution of flower and fruit colors? *American Journal of Botany*, 113, e70044. https://doi.org/10.1002/ajb2.70044
- Wang, Q., et al. (2022). Evolutionary history and climate conditions constrain the flower colours of woody plants in China. *Journal of Plant Ecology*, 15, 196–207. https://doi.org/10.1093/jpe/rtab083
- Zhang, C., et al. (2026). Biogeographical variation of angiosperm taxonomic traits exhibits a globally consistent structure. *Nature Plants*, 12, 1707–1724. https://doi.org/10.1038/s41477-026-02358-w
- Di Cecco, G. J., et al. (2021). Observing the observers: How participants contribute data to iNaturalist and implications for biodiversity science. *BioScience*, 71, 1179–1188. https://doi.org/10.1093/biosci/biab093
- Koski, M. H., & Galloway, L. F. (2020). Geographic variation in floral color and reflectance correlates with temperature and colonization history. *Frontiers in Plant Science*, 11, 991. https://doi.org/10.3389/fpls.2020.00991
- Xiong, Y., et al. (2024). EfficientSAM: Leveraged masked image pretraining for efficient segment anything. *CVPR*, 16111–16121. https://doi.org/10.1109/CVPR52733.2024.01525

The multi-scale turnover analysis, alternative buffered validation and genus decomposition are documented in MOIS_TRAIT_TURNOVER_SCALE_SYNTHESIS_20261204.md and the two v0.5 addenda. The v0.6 supporting evidence index identifies the source archives and new figure package. The v0.5 evidence index links immutable earlier methods, figure sources, addenda and archive digests. Earlier manuscripts remain unchanged. Full bibliography, source licences, exact environmental product references, authorship/funding declarations and coauthor approval are submission gates. No fictional declarations or journal submission.


