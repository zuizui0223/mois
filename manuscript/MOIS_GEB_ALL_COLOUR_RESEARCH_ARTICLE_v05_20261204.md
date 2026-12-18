# From species turnover to floral-colour turnover: geographic structure and predictive limits

**MOIS Research Article v0.5 | 4 December 2026 | Provisional target: Global Ecology and Biogeography**

Integrated revision of v0.4. The primary response is the full visible colour palette. The mathematical mapping from species membership to categorical trait composition is the organizing framework; existing geography, transfer, realized-variability and multiscale null results are integrated below. White-specific mechanisms and individual niche diagnostics are supporting analyses. All results are retrospective on the existing MOIS data, not a newly preregistered confirmation. Colour refers to an operational photographic label; species refers to a frozen source species key. Not submitted.

## Abstract

**Aim:** We examined how turnover of species with shared categorical traits translates into geographic turnover of floral-colour composition, distinguishing membership-conditioned variability from prediction of mean composition.

**Location:** Worldwide terrestrial plant records in equal-area 100-km cells.

**Time period:** Historical occurrences in the 1 November 2026 GBIF snapshot and contemporary and Last Glacial Maximum environmental summaries.

**Major taxa studied:** 34,781 native-recorded plant species keys with nine photographic colour labels.

**Methods:** We derived exact compositional contraction and membership-conditioned expectations, evaluated 22,381 same-sector grid pairs at five projected lags (100–2,000 km), and tested label exchangeability within taxonomic–geographic strata. Six geographic holdouts excluded all target-sector species from training.

**Results:** Colour total-variation distances were 9.2–10.2% of corresponding species distances across lags. The strict conditional expectation accounted arithmetically for 86.5% of the increase in mean squared colour contrast between 100 and 2,000 km, and 91.0% after excluding white and bronze. Broad-lag excess over this expectation was sensitive to geographic support. Shared-species categorical realizations recovered 92.9% of mean adjacent colour divergence, compared with 6.8% for mean probabilities. Held-out full-model signed-contrast prediction improved over a zero-contrast baseline by 15.7% at 100 km and 37.9% at 2,000 km; comparable gains persisted on matched anchors.

**Main conclusions:** Species membership constrains trait turnover, while geographically structured colour distributions contribute information beyond global frequencies. Mean prediction and realized variability are distinct. Observed colour-turnover compression is not itself evidence of functional redundancy or neutral evolution.

**Keywords:** categorical traits; species turnover; flower colour; trait biogeography; geographic transfer; shared membership; conditional null model.

## 1 | Introduction

Flower colour is a conspicuous component of plant reproductive diversity, relevant to visual interactions with animals and the optical and physiological properties of floral organs. Geographic variation in flower colour has been associated with biotic and abiotic conditions (Dalrymple et al., 2020; Koski & Galloway, 2020). Continental studies have related woody-flora colour composition to evolutionary history and contemporary climate (Wang et al., 2022), and recent global work has examined abiotic correlates of flower and fruit colours (Dellinger et al., 2026). A recent preprint reports computer-vision-derived colour characterization across approximately 64,000 species and a richness-standardized latitudinal evenness gradient (Boyko et al., 2026; indexed abstract). Rather than proposing the novelty of a global colour map or the largest catalogue, we ask how geographic species turnover translates into turnover of the traits those species represent.

A regional trait composition is an aggregation over the species present. Two regions can differ substantially in species identity yet contain similar proportions of traits if losses and gains of species with the same trait cancel. Conversely, different geographic representation of taxonomic groups can create systematic trait contrasts without requiring an alteration of traits within individual species. Because recorded distributions and sampling determine which species enter this aggregation, incidence and occurrence-record weights are not equivalent (Di Cecco et al., 2021). This distinction is important for all categorical traits; visible flower colour provides a globally distributed, ecologically relevant example.

Two complementary questions arise. The first is how much observed trait heterogeneity follows from membership geometry alone, and how the expected heterogeneity changes when the observed distribution of labels among taxonomic and geographic groups is retained. A global fixed-count null provides a simple membership-dependent expectation; a more restricted null introduces systematic differences among groups. These conditional expectations are not causal allocations: actual ranges and observed trait counts may themselves contain the outcomes of ecological or historical processes.

The second question is which geographic contrasts can be predicted using traits of species outside the target region. If related taxa share colour tendencies, geographically external congeners should help reconstruct composition. Environmental predictors may provide additional information, especially across broad gradients. However, a mean categorical probability is not a realized label. Averaging probabilities over assemblages smooths differences; drawing a label independently at each site would instead create artificial differences for species shared across sites. We therefore distinguish predicting a signed change for a particular pair, and reconstructing the distribution of change magnitudes on known species memberships.

Here we investigate (1) the contraction of species turnover into all-colour turnover and its variation across projected spatial lags; (2) departures from expectations given known memberships, finite label counts and taxonomic–geographic stratification; and (3) scale-dependent prediction of mean composition and contrast, compared with realized categorical variability. We use existing photographic labels and native-recorded plant distributions. Sensitivities excluding white and bronze examine whether the findings depend on dominant or potentially ambiguous categories. We do not measure pollinator perception, floral abundance or fitness.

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

### 2.4 | Geographic transfer of conditional means

In each of six folds, all keys recorded in the target sector were excluded from training, even if present elsewhere. Unique training keys received one vote. Baseline probabilities are pooled training hue counts with a half-count per category; genus probabilities combine training congeneric counts with five pseudo-observations distributed according to the baseline, reverting to the baseline if no congeners are available. Held-out keys contribute 44,382 species-sector rows (not independent species).

We retain the original ridge multinomial models with four blocks: genus, modern temperature and log precipitation, vegetation (NPP, NDVI and log woody biomass), and LGM-to-present temperature and precipitation changes. Known native-range mean covariates use the fixed 12,295 complete environmental cells; missing standardized values are zero. Scaling and fitting use training keys only, and genus priors for training exclude the focal key. Ridge penalty is 0.01. Sixteen predictor combinations per fold include 84 fits and 12 offset-only cases. The four-block Shapley allocation averages marginal gains over all 24 addition orders (Supporting Information); it is not a causal variance partition.

Cell predictions average nine-category probability vectors over the known recorded membership. Species log loss and cell MSE (mean over nine squared proportion errors) evaluate label and composition prediction. Restricted predictions independently reclose observed and predicted vectors after dropping categories, using the original nine-colour probabilities without selecting prediction keys by observed target colours. No models are refitted for restricted palettes. We evaluate plug-in Shannon entropy, within-sector centered entropy (evaluation only), and the signed difference between predicted versus observed composition for each pair at all five lags. Relative signed-contrast gain compares squared-error loss with zero predicted contrast, the within-sector global-prior baseline. These are prediction of traits conditional on known memberships, not prediction of novel occurrence assemblages. Previously inspected folds are reused. The earlier cell and adjacent diagnostics used 10,000 spatial-block resamples of fixed predictions, not refits or new-region uncertainty; distance-specific contrasts are descriptive.

### 2.5 | Realized variation on shared species memberships

We retain the reproducible adjacent-scale realization analysis from v0.4. Six existing full-model specifications were refitted solely to recover the archived species probabilities (maximum absolute replay discrepancy 9.975e-17), with no tuning. Each of the global, genus and full predictions was realized 499 times per fold (8,982 model-fold draws, seed 20261203). Within each fold one categorical label was sampled per species key and used across all its cells. Realizations in different folds need not assign the same label to keys held out in multiple folds. Pooled quantiles are conditional simulation quantiles, not globally coherent joint maps or confidence intervals. A separate 499-draw globally synchronized strict observed-count permutation provides a conditional comparison.

For independent categorical vectors Z_s with probabilities p_s, E(Z_s)=p_s and trace Cov(Z_s)=1-||p_s||². Thus

E(||sum_s d_s Z_s||²)=||sum_s d_s p_s||²+sum_s d_s²(1-||p_s||²).

This identity holds for the full palette. Drawing separately within cells replaces d_s² by a_is²+a_js², omitting the covariance for shared keys. The same variance term adds to expected squared error relative to a fixed observed contrast; categorical simulation can improve amplitude calibration while worsening expected point prediction. Restricted simulated compositions are reclosed from realized counts and have random denominators; they do not obey the full-palette identity directly. Label draws represent uncertainty in fixed catalogue traits, not temporal colour dynamics or neutral evolution.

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

### 3.4 | Transferable mean composition and signed changes

External congeners reduce nine-colour cell MSE by 23.36% relative to the training-only global prior; the full model reduces it by 43.40%. The conditional seven-colour full gain is 45.74% (all six sectors improve). Genus accounts for 92.74% of the four-block predictive gain at the species-log-loss level but 50.50% at the nine-colour cell level. Environmental predictive contributions are thus scale- and palette-dependent, rather than uniform independent effects.

For nine categories, full-model cell entropy MSE improves by 52.13%; centered within-sector entropy improves by 38.24%. At 100 km the signed composition contrast gain is only 15.66%, increasing to 37.88% at 2,000 km (genus alone 14.19% and 25.15%). On the same 366 anchor-directions the full-model gains increase from 17.62% to 38.28%, and genus gains from 15.00% to 26.23%. The full-minus-genus gain difference consequently increases from 2.62 to 12.05 percentage points. Conditional seven-colour matched-anchor gains are 18.54% and 31.40% for full, versus 17.69% and 23.01% for genus. These are paired descriptive comparisons from the existing held-out models, not independent demonstrations that the incremental environmental effect increases with distance.

### 3.5 | Realized variability differs from prediction of individual contrasts

Mean observed adjacent Jensen–Shannon divergence is .004093 for full9 and .010741 for seven. Full-model mean probability vectors recover only 6.8% and 5.0% of these magnitudes. Shared-species realizations recover 92.85% and 82.75%, respectively. Even global-prior realizations recover 89.89% and 78.19%. The stricter observed-count permutation recovers 98.35% and 98.81%, but uses observed target stratum labels.

For the full palette, observed mean squared colour contrast (divided by nine) is .000252466. Full-model mean probabilities yield .000029111; shared-species expected realized contrast is .000239534 (94.88% of observed), versus .000492232 (194.97%) under independent cell draws. Shared membership reduces the variance term by 54.56%. Exact expectations match Monte Carlo estimates within .412 Monte Carlo standard errors. Expected squared point error, however, increases from .000212929 for the full conditional mean to .000423352 for a realization. Mean realized entropy also remains too high (1.354459 versus 1.228349 nats). Recovering the mean magnitude of divergence is not recovering which particular assemblages differ or fully calibrating the assemblage distribution.

## 4 | Discussion

### 4.1 | Membership geometry connects species and trait biogeography

The aggregation map provides a direct connection between geographic species turnover and categorical trait composition. Total-variation contraction is mathematically unavoidable when species are grouped into shared categories. Its ecological relevance lies in the observed degree of cancellation and the comparison with expectations on the same membership graph. High species turnover can coexist with relatively modest changes in broad categories. This should not be equated with functional equivalence: human-visible colour categories are coarse, and the ecological roles of two similarly labelled flowers can differ.

The membership-dependent squared-contrast expectation separates effects of species numbers and sharing from the structure of category probabilities. In the MOIS assemblages, globally exchangeable labels already generate substantial local contrast, while taxonomic and geographic stratification corresponds to much of the increase at broader lags. These results show why taxonomic composition, geographic membership and trait composition cannot be treated as independent response surfaces. Crucially, the strict null preserves realized geographic affinities and observed labels, which may themselves encode past filtering or evolutionary history. Its close agreement with observations is not evidence that the generating mechanisms were neutral.

### 4.2 | Scale matters for prediction but depends on support

Geographically external congeners supply information about unknown target labels conditional on known ranges. This differs from the more strongly conditioned null that retains target-pool colour counts. The additional environmental information in the existing full-model predictions appears more useful for broad signed differences than for adjacent changes, even on common anchors. But the magnitude of the residual beyond the strict expectation is not robust to the same restrictions and equal-sector weighting. These questions must remain separate: predicting mean differences from external information does not establish an independent environmental cause, and compatibility with a conditioned null does not establish transferable predictive accuracy.

The same distinction explains why probability averaging produces overly smooth maps. A mean probability vector can be an appropriate squared-error point prediction while suppressing realized compositional variance. Species sharing creates covariance across cells; independently realizing each cell would introduce false contrast. A prediction of a diversity or turnover statistic should therefore identify whether the statistic is applied to a mean composition or averaged over realized compositions. Our exact identities provide a transparent baseline for that comparison, without claiming a fully calibrated ecological process model.

### 4.3 | Environmental associations and biological interpretation

Supporting analyses show clearer associations of colour with recorded climate position than with climate breadth. Additional position effects after geographic adjustment are small and sensitivity-dependent. No robust vegetation-position or vegetation-breadth effect survives joint geography and climate conditioning. Historical information varies with palette and the white-specific historical predictor loses additional predictive performance after recording count and footprint are included. Local frequency-dependent selection was not established by the screened temporal contrasts. These analyses constrain specific interpretations; they do not rule out environmental selection, pollinator interactions or historical causes of geographic range formation. The main contribution is the trait-aggregation framework and its empirical evaluation rather than attributing one colour's prevalence to an adaptive advantage.

### 4.4 | Limitations and scope

Our data are photographic representative labels of source species keys and their documented regional native memberships. The labels are not independently authenticated perianth colours, colour perception, pigment chemistry or fixed phenotypes of all populations. Occurrence coverage and observer effort are uneven; record rarefaction does not standardize spatial effort. Taxonomic collisions and incomplete environmental support are retained explicitly. Projected lag comparisons do not match geodesic distances, pair support changes with lag, and common anchors remain geographically imbalanced. Sectors are coordinate subdivisions, not independent biogeographic replicates. All outer folds and exploratory hypotheses have been inspected; no new independent region was held back. Whole-key conditional nulls and independent categorical realizations make explicit but limited exchangeability assumptions. Existing intervals do not propagate every source of measurement or model uncertainty.

The mathematical results extend to any deterministic partition of species into categorical traits with normalized memberships. Their empirical magnitude and conditional exchangeability, however, must be evaluated separately for other traits, palettes, abundance weights and regions. Continuous or multivariate traits require their own representation and metric. We do not claim a universal quantitative law of functional turnover.

## 5 | Conclusions

Known species memberships constrain categorical trait turnover, while taxonomic and geographic label structure supplies substantial information about its spatial variation. In MOIS, conditional expectations reproduce much of the distance-related growth of squared colour contrast, and geographically transferred taxonomic–environmental models improve mean predictions more at broad lags than at adjacent cells. Shared-species realizations reconstruct much of local contrast magnitude without improving point accuracy. Separating mathematical aggregation, conditional ecological description and external prediction provides a scale-explicit framework for flower-colour biogeography.

## Proposed figure order and source map

Existing rendered files are preserved, not renamed or declared submission-ready. Main Fig. 1: all-colour geographic atlas (v0.2 Fig1). Main Fig. 2: species/incidence/record representation and rarefied footprint (v0.2 Fig2). Main Fig. 3: palette-conditioned transfer (v0.2 Fig3). Main Fig. 4: shared-species realization (v0.4 Fig6). Main Fig. 5: multi-lag turnover, strict expectation and signed prediction (existing FigS6). Main Fig. 6: endpoint growth decomposition (new FigS7). Final renumbered export and caption-to-panel check remain pending. Previous Shapley and adjacent-scale diagnostics and environmental niche figures are supplementary. See v0.5 evidence index for exact source names, archive hashes and interpretation constraints.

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

The multi-scale turnover analysis and aggregate growth decomposition are documented in MOIS_TRAIT_TURNOVER_SCALE_SYNTHESIS_20261204.md. The v0.5 evidence index links immutable earlier methods, figure sources, addenda and archive digests. Earlier manuscripts remain unchanged. Full bibliography, source licences, exact environmental product references, authorship/funding declarations and coauthor approval are submission gates. No fictional declarations or journal submission.


