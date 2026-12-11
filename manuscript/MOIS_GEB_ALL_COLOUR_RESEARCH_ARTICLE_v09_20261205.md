# Taxonomic turnover structures floral-colour change across spatial scales

**MOIS Research Article v0.9 | 5 December 2026 | Provisional target: Global Ecology and Biogeography**

Consolidation of the v0.8 manuscript and the completed agreement-selection analyses. No new biological fit or statistical test in this revision. All nine photographic labels are primary; white-specific analyses are supplementary. Species denotes a frozen source species key, not necessarily a uniquely resolved biological species. Retrospective study; not submitted.

## Abstract

**Aim:** We examined how spatial turnover of species and genera translates into geographic change in floral-colour composition, and whether that relationship persists under photographic-consistency and selection sensitivities.

**Location:** Worldwide terrestrial plant records in equal-area 100-km cells.

**Time period:** Historical occurrences in the 1 November 2026 GBIF snapshot and contemporary and Last Glacial Maximum environmental summaries.

**Major taxa studied:** 34,781 native-recorded species keys with nine photographic colour labels.

**Methods:** Across 22,381 grid pairs at projected lags of 100–2,000 km, we compared species and colour composition and partitioned squared colour contrasts into between-genus, within-genus and cross terms. We evaluated withheld-label predictions using geographic sectors and 48 buffered tiles. Repeated-photo and matched-selection analyses tested sensitivity to cohort composition.

**Results:** Colour total variation was 9.2–10.2% of species total variation. The squared between-genus component corresponded to 82.9% of the growth in mean squared colour contrast across lags, and 88.0% excluding white and bronze. Genus-based composition prediction reduced error by 23.9–25.5% in the buffered tiles and by 20.3% in a repeat-agreement subset. Between-genus predominance persisted under alternative broad-colour labels for identical species. On common geographic support, agreement-selected and matched-reference cohorts showed similar between-genus shares. Increasing incremental environmental prediction gains with lag in the broad catalogue were not reproduced in the agreement subset and fell within matched-selection reference ranges.

**Main conclusions:** Taxonomic composition and shared species structure recorded colour turnover. Transferable genus information and between-genus predominance persist across operational label sensitivities; environmental scale patterns depend on the selected cohort. These results neither independently authenticate floral colour nor establish causal selection.

**Keywords:** categorical traits; species turnover; floral colour; taxonomic composition; geographic transfer; community science; shared membership.

## 1 | Introduction

Flower colour is a conspicuous reproductive trait relevant to interactions with animals, pigmentation and floral optics. Environmental associations in flower colour have been documented at population, continental and global scales (Dalrymple et al., 2020; Koski & Galloway, 2020; Wang et al., 2022; Dellinger et al., 2026). Recent work also describes categorical plant-trait geography (Zhang et al., 2026), and a preprint reports global computer-vision-derived visible flower colours across approximately 64,000 species (Boyko et al., 2026; indexed abstract). Rather than competing for a larger colour atlas, we examine how spatial turnover of plant taxa translates into turnover of recorded colour composition.

Species turnover and trait turnover are distinct. Communities may differ greatly in species identities while retaining similar trait representation (Villéger et al., 2012, 2013). Departure from membership-conditioned functional beta-diversity expectations can vary with distance (Siefert et al., 2013), and taxonomic and functional diversity change can depend on spatial grain (Jarzyna & Jetz, 2018). Recent work explicitly connects species-based and trait-based resemblance (Ricotta & Pavoine, 2024; Schmera et al., 2026). Thus neither weaker trait than taxonomic dissimilarity nor its scale dependence is a novel principle. Here we investigate their quantitative expression for categorical flower colours, separating species sharing from the organization of trait composition among genera.

The regional proportion of a colour is an aggregation over the species recorded there. Opposing changes in membership cancel if the corresponding species share a label. A change in genus representation and a change in the composition of species within genera may both alter the resulting colour vector. A symmetric composition/rate decomposition (Kitagawa, 1955), applied to the vector of colour proportions, separates these signed changes. Their squared contrasts include a cross term. Related ecological decompositions separate community trait change and covariation (Lepš et al., 2011), although our within-genus component concerns turnover among species, not intraspecific variation.

A further distinction is between describing observed composition and predicting unknown labels. A null that preserves the observed colour counts of taxa occupying a target region may reproduce contrasts without supplying transferable information about those taxa. Geographic and taxonomic holdouts address the latter problem (Roberts et al., 2017), conditional on known species distributions. However, averaging uncertain species labels yields a conditional mean composition rather than a realized assemblage. The covariance induced by shared species matters when evaluating local contrast magnitude.

Community-science data bring substantial measurement and selection constraints (Di Cecco et al., 2021). Repeated-image agreement may help assess consistency, but the selected species can differ geographically or taxonomically from the full catalogue. Validation on measured labels is not equivalent to imputation for nonrandomly missing traits (Johnson et al., 2021).

We therefore ask three questions. First, how does species turnover translate into colour turnover over spatial lags, including the contributions of genus composition and within-genus colour changes? Second, which colour differences can be reconstructed from geographically external taxa, and how does the expected magnitude of realized contrasts depend on shared membership? Third, do these results persist under repeated-photo, alternative-label and matched-selection sensitivities? We distinguish a stable empirical taxonomic pattern from cohort-dependent environmental prediction and do not infer floral fitness, ecological functional equivalence or a universal distance law.

## 2 | Materials and methods

### 2.1 | Photographic catalogue and native-recorded assemblages

We used the frozen MOIS catalogue containing 37,104 accepted COLXR/GBIF source keys, each with a representative photo9 category: white, yellow, orange, red, pink, magenta, purple, blue or bronze. The underlying source workflow used flower-like regions detected and segmented from original images (YOLO11/EfficientSAM ROI-v4) and visible-image colour composition. The catalogue includes provisional single-colour, multicolour candidate, sampled multicolour and sampling-consensus-single status classes (22,001, 7,607, 4,810 and 2,686 keys, respectively). A representative category is not a demonstrated species-wide fixed phenotype, a petal reflectance spectrum or a local colour measured at every occurrence. We retain this operational outcome rather than assuming botanical truth.

We joined the catalogue to the existing 1 November 2026 GBIF occurrence snapshot (source receipt and citation in Supporting Information). The source filters required matching accepted species key and binomial, Plantae, presence, valid coordinates, absence of four severe GBIF geospatial flags, and coordinate uncertainty no greater than 50 km if known. There were 396,142,825 retained records, 36,758 keys with usable occurrences and 5,493,931 distinct key-by-cell incidences across the global source frame. We used 100 × 100 km cells in EPSG:6933. A unique exact-name WCVP crosswalk and the frozen TDWG level-3 regional assignment supplied native-status eligibility. We retained the existing strict-native subset, defined by the original geographic assignment and native regional status, not the wildness of individual plants. The original species-key unit was preserved. WCVP supplies status rather than redefining the taxonomic unit: in the native cohort, 468 incidences are excess relative to collapsing multiple source keys to WCVP accepted identities; 242 overlapping taxon-cell groups contain conflicting hue labels. Automatic collapse would require a new phenotype decision.

The strict-native cohort contains 34,781 keys, 2,271,852 distinct incidences, 9,195 nonempty cells and 179,284,871 associated records. The main cell-level evaluation uses the 5,389 cells with at least 100 recorded keys, preserving the original geographic support. This is a documented subset of the flora, not a census; missing keys, colours or incidences are not absences of plants or flowers. The alternative archived native reconstruction reproduces every signed cell-by-colour count and the previous native incidence-file digest; the original polygon overlay has not been independently rerun for this synthesis.

### 2.2 | Species-to-colour aggregation and conditional expectations

For cell i with n_i recorded keys, let a_i be its equal-membership vector (1/n_i for present keys, zero otherwise). Let L be the one-hot K-by-S matrix of categorical labels, K=9. The colour composition is L a_i, an incidence-weighted mean of binary trait indicators. For a pair, d=a_i-a_j. Total variation TV is half the L1 difference and equals Bray–Curtis for normalized vectors. With m shared keys, TV(a_i,a_j)=1-m/max(n_i,n_j), and TV(L a_i,L a_j)≤TV(a_i,a_j). If P_k and M_k denote the total positive and absolute negative membership differences within colour k, the decrease in TV equals sum_k min(P_k,M_k). These identities follow from aggregation and are not new dissimilarity indices.

Let T=||d||²=1/n_i+1/n_j-2m/(n_i n_j) and Q=||Ld||². Q is squared Euclidean distance between community-weighted mean vectors (cf. Lengyel & Botta-Dukát, 2023), not a bounded functional beta-diversity index. For a globally fixed-count random exchange of labels, N keys and global probabilities p give

E_global(Q)=T N/(N-1)(1-||p||²).

More generally, let N_g, p_g and D_g=sum_{s in g}d_s describe the members, observed label distribution and signed membership difference of exchangeability stratum g. For independent fixed-count exchanges across strata,

E(Q)=||sum_g D_g p_g||² + sum_{g:N_g>1} [(1-||p_g||²)N_g/(N_g-1)] [sum_{s in g}d_s²-D_g²/N_g].

Singletons have zero conditional variance. The strict strata combine genus, native footprint bins (1, 2–5, 6–20, 21–100 and 101+ occupied cells) and dominant coordinate-sector affinity (at least 65% of incidences, otherwise mixed). The six sectors divide Americas, western Africa/Eurasia and eastern Asia/Oceania north/south; they are coordinate subdivisions, not formal biogeographic realms. All conditional nulls retain known memberships and observed label counts; they are not held-out predictions.

We formed all positive-direction horizontal/vertical same-sector pairs at projected lags of 100, 200, 500, 1,000 and 2,000 km (22,381 pairs). These are cardinal grid offsets, not geodesic-distance bins. Common support retains 366 origin-direction combinations with valid endpoints at all lags, unevenly distributed among sectors. For each lag, sum Q/sum T controls the membership geometry; observed/expected sum Q gives a conditional amplitude comparison. We used 999 synchronized permutations per palette, maxT across five lags, and equal-sector and common-anchor sensitivities. Fixed7 removes observed white and bronze keys before membership weighting (11,811 keys); it is not the same as reclosing held-out predictions. We also report an arithmetic allocation of endpoint growth: delta Q = delta E_global + delta(E_strict-E_global) + delta(Q-E_strict), where delta denotes the change in pair-mean Q from 100 to 2,000 km. Full methods and retrospective endpoint tests are in Supporting Information.

### 2.3 | Between- and within-genus components

For genus g, let a_g,b_g be its cell masses and p_g,q_g its local colour vectors. Applying the symmetric midpoint identity coordinatewise (Kitagawa, 1955),

B=sum_g (a_g-b_g)(p_g+q_g)/2,

W=sum_g (a_g+b_g)(p_g-q_g)/2.

For a genus absent at one endpoint, assign both colour vectors the composition of the occupied endpoint, giving zero within-genus change for that genus. Then Ld=B+W and Q=||B||²+||W||²+2 B·W. The allocation is symmetric but not orthogonal or causal; B depends on local colour composition as well as genus masses. Its share of contrast growth is the change in mean squared B divided by the change in mean Q. Values may exceed 100% when other terms offset growth. We computed each component on the original pair sets and common anchors, and evaluated its finite-count expectation using the linear species weights of B and W. We did not test individual components with new permutations.

### 2.4 | Geographically buffered prediction and realized contrast

The original six-sector transfer excludes every key present in the target sector from training. The global prior is estimated from unique training keys with a half-count per category. The genus prior adds five pseudo-observations distributed according to that global prior, reverting to it if no training congener is available. Multinomial ridge models (penalty .01) add seven range-mean predictors: current temperature and log precipitation, NPP, NDVI, log woody biomass and LGM-to-present temperature and precipitation changes. Means use the known native membership of each key and 12,295 complete-environment cells. Standardization and coefficient estimation use training data; missing standardized values are zero. Training genus offsets exclude the focal key. The 16 four-block combinations and separate historical diagnostics are documented in Supporting Information.

We further evaluated 48 nonoverlapping 20×20-cell tiles (4,983 of 5,389 original evaluation cells), requiring at least 30 cells with ≥100 recorded keys per tile. Training excludes all keys in the tile and surrounding square guard of five or ten cells (500 or 1,000 projected km), including low-richness cells and keys matching a uniquely identified WCVP accepted identity in the guarded area. Longitude indices wrap. The same model specifications generated 192 fits; no tuning. Known target distributions remain predictors, and training sets overlap among folds. These are alternative splits of existing data, not independent external replication.

For each test key we predict a categorical probability vector and average over known cell members. Cell MSE is mean squared error across the K proportions. Relative reduction compares each model to the corresponding training-only global prior. Conditional7 recloses observed and predicted vectors after removing white and bronze; no observed target labels select prediction keys. Signed pair differences were evaluated at four projected lags within both tile and sector (6,259, 5,013, 3,275, 1,697 pairs). The common-tile endpoint design retains 47 tiles and 6,211/1,697 pairs at 100/1,000 km, not identical origin-directions. We decomposed prediction errors into B, W and cross terms by replaying 96 full fits. Under conditional7, reclosure can alter predicted genus masses, unlike full9. Resampling intervals (10,000 tile resamples) are conditional on fixed losses and do not account for all fold dependence or refitting uncertainty.

Prediction of a mean composition is distinct from recovery of realized variability. Let Z_s be one independent categorical vector with mean p_s for each key s, shared across all cells in a fold. Then

E(||sum_s d_s Z_s||²)=||sum_s d_s p_s||²+sum_s d_s²(1-||p_s||²).

Independent draws per cell would replace d_s² by a_is²+a_js², losing shared-species covariance. The variance term also adds to expected squared prediction error relative to a fixed observed contrast. We previously evaluated 499 draws per model per original sector and the exact full9 identity on the new tiles. These draws represent uncertainty about fixed labels, not flower-colour dynamics or neutral evolution. Restricted palettes with random retained denominators require separate calculations. Recovery of mean divergence is not calibration of a complete predictive distribution.

### 2.5 | Repeated-photo and selection sensitivities

The existing canonical-observation join retains one photo per distinct observation ID. Restricting historical_main, strict9-valid four-hue classifications and exact iNaturalist taxon matches yields 275,976 observations associated with native-recorded keys. Map catalogue labels to four broad classes (white, yellow/orange, red/pink/magenta, blue/purple); bronze has no direct mapping. The photos may overlap catalogue construction. Broad agreement does not validate a fine nine-category label or flower-organ identity.

Among the 4,557 nonbronze keys with at least five observations (repeat5), 2,469 have agreement ≥80% (agreement80); the ≥10 observation, ≥90% sensitivity contains 1,577 keys. We also inspect catalogue status subsets and compare catalogue broad labels with unique observed broad modes for the same 4,499 repeat5 keys. Retain cells with at least 20 selected keys and compare parent memberships on identical eligible edges. Recompute the genus decomposition and strict expectation; no new hue permutations. Separately, 114 eight-category full fits compare nonbronze, repeat5 and agreement80 on 3,305 common cells in 38 tiles, with the 1,000-km guard and previous model settings.

To distinguish consistency selection from membership selection, we generate conditional reference cohorts of 2,469 repeat5 keys, preserving selected counts by original catalogue hue, geographic affinity and bins of valid photo count, occupied cells and native record count; a second design additionally retains genus. There are 99 draws per design. All observed and reference cohorts retain ≥20 keys in 3,225 common cells. For prediction we use the first 19 primary-reference cohorts, 35 common tiles (2,927 cells), and the same guard. The 735 full fits include 70 replays and 665 new reference fits. We compare coupled training/target selection, fixed actual targets with different training selections, and fixed repeat5 training with different target selections. Thirty-two tiles support both endpoint lags (3,462 and 880 pairs). These overlapping conditional reference ranges are descriptive, not random assignments of measurement accuracy or equivalence tests. Full bin definitions, seed, supports and source hashes are in Supporting Information.

## 3 | Results

### 3.1 | Species and colour turnover across lags (Figure 1)

| Projected lag (km) | Pairs | Species TV | Full9 colour TV | Observed/strict expected Q (full9) | Observed/strict expected Q (fixed7) |
|---:|---:|---:|---:|---:|---:|
|100|6,944|.4673|.0437|1.0161|1.0085|
|200|5,787|.5424|.0502|1.0499|1.0371|
|500|4,404|.6521|.0600|1.0821|1.0484|
|1000|3,338|.7450|.0724|1.1289|1.0544|
|2000|1,908|.8307|.0849|1.1140|1.0679|

Colour TV is 9.2–10.2% of species TV across all-pair lags (ratio of sums); the fixed7 range is 15.2–16.7%. This is observed category cancellation, not evidence of identical ecological function. The strict expected Q is close to observed Q at 100 km; pooled excess increases at broader lags. Across five lags, joint maxT p=.001/.021 (full9/fixed7), but common-anchor p=.052/.224 and equal-sector common-anchor p=.078/.404. Thus the apparent residual distance pattern is support-dependent.

The strict conditional expectation corresponds arithmetically to 86.51% and 91.01% of the observed 100–2,000 km increase in mean Q, respectively, or 86.93% and 89.74% on common anchors. In full9 all pairs, 33.62% corresponds to the global-count expectation and 52.89% to the additional stratified expectation. These are nested arithmetic contrasts, not causal contributions. The species/incidence/record prevalence, geographic entropy and membership-conditioned alpha-diversity analyses provide additional description (Supporting Information).

### 3.2 | Between-genus predominance in observed contrast growth (Figure 2)

For full9, mean squared B increases from .001761 to .006764 between 100 and 2,000 km, squared W from .000651 to .001135, and cross from -.000140 to +.000407. The respective shares of growth in mean Q are 82.92%, 8.02% and 9.07%. Fixed7 shares are 88.01%, 4.37% and 7.62%. Between-genus shares remain predominant on common anchors (84.30% and 84.34%).

The residual beyond the strict expected Q is a different quantity. At 2,000 km the pooled full9 residual is 45.65% squared B, -1.68% squared W and 56.03% cross; fixed7 is 28.47%, 4.12% and 67.41%. Thus alignment of component changes matters to the observed excess. The individual component values do not establish independent effects, and the total excess is not robust to all geographic support choices.

### 3.3 | Geographic transfer and contrast magnitude (Figure 3; Figures S1, S11–S12)

External congeners reduce cell MSE by 23.36% in the original six-sector folds, and the full model by 43.40%. The full model reduces conditional7 error by 45.74%. In buffered tiles, full9 genus-only gains are 25.49% and 23.91% (500/1,000-km guards); full gains are 44.87% and 41.81%, with improvements in 41/48 and 40/48 tiles. Conditional7 full gains are 49.37% and 49.91%, both improving 44/48 tiles. These gains refer to withheld catalogue labels conditional on known distributions.

In the broad catalogue, full-model signed-contrast gains increase between 100 and 1,000 km from 18.48% to 29.05% at the 500-km guard and from 17.62% to 27.60% at the 1,000-km guard. On the same 47 tiles, the additional full-over-genus gain grows by 4.675 and 4.266 percentage points, of which 2.884 and 2.785 points correspond to between-genus error reductions. The fixed-loss ranges for those B growth components exclude zero ([.841,4.715] and [.839,4.807] pp), while corresponding W ranges include zero. The growth of the incremental gain is thus concentrated in the B and cross terms in the original cohort, not an estimated causal environmental effect.

In original adjacent pairs, the mean-probability full model produces only 6.8% of observed mean JS divergence, whereas shared-species realizations produce 92.85% (89.89% from the global prior). In buffered tiles, the exact shared-species full9 expectation is 94.95% of observed squared contrast at 100 km and 69.87% at 1,000 km under the 500-km guard; corresponding ratios for the 1,000-km guard are 95.03% and 69.57%. Incorrect independent-cell draws instead yield approximately 192% and 89% at the first guard endpoints. A stochastic realization does not improve expected squared point prediction; the original full9 expected realized error was 1.988 times the mean prediction error. These comparisons distinguish contrast magnitude from the prediction of individual signed changes.

### 3.4 | Photo-label consistency and matched species selection (Figure 4; Figures S9–S10)

Only 2,555 native-recorded keys are sampling-consensus-single, 97.34% white or yellow; just 74 original cells retain 100 such keys. Agreement80 retains all eight nonbronze labels, albeit with sparse rare categories. The between-genus share of mean Q growth is 83.58% for all nonbronze keys, 90.36% for repeat5, 94.17% for agreement80 and 95.42% for agreement90. On identical memberships of 4,499 repeat5 keys with unique broad modes, 440 labels differ between representations, yet the corresponding shares are 90.52% using the mapped catalogue and 87.58% using observed broad modes. Predominance of B persists across these operational sensitivities.

Selected membership and geography change simultaneously with agreement. Within repeat5, agreement80 keys have more valid photos (median 65 versus 47) but fewer occupied cells (94 versus 108.5) than nonagreement keys. On 3,225 common cells the agreement80 B share is 93.67%, compared with means of 94.72% and 94.40% in support-matched and genus-plus-support-matched references; both central ranges contain the actual value. Mean replacement is about 742 and 85 keys respectively. Thus the greater B share in the selected cohort does not require a measurement-quality explanation; the strict reference has limited exchangeability. Broad-lag residuals also weaken in the selected and reference cohorts.

On 3,305 common cells, buffered genus-only MSE gains for all nonbronze, repeat5 and agreement80 are 31.44%, 23.38% and 20.33%, while full gains are 30.06%, 24.69% and 22.09%. This retains transferable genus information but not a large universal environmental increment. At common tiles, agreement80 full-minus-genus gain changes from +1.25 to -.18 pp between 100 and 1,000 km, whereas all nonbronze changes from +2.57 to +7.74 pp. The repeat5 and agreement80 exact shared-key amplitude ratios also show little decline with lag (agreement80: 104.94% to 99.23%), unlike the broad catalogue.

In the matched-selection prediction design (2,927 common cells), the observed change in incremental gain lies within all three reference ranges (coupled actual -2.12 pp, reference mean -.01; fixed actual targets -2.12 versus -1.41; fixed repeat5 training +.42 versus +1.32). With identical actual targets, full-model MSE is .001752 using agreement80 training versus mean .002128 across the 19 reference trainings; 18 reference trainings have higher loss and one lower. These comparisons suggest that selected training cohorts differ in predictability, but do not isolate label accuracy. They do not establish equivalence of cohorts or a causal reliability effect.

## 4 | Discussion

### 4.1 | Taxonomic organization of categorical trait change

The contraction of composition under aggregation is an algebraic property; its empirical relevance is the extent of cancellation and structure of the remaining contrast. Our results complement established functional beta-diversity work (Villéger et al., 2012, 2013; Ricotta & Pavoine, 2024; Schmera et al., 2026) by examining geographic colour contrasts together with their membership-conditioned expectations and prediction errors. A strict null preserving known distributions and observed stratum counts reproduces most of the growth of squared contrast. Those counts and ranges may already encode the outcomes of ecological sorting and history. The null does not show neutrality, nor does the pooled departure establish a general distance threshold (cf. Siefert et al., 2013).

The dominant arithmetic contribution to distance-related growth is the between-genus component. The result persists across restricted palettes, matched origins, repeated-photo subsets and alternative broad labels for identical keys. It is consistent with geographically structured genus representation contributing to colour biogeography. It is not a phylogenetic decomposition or a pure genus effect: midpoint B depends on local colour vectors and the absent-genus convention. Nor do these categories establish that species with similar colours have equivalent pollination functions.

### 4.2 | Transferable colour information and cohort-dependent environmental gains

The genus-based prediction transfers information from geographically external congeners even after excluding target keys and their matched accepted identities from training. Alternative spatial splits and repeat-agreement cohorts retain cell-composition gains. This is distinct from the observed-count conditional null. In the broad cohort, environmental information provides additional useful prediction at broader lags, predominantly through B and cross error components. However, the matched-selection analyses show that the change of this incremental gain is sensitive to which species enter the analysis. The more defensible conclusion is taxonomic rather than a universal environmental scale rule.

Because prediction uses known species memberships and their range descriptors, it cannot demonstrate that the environment causes genus turnover. The environmental niche analyses support this boundary: within-genus climate positions show associations, while additional conditioned effects are generally limited or design-sensitive; vegetation position and breadth do not show robust additional associations after climate/geographic adjustment. White-specific historical and observation-intensity results and temporal frequency diagnostics are likewise supporting rather than general mechanisms.

### 4.3 | Realized heterogeneity is not point prediction

A mean probability vector is appropriate for squared-error prediction of composition but suppresses realized categorical variation. The shared-species expectation makes clear why sampling labels independently by cell is incorrect. In the broad catalogue the local contrast magnitude is largely reproduced by shared-membership realization, but longer-lag contrasts are underestimated; the latter pattern is not robust in selected repeated-photo cohorts. These ratios do not evaluate the full joint predictive distribution. Remaining discrepancies may reflect imperfect probabilities, dependent traits, changing richness and memberships, or measurement error.

### 4.4 | Measurement, selection and inference boundaries

All labels remain photographic representatives rather than independently authenticated perianth colours or population-level phenotypes. Broad repeated-image agreement can share source images with the catalogue, cannot validate the nine fine categories and does not certify botanical accuracy. Missingness and selection are nonrandom; matching on observed bins only partially equalizes support, and the highly constrained genus reference exchanges few keys. Evaluation of known withheld labels cannot validate imputation for the genuinely unmeasured flora (Johnson et al., 2021). The article does not compare colour-space differences relevant to specific pollinators.

Recorded memberships are not complete assemblage censuses, and regional nativeness does not establish local wildness. Occurrence effort, source-key taxonomic collisions and unequal environmental support remain incompletely resolved. Reused folds, projected lags and changing pair support limit inference. Neither the conditional reference ranges nor fixed-loss tile intervals capture every source of uncertainty. The general aggregation identities apply to deterministic partitions of normalized memberships, but quantitative results for other traits and regions require independent tests.

## 5 | Conclusions

Recorded floral-colour turnover is strongly structured by species membership and the relative representation of genera. Between-genus predominance in the growth of squared contrast persists across operational label and selection sensitivities, and geographically external genus information improves mean composition prediction. Environmental gains and contrast-amplitude calibration are more cohort-dependent. These results provide an empirical connection between taxonomic and categorical trait turnover without claiming independently verified floral colour, universal ecological mechanisms or neutral evolution.

## Figure captions

**Figure 1. Species-to-colour turnover across lags.** (a,c) Mean species and colour total variation for full9 and fixed7. (b,d) Observed/strict-expected membership-normalized squared contrasts, all pairs and common anchor-directions. Shading is marginal 2.5–97.5% permutation quantiles scaled by expected Q/T, not simultaneous confidence bands. Fixed7 removes observed white and bronze keys before membership formation. Lags are projected cardinal offsets; pair support varies.

**Figure 2. Taxonomic decomposition of observed colour contrast.** (a) Mean squared between-genus B, within-genus W and cross components for full9. (b) Shares of growth in mean Q between 100 and 2,000 km, both palettes and supports. The midpoint allocation is arithmetic; cross terms may be negative. Common anchors are 366 fixed origin-direction combinations.

**Figure 3. Buffered geographic prediction in the broad catalogue.** (a) Cell-MSE reductions relative to training global priors in 48 tiles, for genus and full models, full9 and conditional7, both guards. (b) Full9 signed-contrast error reductions at 100–1,000 projected km. (c) Three components of the additional full-over-genus gain on 47 common tiles. Error bars in (a,c) are conditional fixed-loss tile percentile ranges (total in c). These are broad-cohort patterns; Figure 4 tests their sensitivity. Conditional7 recloses predictions rather than selecting target keys using observed colours.

**Figure 4. Repeated-photo consistency and membership selection.** (a) Between-genus share of mean Q growth in six operational label cohorts; catalogue4 and photo-mode4 are alternative broad labels on identical keys. (b) Agreement80 versus the mean and central 95% ranges of 99 matched selections per design on 3,225 common cells. (c) Cell-MSE gains on 38 guarded tiles and 3,305 common cells, with conditional fixed-loss tile-resampling intervals. (d) Change in full-minus-genus signed-contrast gain from 100 to 1,000 km under three training/target designs, on 32 common endpoint tiles drawn from the 35-tile design, with central ranges of 19 matched selections. Symbols in (b,d) share a legend. Ranges in (b,d) are conditional selection-reference quantiles, not confidence intervals. Supports differ across panels. Agreement is broad photographic consistency, not independent phenotype authentication.

## Data accessibility and references

Working source: frozen MOIS analysis records and SHA-locked archives enumerated in the companion Supporting Information/evidence ledger. GBIF.org (1 November 2026) GBIF Occurrence Download, https://doi.org/10.15468/dl.jeesns (citation from the source receipt; publication attribution and access conditions must be checked). No raw photos or private individual records are redistributed. A reviewer-anonymous permanent repository and complete provider citations remain to be prepared.

Selected references: the literature-positioning record MOIS_LITERATURE_POSITIONING_20261204.md documents source-access levels, verified DOI records and remaining full-text limitations. Boyko et al. was checked against indexed preprint metadata and abstract only; full-text and comprehensive bibliography verification remain pending.
- Dalrymple, R. L., et al. (2020). Macroecological patterns in flower colour are shaped by both biotic and abiotic factors. *New Phytologist*, 228, 1972–1985. https://doi.org/10.1111/nph.16737
- Boyko, J., et al. (2026). The global distribution of human-visible flower color diversity. *bioRxiv*, posted 28 October 2026. Preprint. https://doi.org/10.64898/2026.10.26.762001
- Dellinger, A. S., et al. (2026). Does the abiotic environment influence the distribution of flower and fruit colors? *American Journal of Botany*, 113, e70044. https://doi.org/10.1002/ajb2.70044
- Wang, Q., et al. (2022). Evolutionary history and climate conditions constrain the flower colours of woody plants in China. *Journal of Plant Ecology*, 15, 196–207. https://doi.org/10.1093/jpe/rtab083
- Zhang, C., et al. (2026). Biogeographical variation of angiosperm taxonomic traits exhibits a globally consistent structure. *Nature Plants*, 12, 1707–1724. https://doi.org/10.1038/s41477-026-02358-w
- Di Cecco, G. J., et al. (2021). Observing the observers: How participants contribute data to iNaturalist and implications for biodiversity science. *BioScience*, 71, 1179–1188. https://doi.org/10.1093/biosci/biab093
- Koski, M. H., & Galloway, L. F. (2020). Geographic variation in floral color and reflectance correlates with temperature and colonization history. *Frontiers in Plant Science*, 11, 991. https://doi.org/10.3389/fpls.2020.00991
- Villéger, S., Miranda, J. R., Hernandez, D. F., & Mouillot, D. (2012). Low functional β-diversity despite high taxonomic β-diversity among tropical estuarine fish communities. *PLoS ONE*, 7, e40679. https://doi.org/10.1371/journal.pone.0040679
- Villéger, S., Grenouillet, G., & Brosse, S. (2013). Decomposing functional β-diversity reveals that low functional β-diversity is driven by low functional turnover in European fish assemblages. *Global Ecology and Biogeography*, 22, 671–681. https://doi.org/10.1111/geb.12021
- Siefert, A., Ravenscroft, C., Weiser, M. D., & Swenson, N. G. (2013). Functional beta-diversity patterns reveal deterministic community assembly processes in eastern North American trees. *Global Ecology and Biogeography*, 22, 682–691. https://doi.org/10.1111/geb.12030
- Jarzyna, M. A., & Jetz, W. (2018). Taxonomic and functional diversity change is scale dependent. *Nature Communications*, 9, 2565. https://doi.org/10.1038/s41467-018-04889-z
- Lengyel, A., & Botta-Dukát, Z. (2023). A guide to between-community functional dissimilarity measures. *Ecography*, e06718. https://doi.org/10.1111/ecog.06718
- Ricotta, C., & Pavoine, S. (2024). A new look at functional beta diversity. *Ecological Indicators*, 163, 112136. https://doi.org/10.1016/j.ecolind.2024.112136
- Schmera, D., Ricotta, C., & Podani, J. (2026). Novel functional dissimilarity measures bridging species- and trait-based community analyses. *Ecological Modelling*, 514, 111492. https://doi.org/10.1016/j.ecolmodel.2026.111492
- Kitagawa, E. M. (1955). Components of a difference between two rates. *Journal of the American Statistical Association*, 50, 1168–1194. https://doi.org/10.1080/01621459.1955.10501299
- Lepš, J., de Bello, F., Šmilauer, P., & Doležal, J. (2011). Community trait response to environment: disentangling species turnover vs intraspecific trait variability effects. *Ecography*, 34, 856–863. https://doi.org/10.1111/j.1600-0587.2010.06904.x
- Roberts, D. R., et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*, 40, 913–929. https://doi.org/10.1111/ecog.02881
- Johnson, T. F., Isaac, N. J. B., Paviolo, A., & González-Suárez, M. (2021). Handling missing values in trait data. *Global Ecology and Biogeography*, 30, 51–62. https://doi.org/10.1111/geb.13185
- Xiong, Y., et al. (2024). EfficientSAM: Leveraged masked image pretraining for efficient segment anything. *CVPR*, 16111–16121. https://doi.org/10.1109/CVPR52733.2024.01525

The multi-scale turnover analysis, alternative buffered validation and genus decomposition are documented in MOIS_TRAIT_TURNOVER_SCALE_SYNTHESIS_20261204.md and the two v0.5 addenda. The consolidated v0.9 Supporting Information includes the full source and analysis boundaries, source-pinned sensitivity analyses and figure map. The underlying source records and all earlier drafts remain unchanged. The v0.5 evidence index links immutable earlier methods, figure sources, addenda and archive digests. Earlier manuscripts remain unchanged. Full bibliography, source licences, exact environmental product references, authorship/funding declarations and coauthor approval are submission gates. No fictional declarations or journal submission.
