# How taxonomic composition and spatial representation structure global floral-colour diversity

**MOIS integrated Research Article v0.2 | 2 December 2026 | Provisional target: Global Ecology and Biogeography**

Working revision of the assemblage manuscript v0.1. The primary response is the complete nine-category composition and its geographic variation; white-specific analyses are secondary. Colour denotes an operational photographic catalogue category, and species denotes a frozen source species key unless stated otherwise. No new external biological dataset, independent botanical authentication or confirmatory model refit. Not submitted.

## Abstract

**Aim:** The geographic composition of functional traits depends on how species with different traits are distributed. We investigated spatial representation, taxonomic transfer and environmental information across the full visible floral-colour palette.

**Location:** Worldwide terrestrial plant records in equal-area 100-km cells.

**Time period:** Heterogeneous historical occurrences in the 1 November 2026 GBIF snapshot, contemporary and Last Glacial Maximum climate summaries.

**Major taxa studied:** 34,781 native-recorded plant species keys with photographic nine-colour labels.

**Methods:** We compared colour composition across species, spatial incidences and records, decomposed geographic colour variation within and among six coordinate sectors, and evaluated predictions withholding all target-sector species. We contrasted genus, climate, vegetation and historical climate across model combinations and re-evaluated fixed predictions under restricted palettes.

**Results:** Colours differed in their spatial representation and recording intensity. After record-number standardization, some colour classes retained contrasting within-genus recorded footprints. Of the geographic variation in nine-colour composition, 79.7% occurred within sectors, increasing to 85.7% after excluding white and bronze. External congeners reduced nine-colour cell prediction error by 23.4%. The full model reduced error by 43.4%, and by 45.7% in the conditional seven-colour palette, improving all six sectors in the latter comparison. Genus accounted for 92.7% of the species-level predictive gain but 50.5% of the nine-colour assemblage-level gain. Predictive performance varied among hues and historical information depended on the palette.

**Main conclusions:** Colour biogeography reflects the geographic aggregation of species traits and cannot be reduced to the prevalence of one colour. Taxonomic and environmental information contribute differently across scales and palettes, without establishing adaptive advantages or causal mechanisms.

**Keywords:** flower colour; trait biogeography; colour diversity; spatial representation; assemblage composition; taxonomic transfer; community science; rarefaction.

## 1 | Introduction

Flower colour is a conspicuous axis of plant reproductive diversity, relevant to animal interactions, pigmentation and optical properties of floral displays. Geographic floral-colour patterns have been associated with biotic and abiotic conditions (Dalrymple et al., 2020; Koski & Galloway, 2020). An assemblage-level association, however, may arise from the distribution of taxa and their recorded membership of communities even if no species changes its colour. A worldwide frequency of one dominant category is therefore insufficient to characterize the geography of colour diversity. Other colours may have distinct spatial representations, distributions and degrees of predictability.

We distinguish species-level composition, the relative frequencies of recorded species-cell memberships and the composition of occurrence records. These representations weight the same catalogue of traits differently. Spatial incidence is especially relevant to macroecological trait composition: a widespread species contributes its trait to many local assemblages, whereas a species restricted to one area contributes only there. The additional concentration of records among species and locations further changes pooled estimates. Opportunistic biodiversity records are unevenly collected (Di Cecco et al., 2021), so neither incidence nor record intensity is a direct measure of abundance or the number of flowers encountered by pollinators.

A second issue is the geographic scale at which trait composition varies. Broad differences among regional floras may coexist with substantial variation in colour composition among sites within the same large geographic region. Partitioning geographic variation and assessing prediction of entire composition vectors offer complementary views: one describes variation in the observed assemblages, whereas the other tests how much colour information is transferable from taxa and environments outside the target region.

If congeners share colour tendencies, taxonomic information can aid the prediction of species labels. Environmental and historical predictors may have additional value when predicting assemblage composition because species with related traits occupy geographically structured environments. These predictors can also overlap with information in recorded ranges and sampling processes. We therefore ask (1) how all nine colours vary in geographic representation and how much geographic composition variation occurs within versus among broad coordinate sectors; (2) whether colour composition, including the relative proportions among nonwhite categories, can be reconstructed using information from geographically external congeners; and (3) whether predictive gains vary among individual colours, palettes and predictor blocks. We use record-number rarefaction to examine a potential sampling contribution to colour-specific footprint differences. A white-focused historical-climate diagnostic and local temporal aggregation analyses delimit interpretations but are not the principal questions.

## 2 | Materials and methods

### 2.1 | Photographic catalogue and native-recorded assemblages

We used the frozen MOIS catalogue containing 37,104 accepted COLXR/GBIF source keys, each with a representative photo9 category: white, yellow, orange, red, pink, magenta, purple, blue or bronze. The underlying source workflow used flower-like regions detected and segmented from original images (YOLO11/EfficientSAM ROI-v4) and visible-image colour composition. The catalogue includes provisional single-colour, multicolour candidate, sampled multicolour and sampling-consensus-single status classes (22,001, 7,607, 4,810 and 2,686 keys, respectively). A representative category is not a demonstrated species-wide fixed phenotype, a petal reflectance spectrum or a local colour measured at every occurrence. We retain this operational outcome rather than assuming botanical truth.

We joined the catalogue to the existing 1 November 2026 GBIF occurrence snapshot (source receipt and citation in Supporting Information). The source filters required matching accepted species key and binomial, Plantae, presence, valid coordinates, absence of four severe GBIF geospatial flags, and coordinate uncertainty no greater than 50 km if known. There were 396,142,825 retained records, 36,758 keys with usable occurrences and 5,493,931 distinct key-by-cell incidences across the global source frame. We used 100 × 100 km cells in EPSG:6933. A unique exact-name WCVP crosswalk and the frozen TDWG level-3 regional assignment supplied native-status eligibility. We retained the existing strict-native subset, defined by the original geographic assignment and native regional status, not the wildness of individual plants. The original species-key unit was preserved. WCVP supplies status rather than redefining the taxonomic unit: in the native cohort, 468 incidences are excess relative to collapsing multiple source keys to WCVP accepted identities; 242 overlapping taxon-cell groups contain conflicting hue labels. Automatic collapse would require a new phenotype decision.

The strict-native cohort contains 34,781 keys, 2,271,852 distinct incidences, 9,195 nonempty cells and 179,284,871 associated records. The main cell-level evaluation uses the 5,389 cells with at least 100 recorded keys, preserving the original geographic support. This is a documented subset of the flora, not a census; missing keys, colours or incidences are not absences of plants or flowers. The alternative archived native reconstruction reproduces every signed cell-by-colour count and the previous native incidence-file digest; the original polygon overlay has not been independently rerun for this synthesis.

### 2.2 | Representation, geographic diversity and recording intensity

For label h, let Y_ih indicate the catalogue label of species key i, A_ic its recorded native membership of cell c, K_i the number of occupied cells and N_ic its occurrence count in cell c. We compared species prevalence (one vote per key), incidence prevalence (one vote per occupied species-cell pair) and record prevalence (one vote per occurrence record). Ratios of incidence or record prevalence to species prevalence quantify relative spatial or recording representation. These are properties of documented distributions, not differences in population density, fitness or actual floral abundance.

For the 5,389 evaluation cells we mapped every category's local incidence fraction relative to its equal-cell mean, using a common log2 enrichment scale. Zero observed category counts are distinguished from cells outside the evaluation set. No interpolation is used. All maps use the existing EPSG:6933 equal-area grid. We also calculated Shannon entropy H(p) = -sum_h p_h log(p_h), with zero terms set to zero. The effective number of categories is exp(H), not botanical species richness. For each palette, let q_c be the observed incidence proportion vector in cell c, Q the equal-cell mixture of q_c, and Q_r the equal-cell mixture in sector r. With sector weights w_r proportional to their number of cells, the geographic generalized Jensen–Shannon divergence is H(Q) - mean_c H(q_c). It decomposes exactly into within-sector variation [sum_r w_r H(Q_r) - mean_c H(q_c)] and between-sector variation [H(Q) - sum_r w_r H(Q_r)]. We verified the identity independently using weighted Kullback–Leibler divergences. This is a descriptive compositional decomposition, not a significance test, a variance partition of ecological drivers or a measure of species turnover. Its proportions depend on the geographic partition and the sampled cells.

We repeated the calculation for three restricted palettes: excluding white, excluding bronze, and excluding both. Within every palette we reclosed the retained category proportions to sum to one in each original cell. All 5,389 cells have nonzero retained counts, with minima of 21, 80 and 11 source keys in the three restricted palettes, respectively. Reduced palettes are conditional compositions, not equal-sized rarefied flora samples; differences in effective category number across palettes are not direct gains or losses of biological diversity.

Exact between-cell and within-cell reweighting of incidence versus record proportions, and conditional count-density comparisons, follow the earlier MOIS procedure (Supporting Information). All nine representation summaries retain the original cohort and source grain.

### 2.3 | Geographic transfer of nine-colour composition

The six existing coordinate sectors partition Americas, western Africa/Eurasia and eastern Asia/Oceania into northern and southern parts. They are not formal biogeographic realms. In each fold, **all keys recorded in the target sector were withheld from training**, including those also present elsewhere. Training comprised keys recorded in other sectors but absent from the target sector. A globally pooled training-only category probability, with a half-count per hue, was the baseline. The genus prediction combined unique training congeners' counts with five pseudo-observations allocated according to that global prior. Genera without a donor congener reverted to the global prior. Every training key received one vote.

The same 34,781 distinct keys contribute 44,382 species-sector test rows because some keys occur across sectors; these rows are not independent species. For each held-out key we predicted a nine-category probability vector, then averaged these vectors across distinct keys in each recorded target cell. Species log loss measures category prediction; mean squared error (MSE), averaged over the nine proportions, measures cell composition prediction. White MSE and conditional nonwhite composition are secondary outcomes. Target occurrence membership and genus are known predictors; colour labels are withheld. This is transfer of catalogue labels conditional on known geographic distributions, not prediction of previously unobserved assemblages or species ranges.

To assess the role of environment, we used four blocks: genus; modern mean temperature and log annual precipitation; vegetation (net primary productivity, NDVI and woody above-ground biomass); and three-model median LGM-to-present temperature and precipitation change. Continuous covariates are equal-occupied-cell means across the known native-recorded range, using the same 12,295 complete source environmental cells (34,773 native keys with at least one such cell). Missing environment received standardized zero. All standardization and fitting used training species only. The environmental model added multinomial ridge slopes to the log global or genus prior, with penalty 0.01; genus training priors excluded the focal training species. All 16 combinations of four blocks were fitted or evaluated as offset-only models in each of the six folds (84 fitted models and 12 offset-only cases). We assigned baseline-to-full-model loss reduction to blocks using the mean marginal gain across all 24 possible addition orders (Shapley attribution). These allocations are model- and baseline-dependent predictive quantities, not explained variance or causal effects.

We additionally evaluated the previously fitted nine-category predictions within the same three restricted palettes by renormalizing both observed and predicted vectors across the retained categories. Each model was compared with the correspondingly renormalized training-only global prior on the identical 5,389 cells. No model was refitted after removing a category. We report pooled relative MSE reduction, sector-specific performance, and 10,000 fixed-prediction 500-km-block bootstrap resamples (618 blocks). Per-hue MSE is also reported for the original nine-category vectors, relative to that hue's own global-prior error. Such relative gains do not constitute a comparison of absolute prediction precision or causal importance among hues. The same held-out sectors have been inspected in earlier exploratory analyses; these are not new independent validation folds.

### 2.4 | Recorded footprint and historical context

For each of the nine categories versus the remaining categories, we estimated a within-genus contrast in log(1 + recorded occupied cells), with genus-cluster resampling. To standardize record number, the expected number of cells represented by m records sampled without replacement from a key with N records is the sum over cells of [1 - choose(N-N_ic,m)/choose(N,m)]. We used m = 50 (27,715 eligible keys), and 20 and 100 as sensitivities. Contrasts are transformed to relative differences in 1 + expected occupied cells. They are overlapping one-versus-rest contrasts with marginal, not simultaneous, 95% intervals. Record-number rarefaction does not standardize spatial observer effort, and no natural range, niche breadth or dispersal ability can be directly inferred.

The previously fitted footprint, count and historical-climate models are retained as secondary diagnostics. Their same held-out sectors and known-range predictors preclude a fresh confirmatory comparison or causal mediation interpretation. Historical climate and vegetation attribution are also compared across all restricted palettes, using the original four-block model predictions.

### 2.5 | Conditional colour aggregation and mechanism diagnostics

Secondary analyses compare heterogeneric same-colour probabilities to globally synchronized whole-species label permutations within genus, recorded native footprint bands, geographic affinity and coarse range-mean climate strata. The local temporal diagnostic uses the separately screened photographic observations, fixed near and far-date neighbourhoods (same year; <=7 days versus 30–60 days; different genera; 5-km primary radius, 10-km remote sensitivity; minimum 10 or exploratory 5 distinct donor species). Observation-level Flowers annotations and AI image-only visual screening indicate candidate open flowers, not independent botanical authentication. These data do not measure flower abundance, pollinator encounters or reproductive fitness. The source pools, thresholds and null restrictions are specified in the accompanying supplementary evidence map.

## 3 | Results

### 3.1 | Geographic colour composition varies within broad regions (Figure 1; Figure S1)

Relative category representation exhibited contrasting geographic patterns across the nine maps. The equal-cell mixture was 62.04% white, 17.36% yellow, 0.50% orange, 2.08% red, 2.85% pink, 0.91% magenta, 2.50% purple, 3.34% blue and 8.41% bronze. These are mean fractions across the 5,389 eligible cells, not species-pool or record-weighted frequencies. The geographic differences were not confined to the dominant category.

Mean cell Shannon entropy for the full nine-category composition was 1.22835 nats, equivalent to 3.42 effective categories (exp of mean entropy). Entropy of the equal-cell mixture was 1.26545, giving 0.03710 nats of geographic generalized Jensen–Shannon divergence. Within-sector variation accounted for 0.02958 nats (79.74%) and between-sector variation for 0.00752 nats (20.26%). The conditional seven-category composition (without white and bronze) had mean entropy 1.27392 and mixture entropy 1.35355. Its geographic divergence was 0.07963 nats, of which 85.65% was within sectors. Within-sector shares for the other restricted palettes were 85.36% (without white) and 81.44% (without bronze). This indicates that colour composition varies within the large coordinate subdivisions as well as among them. The fraction attributed to sectors is conditional on this specific partition; no test of the causes of local variation is implied.

### 3.2 | Different colours have different spatial representation (Figure 2)

Across the 34,781 native-recorded source keys, colour proportions changed when weighted by spatial membership and then by recording intensity (Table 1).

| Category | Species share (%) | Incidence share (%) | Record share (%) |
|---|---:|---:|---:|
| White | 56.42 | 62.34 | 69.04 |
| Yellow | 17.36 | 17.56 | 18.24 |
| Orange | 0.68 | 0.48 | 0.26 |
| Red | 3.29 | 2.03 | 0.92 |
| Pink | 4.32 | 2.84 | 1.85 |
| Magenta | 1.43 | 0.92 | 0.63 |
| Purple | 3.43 | 2.66 | 2.70 |
| Blue | 3.45 | 3.26 | 2.89 |
| Bronze | 9.62 | 7.92 | 3.47 |

White and yellow were more represented by incidence than by species count, while all seven other categories were less represented. Red's incidence share was approximately 0.62 times its species share, compared with 1.10 for white; blue's corresponding ratio was 0.94. Record weighting accentuated some differences and altered others. These shifts are exact consequences of the recorded joint distribution of category and membership or count. They cannot identify a colour-specific abundance or detection advantage. For example, the previously identified white record enrichment largely diminished under equal-cell and conditional-null comparisons (Supporting Information).

At equal record number (50), within-genus relative footprint contrasts remained negative for red (-6.45%, marginal interval -11.16 to -1.55), pink (-9.44%, -12.74 to -5.95), magenta (-16.10%, -22.45 to -9.47), purple (-4.50%, -8.54 to -0.26) and bronze (-4.73%, -7.05 to -2.36); white and yellow had positive point estimates (+4.59% and +3.40%). Orange and blue had intervals spanning zero. These are overlapping exploratory contrasts, not jointly significant differences among specific pairs of colours. The selected single-colour consensus cohort had limited within-genus support and wide intervals; it does not authenticate these patterns. A biological mechanism such as specialization remains a hypothesis.

### 3.3 | Geographic transfer persists across palettes (Figure 3)

The external-genus model reduced nine-colour cell MSE by 23.36% and species log loss by 7.18% relative to the training-only global prior; both improved in every sector. Centering the predicted and observed vectors within sector reduced the within-sector error component by 24.58%. The full four-block model reduced nine-colour cell MSE from 0.00138492 to 0.00078391 (43.40%). The southern western Africa/Eurasia sector was an exception to the pooled full-model gain.

The gains were not contingent on the dominant categories. In the same cells, the full model reduced conditional nonwhite eight-category MSE by 37.96% (fixed-prediction spatial interval 32.07–43.19%), and conditional seven-category MSE by 45.74% (42.59–48.69%). Both improved in all six sectors. Excluding bronze alone yielded 36.53% improvement (five sectors). Genus-only improvement was 23.96%, 28.04% and 28.47% in the nonwhite, nonbronze and seven-category palettes, respectively, with gains in all sectors for each. These calculations evaluate existing fitted probability vectors, rather than retrained restricted-colour models.

Hue-specific performance varied: the genus model improved pooled errors for all nine labels. Full-model relative gains were +48.06% for white, +30.42% for yellow, +12.04% for orange, +71.35% for red, +39.74% for pink, +17.38% for magenta, +32.37% for purple and +41.51% for bronze. Blue was a notable exception (-27.57%). A negative relative gain does not imply that blue colour lacks an environmental relationship; it indicates that the specified predictors and models did not improve the held-out blue fraction beyond the corresponding baseline.

### 3.4 | Predictive information differs by scale and palette (Figure 4)

Genus accounted for 92.74% of the total species-level log-loss improvement, but 50.50% of nine-colour cell MSE improvement. Modern climate, vegetation and historical climate received 18.73%, 21.92% and 8.85% of the full nine-colour cell-level gain. Conditional nonwhite eight-category allocation was 58.86% genus, 28.43% modern climate, 14.94% vegetation and -2.24% historical climate. Excluding both white and bronze gave 47.29%, 17.26%, 13.83% and 21.62%, respectively. Excluding bronze alone increased the genus allocation to 84.71% and produced negative historical allocation (-16.71%). Thus the relative predictor allocation depends on the evaluation palette as well as on aggregation scale. Negative marginal contributions are retained, not truncated. The overlapping predictors cannot be interpreted as unique causal effects; in the original nine-category model, adding vegetation last worsened cell MSE by 1.80%.

### 3.5 | Secondary mechanism and observation-process diagnostics

The previous white-focused analysis showed that raw footprint and record count produced similar white-fraction prediction gains and that historical climate did not consistently improve prediction once count and rarefied footprint were included. It is retained as one example of how recording and contemporary distributions constrain historical interpretation, not extrapolated to other hues. Heterogeneric same-colour concentration was sensitive to climate conditioning, and the screened near-versus-far-date comparison did not robustly exceed the tested taxonomic and geographic nulls. Neither a universal historical mechanism nor frequency-dependent floral fitness is demonstrated (Supporting Information).

## 4 | Discussion

### 4.1 | A geographic framework for colour diversity rather than a single colour contrast

The main contribution is to separate the representation of colours among species from their representation in space, then examine the complete geographic composition. Categories differ in their recorded spread, and some of these differences persist after equalizing record numbers. It follows that regional colour diversity is not simply a scaled copy of the global catalogue. The representation of red, pink and magenta, for example, is lower in geographic incidences than in the species pool. A potential explanation is variation among taxa in realized niches, history or interaction partners, but the data do not establish those mechanisms. Catalogue quality and taxon-specific recording also remain relevant.

The generalized Jensen–Shannon decomposition shows that geographically broad subdivisions capture only a minority of the observed compositional variation. This matters for the design of trait-biogeographic comparisons: a regional mean can conceal the variation among its documented assemblages. The extent of within-sector variation is an empirical property of these cell distributions, not evidence that local ecological processes outweigh history or dispersal. The restricted palettes confirm that this result is not merely a consequence of the geography of one dominant category.

### 4.2 | Transferable taxonomic signal and environmentally structured assemblages

Congeneric label distributions carry useful information outside the target region even after excluding every target-sector key from training. This supports geographic transfer of taxonomic colour tendencies, not independent molecular phylogenetic conservatism. The much larger relative environmental contribution at assemblage level than at species level suggests that the aggregation of numerous species can reveal geographically structured predictive information that is small at individual-key level.

The conditional palette tests strengthen the scope of this finding: geographic transfer persists among the seven categories after removing both white and bronze from predicted and observed composition vectors. This is important because the photographic bronze category may include ambiguous non-petal structures, and the dominant white category otherwise has substantial numerical leverage. Excluding these categories is a sensitivity analysis and does not validate the remaining labels. Blue's worse full-model prediction is a useful counterexample to a single uniform explanatory rule. Distinct mechanisms, differing taxonomic coverage or differences in photographic measurement could all contribute; independent evaluation is needed before selecting a hue-specific model.

### 4.3 | Environment and history do not have uniform predictive roles

The varying allocation to historical climate across palettes demonstrates why evidence for one colour should not be generalized to all colours. Environmental variables describe known ranges and overlap statistically. The secondary white-specific footprint analysis shows that historical-climate information can disappear or become detrimental after including contemporary range and record descriptors. That result does not imply historical processes are absent, nor that historical predictors lack information for other palettes. Geographic range formation, contemporary environmental sorting and observation processes cannot be separated causally by these conditional predictions.

### 4.4 | Limits and next comparative questions

The primary unit is a photographic representative label attached to a source species key, not a verified flower phenotype at every point. The strict-native status is regional and taxonomic, not a proof of individual wildness. Taxonomic collisions and incomplete colour measurement remain explicit. Rarefaction equalizes numbers of occurrence records, not geographic effort. The six sectors are reused exploratory folds, and the fixed-prediction intervals do not capture model refitting or novel-region uncertainty. The diversity estimates describe sampled category distributions, not total floral diversity of the planet or the colour space perceived by specific pollinators.

Future work should test whether independently validated colour categories differ in environmental niche breadth or geographic occupancy, with explicit spatial effort and taxonomic controls. At present, pollinator-specific selection, flower abundance and reproductive success are not observed. The local temporal diagnostics constrain simple frequency-dependence interpretations without ruling out local interactions. The study's main strength lies in its scale-explicit, full-palette description and conditional transfer framework.

## 5 | Conclusions

The composition of floral-colour labels changes with the geographic representation of species and varies substantially among recorded assemblages within broad geographic sectors. Congeneric information predicts colour composition outside the regions used for training, including the relative composition of the seven remaining categories when white and bronze are excluded. Environmental predictive information varies with scale, palette and hue. These findings provide a framework for the macroecology of floral-colour diversity without identifying a universal colour-specific adaptive advantage.

## Figure captions

**Figure 1.** Nine-category geographic representation across 5,389 recorded native assemblages with at least 100 source species keys. Each panel shows the cell fraction of the indicated label divided by its equal-cell mean, on a common log2 scale (display clipped at 1/8 and 8). Grey denotes zero recorded keys of that hue within an eligible cell; blank space is outside the evaluation set, not inferred botanical absence. EPSG:6933, no interpolation. Panel means are equal-cell fractions.

**Figure 2.** (a) Incidence and record shares relative to species-key share for all nine labels; each species share is normalized to one. (b) One-versus-rest within-genus contrasts in log(1 + occupied cells), transformed to percent, before and after exact 50-record rarefaction. Marginal genus-bootstrap intervals; different eligible cohorts and overlapping contrasts. No simultaneous inference or estimate of true natural range.

**Figure 3.** (a) Palette-specific MSE reduction relative to a training-only global prior; points and fixed-prediction 500-km-block bootstrap intervals. The restricted palettes renormalize existing observed and fitted vectors in the same cells. (b) Per-label MSE gains in the original nine-colour model. (c) Full-model gain by coordinate sector and palette. Negative values indicate increased error. Comparisons are exploratory and reuse the same outer folds.

**Figure 4.** Mean marginal predictive gains (Shapley allocation across 24 addition orders) for species log loss and cell MSE under the full and restricted palettes. Shares sum to 100% including negative contributions. Not causal effects or independent explained variance.

**Figure S1.** Effective numbers of colour categories in the full and conditional seven-category compositions, geographic generalized Jensen–Shannon divergence partition into within- and between-sector terms, and sector-level effective alpha diversity. All are descriptive on the fixed 5,389-cell evaluation set; restricted palettes differ in category number and retained species counts.

## Data accessibility and references

Working source: frozen MOIS analysis records and SHA-locked archives enumerated in the companion Supporting Information/evidence ledger. GBIF.org (1 November 2026) GBIF Occurrence Download, https://doi.org/10.15468/dl.jeesns (citation from the source receipt; publication attribution and access conditions must be checked). No raw photos or private individual records are redistributed. A reviewer-anonymous permanent repository and complete provider citations remain to be prepared.

References carried forward from the October MOIS manuscript, not newly literature-verified in this integration:
- Dalrymple, R. L., et al. (2020). Macroecological patterns in flower colour are shaped by both biotic and abiotic factors. *New Phytologist*, 228, 1972–1985. https://doi.org/10.1111/nph.16737
- Di Cecco, G. J., et al. (2021). Observing the observers: How participants contribute data to iNaturalist and implications for biodiversity science. *BioScience*, 71, 1179–1188. https://doi.org/10.1093/biosci/biab093
- Koski, M. H., & Galloway, L. F. (2020). Geographic variation in floral color and reflectance correlates with temperature and colonization history. *Frontiers in Plant Science*, 11, 991. https://doi.org/10.3389/fpls.2020.00991
- Xiong, Y., et al. (2024). EfficientSAM: Leveraged masked image pretraining for efficient segment anything. *CVPR*, 16111–16121. https://doi.org/10.1109/CVPR52733.2024.01525

The v0.2 figure/evidence package and all-colour result record are additional supporting sources. Full bibliography, source licences, exact environmental product references, authorship/funding declarations and coauthor approval are submission gates. No fictional declarations or journal submission.

