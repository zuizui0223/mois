# MOIS — Seasonal photographic colour context and the frequency-dependence hypothesis (2026-11-30 JST)

## Completed empirical analysis (MOIS only)

Follow-up to [heterogeneric colour matching](https://github.com/zuizui0223/mois/blob/c973e30d7d413a36a4c2555026e380efc6d4add9/docs/MOIS_HETEROGENERIC_COLOUR_MATCHING_FREQUENCY_CONTEXT_20261129.md). No Island data, new external traits, photos or occurrence downloads. This tests whether the photographic calendar context of different-genus plants predicts a held-out species' catalogue hue, not reproductive fitness or actual synchronous flowering.

### Frozen sources and coverage

- MOIS canonical observations/climate artifact [12955803563](https://github.com/zuizui0223/mois/actions/runs/41007444495/artifacts/12955803563), ZIP SHA256 66add2828a81a4fafd4def0f542aace00bcaec5a8faca5cd18e26c1ee8aa4593; canonical_observations_climate.csv.gz member SHA256 f033661d76e07898a5c13199a55c5d0ce6e55353daa48b0058c456979e90644c. 1,032,882 distinct observation IDs, 401,703 strict9 successes. Dates are observation dates, not verified flowering dates; there is no independent flowering flag in this table.
- MOIS GBIF source artifact 14166701658, ZIP SHA256 422f6d6489e61c6e57c5d51db614e47f613039781a901e3fd3481c13b2b085c2; fixed 37,104 species photo9 catalogue member SHA256 6ce4ac5289dccfdfce3dae946de3b1617bbc646eba76de75086c59795e5a4603. Unique exact iNaturalist taxon ID match; no synonym imputation.
- Native species-cell data reconstructed from previously pinned MOIS sources and decoder. NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 matches the previous reconstruction; 2,271,852 strict-native species-cell pairs, 34,781 donor species. Alternative region-map replay, not independently rerun original GEOS overlay. Native here is regional WCVP status and documented GBIF species-cell membership, not proof of wild individual.
- MOIS environment artifact 14397855889 ZIP SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6; member SHA256 8bb6b408b76771bdeb3682799e1ff748da833c7a8362906b665480405d65d0df, 12,295 complete environment cells.

Restrict to historical_main strict9 observations (304,668), exact taxon match (283,422), dated 2019–2025 with coordinates (221,753), known original 100-km EPSG:6933 cell (221,752), documented strict-native species-cell membership (90,610 observations; 7,287 distinct species; 2,892 cells). By year 2019–2025: 6099, 9315, 11790, 12732, 15644, 17119, 17911. No attempt to fill unknown dates or colours.

### Analysis design

All responses and background hues are fixed species modal photo9 catalogue labels. Strict9 successful dated photo observations establish temporal presence proxies only. Deduplicate each cell × species × year × calendar month. In each of five deterministic species splits (seed 20261130), train the genus+environment baseline on 60% of the 34,781 native species, calibrate context coefficients on a disjoint 20% of species observed in 2023, evaluate the final 20% of species observed in 2024–2025. No evaluated species in its reference/calibration species set; each evaluated species occurs in only one test fold. Reference photographic context drawn only from 2019–2022 observations of the reference species. Baseline genus prior alpha=5, global pseudo-count 0.5 per hue; modern temperature/log precipitation/NPP/NDVI/log woody AGB and LGM temperature and log-rain differences averaged across known native range cells, training-only scaling; multinomial ridge slopes penalty .01. Species-range environment and catalogue labels are known, including labels derived from overlapping photographic sources; this is a conditional species-label prediction test, not a test on independently validated flower pixels or unknown ranges.

For each focal record, count unique reference species in its 100-km cell across the reference period, or in a circular three-month calendar window (focal month +/- 1). In both cases subtract all reference species in the focal genus. Construct analogous sector-wide annual and three-month contexts using existing six coordinate sectors. Shrink annual counts toward the reference global hue distribution excluding the focal genus, seasonal counts toward annual proportions (strength 5). The primary sample requires >=10 different-genus species in the local seasonal context (median 22; annual median 42). Compare all models on the same support. Context terms are log probability-ratios added to baseline class logits:
- local annual versus reference global;
- sector seasonal versus sector annual;
- local seasonal versus local annual.
Fit scalar coefficients jointly on calibration species with equal species weights and ridge penalty .01. Additional annual-only and sector-season-only models are ablation diagnostics. Test loss is mean species-level log loss, each species weighted equally across its records. Spatial block bootstrap is record-weighted; genus bootstrap averages records within species first. Both condition on fitted predictions, not independent refits. 10,000 bootstrap replicates. This analysis is exploratory, not independently preregistered.

### Results

Primary: 15,829 distinct evaluated species-cell-year-month units, 3,926 species, 1,494 genera, 416 cells. Calibration support 7,460 rows, all five folds fitted. Evaluation coverage is uneven: Americas_N 9,271 rows, Africa_Eurasia_W_N 4,297 (together 85.7% of rows), Americas_S 98, Africa_Eurasia_W_S 243, Asia_Oceania_E_N 265, Asia_Oceania_E_S 1,655. Thus not a representative global co-flowering community test.

| Model | Species-equal logloss | Record-equal logloss |
|---|---:|---:|
| Genus + environment | .9948919920 | .9700873857 |
| + local annual only | .9848063445 | .9588174753 |
| + sector seasonal only | .9894383901 | .9630725234 |
| + local annual and sector seasonal | .9831050605 | .9561599094 |
| + local seasonal (above both) | .9834874780 | .9562499176 |

Added local annual+sector seasonal context improves species-equal loss by .0117869315 (1.185% relative to baseline), genus-resampling 95% interval [.0076802316,.0158269665]. Annual-only improves .0100856475 [.0061785343,.0139633731]; sector-season-only .0054536020 [.0031153781,.0076617069]. These gains are overlapping conditional prediction comparisons, not causal mediation.

Primary local seasonal increment (annual+sector seasonal minus local seasonal model): species-equal gain -.0003824175, genus bootstrap 95% interval [-.0008362525,.0000891117]; row-equal gain -.0000900082, spatial bootstrap (111 blocks) [-.0005796993,.0003420053]. Five calibrated local-season coefficients: -.06622, -.08526, +.03608, -.03000, -.03882. These are predictive coefficients, not selection coefficients. Four negative directions do not establish negative frequency dependence. Unadjusted same-hue proportion among donor heterogeneric species in local season minus annual is -.21928 pp (species equal), descriptive and not a null-based effect.

Sensitivity requiring >=20 different-genus donor species: 8,797 evaluated units, 2,902 species, 175 cells; annual+sector seasonal loss .9755439725, local seasonal .9761615613, gain -.0006175888, genus interval [-.0018024797,.0005927268].

Opposite-calendar comparison restricted to identical support with >=10 donor species in both the matched and six-month-shifted three-month windows: 4,274 units, 1,742 species, 83 cells. Keep the same annual and sector-season predictors, swap only the third local-season feature for a six-month-shifted feature (same model dimension). Species-equal loss .9936524653 for annual+sector seasonal, .9948494940 for local matched season, .9936254863 for opposite season. Matched vs opposite gain -.0012240077, genus interval [-.0038732948,.0014971824]. Neither provides evidence for a special advantage of local matching in time. This is a diagnostic, not a genuine simultaneous-flowering manipulation. Initial exploratory shifted model had an extra predictor; corrected to equal dimension and reran, and only corrected numbers reported.

## Scientific conclusion and next decision

Local annual photographic colour context and broad seasonal context retain small predictive information above the genus+environment model. The extra temporal specificity predicted by a simple same-season frequency mechanism is not supported at this geographic/calendar resolution and support threshold. This does not exclude frequency-dependent selection operating at fine spatial scales, within populations, or on flower abundance and pollinator encounters. The fixed-label species richness context measures neither flower abundance nor verified co-flowering, pollinator behaviour, or fitness; observer and seasonal detection bias remain. The analysis also does not establish negative frequency-dependent selection. Do not use a non-significant or negative prediction increment to rule out a mechanism.

Next informative MOIS-only step: audit the existing flowering-annotated observation subsets and determine whether exact same-cell, short-window, heterogeneric support is sufficient; distinguish observation-level annotation from actual visible open flowers. If insufficient, record a data-support boundary instead of testing an unverified flowering assemblage or repeatedly searching for positive calendar windows. No new sources outside MOIS requested.

## Verification and archive

Actual local execution: 5 folds, 5 converged genus/environment fits, 80 model/subset calibration entries (including baseline entries), 28,900 overlapping evaluated rows across three support subsets. Independent recomputation of all reported mean losses from row outputs, unique evaluation units, one evaluation fold per species, calendar constraints, count support and aggregate coverage passed; maximum mean-loss difference 2.22e-16. The conversation reproducibility ZIP MOIS_seasonal_frequency_20261130.zip (24,187 bytes; SHA256 5145d5ca91f060a59cefa40e4da44c927951164ba1757a2d19f7732c49a05ac6) contains executed preflight.py, seasonal.py and verify.py, aggregate summaries, model coefficients, fold/sector metrics, coverage, verification and manifest. seasonal.py SHA256 f31ebe4cc0efaf350bb05805f99cbe16412f9e9560d40b8c7a6404fb9fa7f7e5. ZIP member hashes checked. Source observation/individual predictions and native species-cell rows not redistributed in the archive. Code and numerical tables are in the conversation ZIP; this commit records the report. No new GitHub Actions run; no main merge; PR #206 remains draft.
