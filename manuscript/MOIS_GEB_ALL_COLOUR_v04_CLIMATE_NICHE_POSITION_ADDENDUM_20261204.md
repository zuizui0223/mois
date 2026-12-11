# MOIS v0.4 supporting addendum — Recorded climate position across nine colours
2026-12-04. Continuation of the climate-breadth addendum at 4b2ccb17fdefba5b984f250c4fb101ea2cac9898. Proposed S2h and Figure S4. Main manuscript and all prior results preserved.

## Inputs and analysis
Only existing MOIS data. Reconstructed exact native NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103, with the prior alternative Parquet decoder and TDWG region map; all signed cell counts match, no fresh original GEOS overlay. Environment archive SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Prior breadth archive SHA256 3ebe7242e5720151b0345e7fd7cc707e7b77fa382bdab48a199d5226cf4b0d57 and all 12 manifest members verified. Identical primary 23,231 source keys, 5,284 genera, >=10 complete occupied cells, >=80% coverage, >=50 complete-cell records. Same prior complete environmental mask, 12,295 cells. Source totals 34,781 native-recorded keys, 2,271,852 incidences, 179,284,871 records. All cohort, per-hue and strict-null mobility counts reproduce the breadth analysis.

Outcomes are equal-occupied-cell mean temperature and mean log(1+annual precipitation), standardized over the fixed environmental cell frame (SD 12.3921064 C and .9051176 log units). Genus-only fixed-effect contrasts (each hue versus others) are descriptive coefficients; permutation scores compare mean genus-demeaned outcomes with fixed counts within genus. Primary geography-conditioned scores compare mean residuals after hue-blind least squares on genus, log RMS chord spread, log native recorded footprint, log native records, mean Cartesian geographic centroid on the unit sphere, mean absolute latitude, coverage, quadratic terms for the first seven standardized continuous covariates, spread x centroid/absolute latitude interactions and dominant geographic affinity. No climate position covariates in nuisance fit. Conditional permutations preserve observed counts within genus x native footprint band x geographic affinity x record-count bin, exactly as breadth analysis. Scores and FE coefficients have different weighting; do not interpret attenuation as a causal mediation fraction. Two primary comparison families of 18 hue-axis scores, each 1,999 synchronized permutations; four sensitivity cohorts 999 each; maxT within cohort. Geography-conditioned family is the primary additional-position test; genus-only is a less-conditioned reference. No across-cohort/project-wide correction, independent confirmation or equivalence test.

## Results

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

## Interpretation
Compared with the prior breadth diagnostics (primary joint p=.3195), the observed climatic centroids show clearer within-genus associations, but their additional association after geography conditioning is small and sensitive to design. This is consistent with colour-related geographic sorting being encoded in known species distributions, rather than demonstrating fundamental niche preferences, local climatic selection or independent effects of pigments. Geography controls can remove part of the biological signal itself; the analysis cannot identify which historical or ecological mechanism produced these distributions. Label authentication, geographic effort, coarse gridding, taxonomic collisions and low consensus cohort mobility remain constraints. No claim of equality of fundamental niche widths or positions. Keep all-colour trait aggregation and held-out transfer as the main story; this is a supporting diagnostic.

## Outputs
Actual local execution, 7,994 synchronized label permutations, seed 20261204. Independent relational source join and species means, both primary null expectations/variances, all permutation ranks, and prior cohort/mobility counts verified. 1,256 independent numerical checks, maximum absolute discrepancy 4.774847e-12; 1,440 direct mean checks, zero discrepancy. Figure S4: genus-only FE coefficients and geography-conditioned residual excess relative to marginal 95% null quantiles. Footnote layout corrected and figure visually checked. Reproduction archive MOIS_colour_climate_position_20261204.zip (1,213,000 bytes), SHA256 16e92dc9ed7c87438bd565010669fa1ad1d6d26cc3f3c0a597a2614442e0c77a, 12 verified manifest members. Executed analysis.py SHA256 be4f11ac7729a0775ce2fd75ef1e04401a3aa59d6404922f91265f9efe31f8fe; verify.py b42fac3064f3b37e091e1dee2c26bb090b9f1b9b0fe5b6572e2e1aceb7837602. Aggregate CSVs, null arrays, receipts, source-pinned code and PNG/SVG included; no raw species identities, coordinates, pixels or outside biological data. No independent CI rerun, new predictive fit, main merge or submission.
