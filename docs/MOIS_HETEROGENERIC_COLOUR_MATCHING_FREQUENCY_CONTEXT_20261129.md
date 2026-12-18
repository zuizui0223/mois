# MOIS — Frequency-context hypothesis: heterogeneric hue matching and environmental transfer (2026-11-29 JST)

## Actual execution; MOIS-only inputs
User raised frequency-dependent selection. This is a test of a spatial composition signature compatible with frequency-dependent assembly, **not a test of relative fitness as a function of floral frequency**. No Island, external trait data, new image or occurrence acquisition. Previous native reconstruction NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693; 2,271,852 strict-native species-cell pairs, 34,781 species, 18,577 cells, exact signed nine-colour count replay. Same previously integrated GBIF/WCVP status and alternative geographic reconstruction; original GEOS overlay not rerun. Native reference member SHA256 e07c5906c10bc6944189053ee11ef35da6b76f0f93365b74ac0d13f1d71b327e. Existing MOIS environment artifact 14397855889 ZIP SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6; member all_current_GBIF_100km_cells_genus_breadth_entropy_ecology.csv.gz SHA256 8bb6b408b76771bdeb3682799e1ff748da833c7a8362906b665480405d65d0df.

## 1. Heterogeneric colour matching
Each of the 5,389 strict-native 100km cells with >=100 species receives one vote (2,138,770 species-cell pairs). For two distinct species sampled from different genera, same-hue probability = [sum_h choose(n_h,2) - sum_g,h choose(n_gh,2)]/[choose(n,2)-sum_g choose(n_g,2)]. This excludes all within-genus pairs from the statistic, while genus composition is retained in the null. Species frequency is a richness proportion, not flowering-individual abundance, simultaneous bloom, pollinator exposure or reproductive success. Primary full9 and white-fixed conditional nonwhite8 (5,371 cells with >=30 nonwhite species) under previous genus x native footprint width x geographic affinity donor strata, 999 synchronized species-label draws each, seed 20261129. Independent C++ pair counter exactly matched NumPy cell-minus-genus count arithmetic for every cell. White identities held fixed in every white-fixed draw.

| Statistic | Observed | Expected | Excess pp | Two-sided rank p |
|---|---:|---:|---:|---:|
| Different-genus same9 | .4296449809 | .4247866740 | +.485831 | .026 |
| White-white contribution | .3877688150 | .3832253134 | +.454350 | .066 |
| Same nonwhite unconditional contribution | .0418761659 | .0415613605 | +.031481 | .486 |
| White-fixed, conditional same8 | .2920537006 | .2881092580 | +.394444 | .008 |

Full9 mobile species 19,111, strata 3,638; whitefixed mobile 7,124, strata 1,632. The first and fourth tests survive a Holm2 correction restricted to these two outcomes (.026, .016); this is exploratory within the ongoing research, not correction across previous tests. White-white and nonwhite contributions add exactly to full9, not independent discoveries. Fixed-white unconditional same9 excess .046984 pp, p=.014, entirely nonwhite. Conditional same8 has a different denominator.

### Climate-conditioned sensitivity
Add to the same exchange strata two binary bins of native occupied-cell mean present temperature and log1p annual precipitation, using medians 16.92020983 C and 6.66886127 log1p(mm) across native donor species with valid cell environment; missing environmental coverage separate. 34,773/34,781 native donor species have at least one environment cell. All observed cell memberships and response values unchanged. Four possible complete-climate classes; no observed hue used to define cutoffs. This is coarse climate conditioning, not complete environmental matching. Mobility falls to 16,074 species / 3,612 strata full9 and 5,686 / 1,530 whitefixed.

| Statistic | Observed | Expected | Excess pp | p |
|---|---:|---:|---:|---:|
| Same9 | .4296449809 | .4255531990 | +.409178 | .040 |
| White-white | .3877688150 | .3838132584 | +.395556 | .070 |
| Same nonwhite unconditional | .0418761659 | .0417399406 | +.013623 | .714 |
| White-fixed conditional same8 | .2920537006 | .2901868202 | +.186688 | .182 |

Holm2 over full9 and conditional same8 = .080 and .182; neither survives. Direction positive but attenuation and reduced exchangeability preclude a robust environment-independent frequency-selection claim. Do not interpret change in effect as causal explained fraction. Geographic colour aggregation could arise from positive frequency dependence, common habitat filtering, taxonomic structure beyond genus, measurement error, and other processes. Negative frequency dependence may operate locally even if global mean matching is positive.

## 2. Complete earlier taxonomy/environment comparison
Exactly previous six target-region and species holdout sets: 44,382 species-sector rows, 34,781 distinct target species, same 5,389 cells. Target-sector species absent from training entirely. Reproduce earlier global and genus alpha5 baselines to <1e-9. New predictors are species' equal-occupied-native-cell mean values from the signed complete 12,295-cell environment table: present temperature, log1p rainfall, NPP, NDVI, log1p woody AGB, median three-GCM LGM temperature and log-rainfall differences. No hue outcomes used as features. All preprocessing on training species only; 8 native species without environmental coverage receive standardized zero feature vector (no environmental update). Model: regularized multinomial slopes added to log global or genus probabilities, ridge penalty .01 on mean negative log likelihood, no additional intercept. Training priors leave the focal training species out. Fit separately for modern (5 variables) and modern+LGM (7) on each of six splits (24 fits). Actual species labels held out; target native geographic range and environmental summary known. No new regional occurrence prediction, no unseen genus claim.

| Model | Species logloss | 9-hue cell MSE |
|---|---:|---:|
| Global | 1.4060757166 | .0013849156123 |
| Genus | 1.3050648938 | .0010613349247 |
| Modern environment | 1.3960074876 | .0010697727262 |
| Modern + LGM | 1.3972457913 | .0010836409441 |
| Genus + modern | 1.2998790407 | .0008359328591 |
| Genus + modern + LGM | 1.2995886298 | .0007839138760 |

Genus+all environment versus genus: cell MSE decreases 26.14%, species logloss decreases only 0.420%. Versus global, cell MSE decreases 43.40%. Fixed-OOF 20,000 cluster bootstrap (6,416 genera / 618 500km spatial blocks): gain versus genus for all environment .00547626 logloss [.00312289,.00755229]; MSE gain .000277421 [.000244661,.000310718]. LGM increment over genus+modern: cell MSE decreases 6.22%, gain .000052019 [.000032119,.000072159]; species gain .00029041 [-.00092771,.00134193]. Pooled improvement is not universal; western Africa/Eurasia southern sector worsens with environment at cell level. Historical climate differences at current occurrence locations do not identify refugia or past colour transitions. Environmental species covariates derived from known ranges, including target areas; conditional transfer, not novel distribution or experimentally independent evidence. Fixed-prediction bootstraps do not propagate model refits or truly new-region uncertainty. Modern climate and vegetation contribute information at aggregate level; not a causal mediation result and not an estimate of frequency-dependent selection.

## 3. Implication and next step
The user's hypothesis is scientifically meaningful. Positive frequency dependence could concentrate species in locally common colours; negative frequency dependence could favour rare colours. Current species-level, 100km co-occurrence data cannot identify either fitness process directly. In particular, the previous genus transfer improvement alone is not evidence for frequency dependence. Future MOIS-only analysis can evaluate focal hue relative to co-flowering heterogeneric background using existing flowering-date and photo status metadata, with focal genus excluded and training-only context estimates, compared against taxonomy+environment baseline. Photo encounter frequency is still not reproductive success; no causal selection coefficient should be inferred from it. Experimental frequency manipulations and reproductive outcomes would be required for stronger causal tests.

## Reproducibility
Four actual synchronous null models x999 draws (3,996); 24 converged environmental fits, 36 region/model metric rows, 32,334 cell-loss rows. Independent rank/mean/contrast recalculation error 0; exact pair-count crosscheck; environmental pooled losses reweighted from region metrics and checked against cell-loss files. Local reproducibility archive MOIS_frequency_context_20261129.zip (846,008 bytes), SHA256 973973cd504e4606cf3ef85e6906b250840a9b46d90b892e16e06ca4f3c73e2b, contains actual executed Python/C++ code, four draw arrays, aggregate metrics, cell losses, source receipts and manifest; all members validated. No raw species-cell records exported. GitHub commit records report only, local code and outputs in archive; no new Actions run, no main merge. Prior failed streaming invocation was retried synchronously successfully.
