# MOIS v0.18 — sector-deletion leverage of common-predictor colour transfer (10 December 2026)

**Completed descriptive reanalysis of archived empirical losses.** Frozen parent f6f0ebb8a6af8f3902b13f1ab07ad7b03df67810; input results from [common-predictor decomposition](MOIS_COMMON_PREDICTOR_ERROR_DECOMPOSITION_RESULTS_20261210.md), run 48456345807. No new labels, environmental fit, tree mapping or independent region. This post-v0.18 diagnostic is not preregistered. It asks whether the signs of the existing aggregate gains depend on one evaluation sector; it does not delete that sector from training or refit models. Original v0.18 unchanged.

## Method and reconciliation

All three cohorts, both sources, all three existing model contrasts and both original weighting rules were retained, using all-pairs simplex sector loss rows. For each cohort, remove each represented sector once and recompute pooled-edge or equal-sector MSEs of the target and comparator on the same remaining rows. Gain = 100 × (1 − target MSE / comparator MSE), calculated after aggregation, never by averaging gains. All four losses (level, signed, sector mean bias, centered level) retained. 120 sector rows; 36 full comparisons; 180 sector-deletion comparisons (720 gain values). All 192 full aggregate loss values (3 cohorts × 2 sources × 4 models × 2 weightings × 4 losses) reproduce archived summary values; max absolute discrepancy 0. All 120 level = mean-bias + centered identities replay; max discrepancy 0. Rows in the two weightings and overlapping BHL cohorts are not independent. No interval or p-value is calculated from sector deletion. Exact source receipts pinned to parent:

- [mois_common_predictor_error_decomposition_20261210_explicit_perianth_diagnostics.json](https://github.com/zuizui0223/mois/blob/f6f0ebb8a6af8f3902b13f1ab07ad7b03df67810/results/source_receipts/mois_common_predictor_error_decomposition_20261210_explicit_perianth_diagnostics.json) — Git blob 0b6dd539f74dd22e65663348d0f003835251ec94
- [mois_common_predictor_error_decomposition_20261210_explicit_perianth_summary.json](https://github.com/zuizui0223/mois/blob/f6f0ebb8a6af8f3902b13f1ab07ad7b03df67810/results/source_receipts/mois_common_predictor_error_decomposition_20261210_explicit_perianth_summary.json) — Git blob 76fb76bbf8110dbf67d446d50c944eee984cdf9b
- [mois_common_predictor_error_decomposition_20261210_generic_flower_diagnostics.json](https://github.com/zuizui0223/mois/blob/f6f0ebb8a6af8f3902b13f1ab07ad7b03df67810/results/source_receipts/mois_common_predictor_error_decomposition_20261210_generic_flower_diagnostics.json) — Git blob 7ce7a2a26df7c68aa90cdbe037771eca4eaadd67
- [mois_common_predictor_error_decomposition_20261210_generic_flower_summary.json](https://github.com/zuizui0223/mois/blob/f6f0ebb8a6af8f3902b13f1ab07ad7b03df67810/results/source_receipts/mois_common_predictor_error_decomposition_20261210_generic_flower_summary.json) — Git blob b51b4c31a8946af48c5347507a5a162132934a57
- [mois_common_predictor_error_decomposition_20261210_baseflor_north_diagnostics.json](https://github.com/zuizui0223/mois/blob/f6f0ebb8a6af8f3902b13f1ab07ad7b03df67810/results/source_receipts/mois_common_predictor_error_decomposition_20261210_baseflor_north_diagnostics.json) — Git blob 07be66ff55aa03a755950ab7a491bf4014916448
- [mois_common_predictor_error_decomposition_20261210_baseflor_north_summary.json](https://github.com/zuizui0223/mois/blob/f6f0ebb8a6af8f3902b13f1ab07ad7b03df67810/results/source_receipts/mois_common_predictor_error_decomposition_20261210_baseflor_north_summary.json) — Git blob 834dfe966b56e46458e48fa0c10f24bee5d4b421

## Results

| Cohort | Target | Baseline | Both level & signed gain >0 | Level <0 & signed >0 | Deletion cases |
| --- | --- | --- | --- | --- | --- |
| explicit_perianth | genus | global | 24 | 0 | 24 |
| explicit_perianth | taxonomy_phylogeny | global | 24 | 0 | 24 |
| explicit_perianth | taxonomy_phylogeny | taxonomy_scaled | 10 | 9 | 24 |
| generic_flower | genus | global | 24 | 0 | 24 |
| generic_flower | taxonomy_phylogeny | global | 24 | 0 | 24 |
| generic_flower | taxonomy_phylogeny | taxonomy_scaled | 22 | 2 | 24 |
| baseflor_north | genus | global | 2 | 9 | 12 |
| baseflor_north | taxonomy_phylogeny | global | 12 | 0 | 12 |
| baseflor_north | taxonomy_phylogeny | taxonomy_scaled | 7 | 2 | 12 |

- Both losses improve over the training-global comparator in **60/60** combined taxonomy+branch deletion comparisons; this is stability of observed gains to omitting one evaluation sector, not 60 independent validations. BHL genus/global improves both in 48/48 deletion comparisons; Baseflor genus/global shows negative level and positive signed gains in 9/12, both positive in 2/12, and the opposite signs in 1/12. The latter is pooled photo after excluding sector 4 (+0.93% level, −1.20% signed). In Baseflor, the dissociation is therefore not universal to each sector, source or weighting. Photo: 5/6; botanical text: 4/6.
- Branch increment over variance-scaled taxonomy improves both losses in 39/60 deletion comparisons (strict BHL 10/24, inclusive BHL 22/24, northern Baseflor 7/12), weaker than the whole combined model. No tree-null inference can be obtained by this deletion.
- Northern Baseflor donor counts are 634/24/432 in sectors 0/2/4 (80/3031/837 edges). The genus/global dissociation occurs in two of three sectors per source, but not the same two: photo 0 and 4; text 2 and 4. Combined model vs global has positive signed gains in all six sector/source rows; absolute loss improves in five of six (text sector 0 is −10.43%). Sector donor counts, differing representation and geography are confounded; do not infer causal donor effects.

### Northern Baseflor individual sectors (percent gain)

| Source | Target | Baseline | Sector | Edges | Level | Signed | Mean-bias | Centered |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| photo4 | genus | global | 0 | 80 | -70.157 | 16.589 | -76.908 | 20.309 |
| photo4 | genus | global | 2 | 3031 | 3.825 | -1.419 | 6.280 | -3.639 |
| photo4 | genus | global | 4 | 837 | -15.852 | 11.925 | -22.547 | 5.324 |
| photo4 | taxonomy_phylogeny | global | 0 | 80 | 9.630 | 14.273 | 9.000 | 18.072 |
| photo4 | taxonomy_phylogeny | global | 2 | 3031 | 10.874 | 1.662 | 14.302 | 0.450 |
| photo4 | taxonomy_phylogeny | global | 4 | 837 | 39.444 | 26.321 | 38.298 | 43.068 |
| photo4 | taxonomy_phylogeny | taxonomy_scaled | 0 | 80 | 16.069 | 1.142 | 17.110 | -3.236 |
| photo4 | taxonomy_phylogeny | taxonomy_scaled | 2 | 3031 | -8.870 | -1.160 | -12.016 | -1.412 |
| photo4 | taxonomy_phylogeny | taxonomy_scaled | 4 | 837 | 10.583 | 4.746 | 11.115 | 8.708 |
| external4 | genus | global | 0 | 80 | 10.074 | 4.420 | 10.940 | 4.553 |
| external4 | genus | global | 2 | 3031 | -3.129 | 1.778 | -3.747 | 1.861 |
| external4 | genus | global | 4 | 837 | -2.838 | 10.954 | -6.236 | 4.887 |
| external4 | taxonomy_phylogeny | global | 0 | 80 | -10.434 | 5.527 | -11.847 | -1.421 |
| external4 | taxonomy_phylogeny | global | 2 | 3031 | 21.400 | 11.374 | 22.005 | 16.516 |
| external4 | taxonomy_phylogeny | global | 4 | 837 | 30.789 | 25.710 | 32.933 | 25.915 |
| external4 | taxonomy_phylogeny | taxonomy_scaled | 0 | 80 | 7.847 | 3.055 | 8.362 | 4.055 |
| external4 | taxonomy_phylogeny | taxonomy_scaled | 2 | 3031 | -3.069 | -0.370 | -3.876 | 2.624 |
| external4 | taxonomy_phylogeny | taxonomy_scaled | 4 | 837 | 11.707 | 4.964 | 14.579 | 5.142 |

### All sector deletions: ranges across omissions (%)

| Cohort | Source | Target | Baseline | Weighting | Level range | Signed range | Bias range | Centered range | Both positive | Dissociation |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| explicit_perianth | photo4 | genus | global | pooled_edges | 5.744…14.101 | 3.980…7.576 | -0.449…29.006 | -3.236…11.009 | 6/6 | 0/6 |
| explicit_perianth | photo4 | genus | global | equal_sector | 1.035…21.564 | 3.769…13.593 | -0.350…31.801 | 2.821…12.318 | 6/6 | 0/6 |
| explicit_perianth | photo4 | taxonomy_phylogeny | global | pooled_edges | 10.515…24.924 | 10.353…13.128 | -1.504…34.243 | 11.199…20.736 | 6/6 | 0/6 |
| explicit_perianth | photo4 | taxonomy_phylogeny | global | equal_sector | 5.284…19.554 | 8.780…23.371 | 0.060…17.938 | 12.024…21.659 | 6/6 | 0/6 |
| explicit_perianth | photo4 | taxonomy_phylogeny | taxonomy_scaled | pooled_edges | -3.417…1.661 | 1.008…2.211 | -8.417…0.084 | 1.528…2.780 | 5/6 | 1/6 |
| explicit_perianth | photo4 | taxonomy_phylogeny | taxonomy_scaled | equal_sector | -0.785…2.173 | 0.637…1.547 | -2.420…2.421 | 0.890…1.983 | 3/6 | 3/6 |
| explicit_perianth | external4 | genus | global | pooled_edges | 12.730…17.952 | 6.382…7.880 | 19.199…33.279 | 2.264…10.075 | 6/6 | 0/6 |
| explicit_perianth | external4 | genus | global | equal_sector | 11.625…19.029 | 6.765…7.778 | 15.698…36.415 | 7.032…10.343 | 6/6 | 0/6 |
| explicit_perianth | external4 | taxonomy_phylogeny | global | pooled_edges | 14.754…30.862 | 9.270…13.855 | 5.115…58.825 | -0.508…18.711 | 6/6 | 0/6 |
| explicit_perianth | external4 | taxonomy_phylogeny | global | equal_sector | 13.217…28.654 | 11.605…13.960 | 7.520…54.145 | 7.713…16.775 | 6/6 | 0/6 |
| explicit_perianth | external4 | taxonomy_phylogeny | taxonomy_scaled | pooled_edges | -1.579…0.387 | 0.083…0.938 | -7.398…2.175 | -1.511…1.569 | 2/6 | 4/6 |
| explicit_perianth | external4 | taxonomy_phylogeny | taxonomy_scaled | equal_sector | -4.524…-1.880 | -1.084…0.841 | -7.630…-3.697 | -2.590…0.241 | 0/6 | 1/6 |
| generic_flower | photo4 | genus | global | pooled_edges | 8.002…14.386 | 6.021…8.781 | 6.827…19.003 | 8.049…9.656 | 6/6 | 0/6 |
| generic_flower | photo4 | genus | global | equal_sector | 6.697…12.440 | 4.726…6.577 | 10.221…21.191 | 1.791…7.829 | 6/6 | 0/6 |
| generic_flower | photo4 | taxonomy_phylogeny | global | pooled_edges | 25.494…38.835 | 11.017…19.542 | 25.015…47.532 | 25.955…31.662 | 6/6 | 0/6 |
| generic_flower | photo4 | taxonomy_phylogeny | global | equal_sector | 18.365…27.743 | 10.306…13.735 | 21.448…32.311 | 14.251…23.790 | 6/6 | 0/6 |
| generic_flower | photo4 | taxonomy_phylogeny | taxonomy_scaled | pooled_edges | -1.655…4.871 | 0.952…2.175 | -5.002…5.655 | 1.400…4.597 | 5/6 | 1/6 |
| generic_flower | photo4 | taxonomy_phylogeny | taxonomy_scaled | equal_sector | -1.022…1.240 | 0.695…1.515 | -2.538…0.802 | 0.384…1.949 | 5/6 | 1/6 |
| generic_flower | external4 | genus | global | pooled_edges | 12.337…17.188 | 10.678…11.597 | 9.934…20.039 | 10.303…15.664 | 6/6 | 0/6 |
| generic_flower | external4 | genus | global | equal_sector | 9.119…15.943 | 10.173…12.204 | 5.526…20.422 | 8.761…13.179 | 6/6 | 0/6 |
| generic_flower | external4 | taxonomy_phylogeny | global | pooled_edges | 33.219…43.448 | 21.880…24.474 | 40.123…56.246 | 26.480…31.285 | 6/6 | 0/6 |
| generic_flower | external4 | taxonomy_phylogeny | global | equal_sector | 23.440…34.191 | 22.554…24.874 | 19.446…43.321 | 25.381…28.699 | 6/6 | 0/6 |
| generic_flower | external4 | taxonomy_phylogeny | taxonomy_scaled | pooled_edges | 4.505…6.140 | 3.101…3.846 | 4.052…8.190 | 3.975…5.349 | 6/6 | 0/6 |
| generic_flower | external4 | taxonomy_phylogeny | taxonomy_scaled | equal_sector | 2.748…4.391 | 2.388…3.422 | 1.464…6.693 | 2.066…4.516 | 6/6 | 0/6 |
| baseflor_north | photo4 | genus | global | pooled_edges | -18.960…0.928 | -1.200…12.042 | -26.308…2.288 | -3.368…5.582 | 0/3 | 2/3 |
| baseflor_north | photo4 | genus | global | equal_sector | -41.079…-10.119 | 4.308…12.914 | -48.316…-14.204 | 2.657…7.648 | 0/3 | 3/3 |
| baseflor_north | photo4 | taxonomy_phylogeny | global | pooled_edges | 10.825…37.738 | 1.816…26.019 | 14.047…36.271 | 0.649…42.637 | 3/3 | 0/3 |
| baseflor_north | photo4 | taxonomy_phylogeny | global | equal_sector | 10.119…31.119 | 5.673…23.767 | 10.822…31.354 | 5.777…39.191 | 3/3 | 0/3 |
| baseflor_north | photo4 | taxonomy_phylogeny | taxonomy_scaled | pooled_edges | -7.601…11.066 | -1.135…4.645 | -10.052…11.746 | -1.429…8.447 | 1/3 | 1/3 |
| baseflor_north | photo4 | taxonomy_phylogeny | taxonomy_scaled | equal_sector | 4.124…13.339 | -0.484…3.911 | 3.949…14.422 | -1.885…6.446 | 2/3 | 0/3 |
| baseflor_north | external4 | genus | global | pooled_edges | -3.095…-2.044 | 1.827…10.716 | -4.941…-3.625 | 1.889…4.877 | 0/3 | 3/3 |
| baseflor_north | external4 | genus | global | equal_sector | -3.035…2.412 | 2.872…9.100 | -4.422…1.670 | 2.632…4.809 | 2/3 | 1/3 |
| baseflor_north | external4 | taxonomy_phylogeny | global | pooled_edges | 21.128…28.255 | 11.268…24.973 | 21.724…29.557 | 16.329…25.142 | 3/3 | 0/3 |
| baseflor_north | external4 | taxonomy_phylogeny | global | equal_sector | 13.565…24.429 | 8.955…20.556 | 12.320…24.967 | 11.382…21.861 | 3/3 | 0/3 |
| baseflor_north | external4 | taxonomy_phylogeny | taxonomy_scaled | pooled_edges | -2.923…11.356 | -0.301…4.878 | -3.711…13.880 | 2.643…5.101 | 1/3 | 1/3 |
| baseflor_north | external4 | taxonomy_phylogeny | taxonomy_scaled | equal_sector | 0.632…9.732 | 1.130…4.333 | 0.287…11.035 | 3.098…4.825 | 3/3 | 0/3 |

## Inference for v0.18

The robust claim is **the whole lineage-informed predictor transfers composition information across the represented, selected geographic supports**, and regional level bias can mask variation information. The particular genus-only absolute/signed dissociation is sensitive to source and weighting. Incremental branch benefit and actual-position significance are separate questions. These results do not validate petal colour, true absences, independent distributions, environmental filtering, causal trait evolution or the global six-sector Baseflor HOLD. Do not replace the fixed-loss block ranges or Holm32 tests. No changes to manuscript, previous results or main; this addendum may be used as descriptive SI evidence.

## Machine-readable deletion rows

```csv
cohort,source,target,baseline,weighting,removed_sector,level_gain_pct,signed_gain_pct,mean_bias_gain_pct,centered_gain_pct
explicit_perianth,photo4,genus,global,pooled_edges,0,5.7436638074303659,7.5757944629769032,-0.44907265563665089,11.009489819951469
explicit_perianth,photo4,genus,global,pooled_edges,1,14.100975954821459,5.0346575835693468,29.006440864405349,1.5514925488144038
explicit_perianth,photo4,genus,global,pooled_edges,2,11.896692142546883,3.9801162696293746,23.314662629110394,1.4811648221810469
explicit_perianth,photo4,genus,global,pooled_edges,3,11.350849239582960,4.8789376217302944,22.190741649000266,1.3237062981901970
explicit_perianth,photo4,genus,global,pooled_edges,4,9.9947029228539712,4.1020514323639841,22.243005848029419,-3.2359906180647213
explicit_perianth,photo4,genus,global,pooled_edges,5,11.224185002191911,4.7692166477900759,21.996567926920008,1.2533080746535252
explicit_perianth,photo4,genus,global,equal_sector,0,12.492789943715799,13.592684081784123,12.613508864152411,12.317818870863384
explicit_perianth,photo4,genus,global,equal_sector,1,21.564381036585790,13.395538642742721,31.800777270850102,10.290786368144945
explicit_perianth,photo4,genus,global,equal_sector,2,13.105043836953056,12.232320058844126,16.184732458610473,8.9427918742896466
explicit_perianth,photo4,genus,global,equal_sector,3,14.561618929968246,13.090405847010711,18.490984310101886,9.6314531784701174
explicit_perianth,photo4,genus,global,equal_sector,4,11.901160763975716,12.564704749924937,15.978963699385906,5.4460142268729417
explicit_perianth,photo4,genus,global,equal_sector,5,1.0348384035128055,3.7686354804564282,-0.34954790948538150,2.8205670258269477
explicit_perianth,photo4,taxonomy_phylogeny,global,pooled_edges,0,10.515494940157177,10.352514605954289,-1.5039888807728996,20.735938025181287
explicit_perianth,photo4,taxonomy_phylogeny,global,pooled_edges,1,24.576491967694647,13.128119407138783,34.242551446458727,16.438265232329151
explicit_perianth,photo4,taxonomy_phylogeny,global,pooled_edges,2,24.924142995815501,12.584490605665799,33.642005939665033,16.971666697709519
explicit_perianth,photo4,taxonomy_phylogeny,global,pooled_edges,3,22.538297001886431,12.407343355264477,29.903210820374259,15.725586984132100
explicit_perianth,photo4,taxonomy_phylogeny,global,pooled_edges,4,21.840321464151714,12.624319796363814,31.691393554033997,11.199131687335095
explicit_perianth,photo4,taxonomy_phylogeny,global,pooled_edges,5,22.347069902450045,12.274268002784773,29.613200501296411,15.621566878025551
explicit_perianth,photo4,taxonomy_phylogeny,global,equal_sector,0,9.3367860278314456,21.490209303160334,1.7089206796791712,20.392681646448118
explicit_perianth,photo4,taxonomy_phylogeny,global,equal_sector,1,17.300491487351355,23.371456385785660,13.342781074775779,21.659215200790317
explicit_perianth,photo4,taxonomy_phylogeny,global,equal_sector,2,13.617770357980552,21.064744508331991,9.3630402051760200,19.368111091967823
explicit_perianth,photo4,taxonomy_phylogeny,global,equal_sector,3,19.554129837270086,21.423601856274921,17.937850555368794,21.582071753991215
explicit_perianth,photo4,taxonomy_phylogeny,global,equal_sector,4,11.720514026957618,21.859942417379219,9.8159776416381845,14.735387881141149
explicit_perianth,photo4,taxonomy_phylogeny,global,equal_sector,5,5.2844366817233590,8.7800233951789366,0.059787093788477019,12.023745083675863
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,0,-3.4169718669873950,1.0079083175523085,-8.4166485408950109,1.5278435242731758
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,1,1.6502561683233608,2.0556171405045620,-0.0051471030018346298,2.7171849084920874
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,2,1.6613947406182272,2.2109404417053891,0.083985162505750832,2.7803754123241209
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,3,0.82128365003467652,1.8719349128748064,-1.5156687693144155,2.5473796054373610
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,4,1.0249804024518805,1.8288726525893417,-0.81513399103980699,2.5036540538689200
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,5,0.83811453745187281,1.8840038596467878,-1.4765348028916714,2.5542975669437307
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,0,-0.47592535684271020,0.63680684403000232,-1.2557127695544512,0.88999756616074954
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,1,2.1725748025846925,1.3101576765542466,2.4205865205487398,1.8687287635045791
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,2,0.40354759693079778,0.99706508761457924,-0.31831234433274957,1.4805453022016968
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,3,-0.78543714411216659,0.69266061337182050,-2.4204324880693129,1.2836819724988735
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,4,0.25293449734294926,0.75111731514845292,-0.32604654744070594,1.2075207673592825
explicit_perianth,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,5,-0.46819922827932015,1.5471902307633290,-2.2126196205315862,1.9830131785145255
explicit_perianth,external4,genus,global,pooled_edges,0,12.730066656909599,7.8798852088217792,19.198624747028180,10.074703416303299
explicit_perianth,external4,genus,global,pooled_edges,1,17.952023506042813,6.8540225191179864,33.279328563645137,5.7398449089866350
explicit_perianth,external4,genus,global,pooled_edges,2,15.028580647658462,6.4854269846700170,25.057852335965102,5.9456769319125469
explicit_perianth,external4,genus,global,pooled_edges,3,16.288167635324658,6.8114522066507810,28.725904689409930,5.7762676605019543
explicit_perianth,external4,genus,global,pooled_edges,4,17.713992733406659,6.3816149295714553,30.673994312316765,2.2643969835724920
explicit_perianth,external4,genus,global,pooled_edges,5,16.322414208054902,6.8009218153159186,28.757993784161904,5.7596419636381402
explicit_perianth,external4,genus,global,equal_sector,0,12.647316003210484,7.7783574699635700,16.337039506674710,10.343007435428431
explicit_perianth,external4,genus,global,equal_sector,1,19.028682020214816,7.7571432473185098,36.414659993354007,9.2689512271695520
explicit_perianth,external4,genus,global,equal_sector,2,13.219266064683088,7.4060939216756054,18.590475753509839,9.1903029647723784
explicit_perianth,external4,genus,global,equal_sector,3,11.625445152433889,7.6897131699170451,15.698146182650795,9.0909637581520819
explicit_perianth,external4,genus,global,equal_sector,4,14.746901417516355,7.2416657546556573,22.494885491788217,7.0323365733938275
explicit_perianth,external4,genus,global,equal_sector,5,12.808192989522061,6.7651792607514754,18.023027946163317,7.8244006658488079
explicit_perianth,external4,taxonomy_phylogeny,global,pooled_edges,0,14.753883924824018,13.854622304333908,5.1146240460672399,18.710830123977964
explicit_perianth,external4,taxonomy_phylogeny,global,pooled_edges,1,30.861644481844273,11.424558957305674,58.824839975754649,8.5816979268137139
explicit_perianth,external4,taxonomy_phylogeny,global,pooled_edges,2,28.113119306970958,11.616680648394272,48.344733998209463,9.7905716718478040
explicit_perianth,external4,taxonomy_phylogeny,global,pooled_edges,3,27.052340811871190,11.280674646264444,48.831233544857447,8.6456530859597809
explicit_perianth,external4,taxonomy_phylogeny,global,pooled_edges,4,27.994038179626777,9.2696230360454379,51.903274179103853,-0.50812122445935692
explicit_perianth,external4,taxonomy_phylogeny,global,pooled_edges,5,27.095103848768620,11.316347130072968,48.820661322065320,8.6414311374191541
explicit_perianth,external4,taxonomy_phylogeny,global,equal_sector,0,13.216886803001692,13.745516521374412,7.5198469569657149,16.774805903414236
explicit_perianth,external4,taxonomy_phylogeny,global,equal_sector,1,28.653752989341008,13.709168748555756,54.145039824669425,14.344054825368058
explicit_perianth,external4,taxonomy_phylogeny,global,equal_sector,2,17.652875403235825,13.228320426268292,21.750225027713523,14.579439175491082
explicit_perianth,external4,taxonomy_phylogeny,global,equal_sector,3,14.866283357211696,11.675902286329165,16.622896348621342,13.773126037131112
explicit_perianth,external4,taxonomy_phylogeny,global,equal_sector,4,16.730341231797752,11.605187351513601,25.786959346105441,7.7127868535838973
explicit_perianth,external4,taxonomy_phylogeny,global,equal_sector,5,16.845356265345590,13.959745625488162,19.529630629659579,14.280008352567663
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,0,-1.1674400592159184,0.93821536645308790,-7.3984247698444694,1.5689251001053450
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,1,0.22873238019800457,0.58443011915539911,1.8034456392299836,-0.34876063932109957
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,2,0.38702823262514174,0.51840108499220383,2.1747834523701104,-0.56604571113703095
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,3,-0.39421805117600961,0.48768553809778181,-0.42543323984800541,-0.37944797850704148
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,4,-1.5789508875172276,0.082550714434814765,-1.6980608620669191,-1.5111281152327960
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,5,-0.41010451371383816,0.50683706373020332,-0.49876497941305775,-0.36797158026737886
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,0,-3.6087421993146185,-0.61589735203608775,-7.6303753381216310,-0.99003669472579325
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,1,-1.8799416167727179,-0.47489412648928919,-4.0104900205902183,-1.2566299522808855
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,2,-2.8273413881604759,-0.60218665438636076,-5.0237615632255483,-1.3706023998516947
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,3,-2.1545946890963341,-0.91283413096339139,-3.6968620736359314,-1.2484590295547271
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,4,-4.5242340069132192,-1.0839664555465145,-7.0444986720462177,-2.5902656624407605
explicit_perianth,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,5,-2.6815885748707080,0.84070940156593110,-6.1475998195376969,0.24085248906591250
generic_flower,photo4,genus,global,pooled_edges,0,8.0016725742268378,6.0214658533743641,6.8267973342514887,9.1295395634142125
generic_flower,photo4,genus,global,pooled_edges,1,14.386295713235409,7.8337179320375316,19.002769984415679,9.5785715360492514
generic_flower,photo4,genus,global,pooled_edges,2,13.511656905042614,7.5645047050088117,18.187152985265577,9.6555155653448956
generic_flower,photo4,genus,global,pooled_edges,3,12.757073383127782,7.6905617080060606,15.793353975464408,9.4007370336389506
generic_flower,photo4,genus,global,pooled_edges,4,13.031944960609444,8.7808032833203704,15.905994167474303,8.0491825053751516
generic_flower,photo4,genus,global,pooled_edges,5,12.718068064857080,7.6798760388531173,15.794083834552753,9.3277920063036373
generic_flower,photo4,genus,global,equal_sector,0,6.6972534813257383,4.7260386051751873,10.220519991974763,3.0646568841483535
generic_flower,photo4,genus,global,equal_sector,1,12.439877361970664,5.5716958083536161,21.190794827119785,4.3542977900197677
generic_flower,photo4,genus,global,equal_sector,2,8.8555360020109006,5.3484482578357468,13.943527186512716,4.2200714426463897
generic_flower,photo4,genus,global,equal_sector,3,9.3727485718524406,6.5770765311480961,10.684529719763026,7.8285751003916326
generic_flower,photo4,genus,global,equal_sector,4,8.5495059954174728,5.6078592126804772,13.290198254815166,1.7906648167126615
generic_flower,photo4,genus,global,equal_sector,5,7.8220154378549456,5.5781392205653590,11.308668907560971,4.1074050674557387
generic_flower,photo4,taxonomy_phylogeny,global,pooled_edges,0,25.494491531688880,11.017459780450945,25.014994856558815,25.954802935745423
generic_flower,photo4,taxonomy_phylogeny,global,pooled_edges,1,37.245378994508329,17.116418321631034,42.893050862326866,31.363737077161900
generic_flower,photo4,taxonomy_phylogeny,global,pooled_edges,2,38.834932894975729,16.455524047538862,47.532109764134709,31.661888005538518
generic_flower,photo4,taxonomy_phylogeny,global,pooled_edges,3,36.035753799732504,16.398193108151393,41.229174166871033,30.294892562995290
generic_flower,photo4,taxonomy_phylogeny,global,pooled_edges,4,37.489476034994176,19.542340383076763,42.485291995826678,28.828189323744404
generic_flower,photo4,taxonomy_phylogeny,global,pooled_edges,5,36.145232374419002,16.368107426173061,41.453588875657033,30.294549119243563
generic_flower,photo4,taxonomy_phylogeny,global,equal_sector,0,18.364523874490601,10.305715085572286,21.448062302704408,15.185300512380628
generic_flower,photo4,taxonomy_phylogeny,global,equal_sector,1,25.173338074620155,13.488573654643400,30.149553105903305,20.575467878401543
generic_flower,photo4,taxonomy_phylogeny,global,equal_sector,2,24.189521469681729,12.212184828742888,29.599443683596594,19.260758470266957
generic_flower,photo4,taxonomy_phylogeny,global,equal_sector,3,27.743360936573879,13.735111707169134,31.101766183295211,23.789987847882742
generic_flower,photo4,taxonomy_phylogeny,global,equal_sector,4,23.369454854500805,13.129350187380185,29.765055163991029,14.251198623329241
generic_flower,photo4,taxonomy_phylogeny,global,equal_sector,5,26.356714967395323,11.977658648427148,32.310693405105241,20.013466278641800
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,0,-1.6548994918343940,0.95225775548456459,-5.0016345036497212,1.4003338083469208
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,1,2.5432325802614897,2.1746032538466853,0.64652798079831708,4.1291037018304060
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,2,4.8708290079719330,2.1434955997405192,5.6548536515855901,4.3675936975931640
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,3,2.4983876539544148,1.9081396795264993,0.99978978566515053,3.8548173458366919
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,4,2.8724323215935321,2.0582586766038857,1.6030326260434880,4.5967868680659389
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,5,2.5246655520771433,1.9255024327084924,1.0161008075816325,3.8807594740787210
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,0,-1.0224122966045135,0.69484415123538534,-2.5380410925484043,0.38362236781662729
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,1,0.049887386795477440,1.5147852449791221,-2.1219386999763667,1.7478193504256945
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,2,1.2399400940796723,1.1426829732526733,0.80225893789725999,1.5848901254291725
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,3,0.96240877613548159,1.0154359956519032,0.017287094085471910,1.9487938915244363
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,4,0.28872269583563037,0.93441124853370638,-0.44851133554670852,1.1360583016112535
generic_flower,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,5,0.78817381248350582,1.2174628508294205,-0.42778577046647115,1.8594986992698570
generic_flower,external4,genus,global,pooled_edges,0,15.581496712675612,10.788662340545685,15.497280539129555,15.663704617826779
generic_flower,external4,genus,global,pooled_edges,1,17.188118591762702,11.597191758947123,20.039325086585890,14.092167249546394
generic_flower,external4,genus,global,pooled_edges,2,12.337160099507017,10.813463037592664,9.9344020232429386,14.185072425427393
generic_flower,external4,genus,global,pooled_edges,3,15.514016806446751,10.993320418280961,16.984680920851392,13.831082006174711
generic_flower,external4,genus,global,pooled_edges,4,16.444715305456526,10.678438002466962,19.502464757571591,10.302727005623513
generic_flower,external4,genus,global,pooled_edges,5,15.534429705752828,10.969118901115371,17.044006169512805,13.809158903730678
generic_flower,external4,genus,global,equal_sector,0,11.054766102630687,10.630174180322260,10.029762767726226,12.000089550041737
generic_flower,external4,genus,global,equal_sector,1,15.943017353224864,12.204236904200405,20.421537108265809,12.211551398895804
generic_flower,external4,genus,global,equal_sector,2,9.1194377584095871,10.614161843234937,5.5263465500438258,11.857714168171341
generic_flower,external4,genus,global,equal_sector,3,11.751306296153686,10.465422989101025,10.491629089060927,13.179108128585016
generic_flower,external4,genus,global,equal_sector,4,11.825365811682232,10.487493465901498,13.943916778171195,8.7611218228873522
generic_flower,external4,genus,global,equal_sector,5,11.950059478249131,10.172890394864364,11.953824484763798,11.946167915120965
generic_flower,external4,taxonomy_phylogeny,global,pooled_edges,0,33.218861676812338,21.879530069316043,40.122804829930850,26.479554011758044
generic_flower,external4,taxonomy_phylogeny,global,pooled_edges,1,43.000566633943215,24.312269332403623,56.245741061901569,28.618439060026756
generic_flower,external4,taxonomy_phylogeny,global,pooled_edges,2,37.835232031826237,24.474268144649216,46.352617224746560,31.284684459812041
generic_flower,external4,taxonomy_phylogeny,global,pooled_edges,3,40.093367405808998,23.572619297680554,50.047395471601227,28.702608584181000
generic_flower,external4,taxonomy_phylogeny,global,pooled_edges,4,43.448165168960706,23.042618198522270,51.609201228237701,27.055393695836074
generic_flower,external4,taxonomy_phylogeny,global,pooled_edges,5,40.231361939188574,23.561028963738639,50.231155134197067,28.802758195170995
generic_flower,external4,taxonomy_phylogeny,global,equal_sector,0,23.439999617885256,22.556644973423822,20.604819404158693,26.054783631169943
generic_flower,external4,taxonomy_phylogeny,global,equal_sector,1,34.190599282861612,24.874091694528587,43.321382063560023,26.582905905111108
generic_flower,external4,taxonomy_phylogeny,global,equal_sector,2,24.636116458250655,23.594911430133003,19.445680454819247,28.591721156367644
generic_flower,external4,taxonomy_phylogeny,global,equal_sector,3,29.542214928632404,22.553840588648942,31.979043053447288,26.780152042727668
generic_flower,external4,taxonomy_phylogeny,global,equal_sector,4,28.626975940688592,22.703506779405114,30.871337892871885,25.380760612645194
generic_flower,external4,taxonomy_phylogeny,global,equal_sector,5,30.902214341772073,22.619292529452473,33.033419090216618,28.699371455497825
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,0,4.5048219429925425,3.5490273273339645,5.1624791869447346,3.9754350846759712
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,1,6.1397801216984345,3.6980766264982923,8.1902875791299294,4.7234698491287137
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,2,4.8663765381609210,3.8463947565424039,4.0522764781059761,5.3485868850989826
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,3,5.5078139959731987,3.5919505189473733,6.5053748081174811,4.6925128611381766
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,4,6.1108324233853484,3.1012363716946489,7.4412266585139886,4.2774471851810940
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,5,5.4722538930273235,3.6295932066881198,6.3208659307423805,4.7831628262679615
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,0,2.7721346028892979,2.7190102862007293,3.0296027468078357,2.5158292729201670
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,1,4.3912394602967808,2.9193607108139230,6.6932708859503309,2.8495022193578023
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,2,2.7482190397848827,2.9422152724423278,2.0961670591067127,3.3018875601529274
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,3,4.2865469316094362,2.7725298817016575,5.6169930549149871,2.8444526175246732
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,4,3.3523140885737712,2.3884417067253305,4.2904526173331075,2.0660302007630027
generic_flower,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,5,3.0365425977132876,3.4217939484165183,1.4642865317167186,4.5156004124004223
baseflor_north,photo4,genus,global,pooled_edges,0,-4.0804445643501275,2.9017598162939029,-5.3681644858357913,-0.10215965544990713
baseflor_north,photo4,genus,global,pooled_edges,2,-18.959642961849067,12.042070862537502,-26.307697509891703,5.5824414527937405
baseflor_north,photo4,genus,global,pooled_edges,4,0.92787176865769538,-1.1998069185960469,2.2881774107799346,-3.3683975390130794
baseflor_north,photo4,genus,global,equal_sector,0,-10.118689826236938,7.0442693623930408,-14.204195228652639,2.6568131813882734
baseflor_north,photo4,genus,global,equal_sector,2,-36.942862902517874,12.913645313267397,-46.327892429156449,7.6482484470410617
baseflor_north,photo4,genus,global,equal_sector,4,-41.078530153469586,4.3079620081297616,-48.316159289582487,3.6009346128484276
baseflor_north,photo4,taxonomy_phylogeny,global,pooled_edges,0,22.352268822632603,9.6461752623079651,23.998066419566065,17.267737913589432
baseflor_north,photo4,taxonomy_phylogeny,global,pooled_edges,2,37.738157884894733,26.018712058179826,36.271345358127292,42.637228328236851
baseflor_north,photo4,taxonomy_phylogeny,global,pooled_edges,4,10.825313791556102,1.8156169981838000,14.047363983876371,0.64907477556265247
baseflor_north,photo4,taxonomy_phylogeny,global,equal_sector,0,31.119258986006493,17.301139612142446,31.353718555241773,30.386096589461719
baseflor_north,photo4,taxonomy_phylogeny,global,equal_sector,2,27.865092029559801,23.767360811611017,25.481301616297692,39.191200642225454
baseflor_north,photo4,taxonomy_phylogeny,global,equal_sector,4,10.119011290131786,5.6727316630441944,10.822301162442649,5.7774493670932792
baseflor_north,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,0,-1.9223169431039855,0.46914387874069652,-3.2054559598505561,1.5514802103611336
baseflor_north,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,2,11.065687130718304,4.6448481762590310,11.746057156147071,8.4467286182373318
baseflor_north,photo4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,4,-7.6007489783900040,-1.1352139754826629,-10.051669957302757,-1.4286135988092363
baseflor_north,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,0,4.1241341777615625,2.2639269384673422,3.9493461864456125,4.6591217137085694
baseflor_north,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,2,13.339066178180726,3.9109722460154761,14.422027968969120,6.4457851080728439
baseflor_north,photo4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,4,7.8413394975350155,-0.48387072196700576,9.3229301918796299,-1.8851146479568426
baseflor_north,external4,genus,global,pooled_edges,0,-3.0947882481340727,4.8042260296999206,-3.9791466716296853,2.6686606684931280
baseflor_north,external4,genus,global,pooled_edges,2,-2.0443658343958671,10.715934936484196,-4.9409462846136343,4.8772247732577156
baseflor_north,external4,genus,global,pooled_edges,4,-3.0157695769211346,1.8268091924256269,-3.6254913045947079,1.8892101199936673
baseflor_north,external4,genus,global,equal_sector,0,-3.0348425162031845,7.6555610010199393,-4.4218956309075796,3.5817252471580296
baseflor_north,external4,genus,global,equal_sector,2,2.4123475814499362,9.1002418800614553,1.6704977794211762,4.8088710526623331
baseflor_north,external4,genus,global,equal_sector,4,0.12060863243664732,2.8716691839035580,-0.21067550460314166,2.6316370875789197
baseflor_north,external4,taxonomy_phylogeny,global,pooled_edges,0,22.491119930299053,16.101458632785160,23.022947976463271,19.025145394339869
baseflor_north,external4,taxonomy_phylogeny,global,pooled_edges,2,28.254922998545119,24.973151848996611,29.557453369223396,25.142431515978970
baseflor_north,external4,taxonomy_phylogeny,global,pooled_edges,4,21.127661622051473,11.267519259856639,21.724222754088849,16.328553917990043
baseflor_north,external4,taxonomy_phylogeny,global,equal_sector,0,24.429128709722072,20.555990212165543,24.967432609359797,21.861293209065224
baseflor_north,external4,taxonomy_phylogeny,global,equal_sector,2,14.026446037926100,19.982431300636293,12.319817649034604,19.539657714239635
baseflor_north,external4,taxonomy_phylogeny,global,equal_sector,4,13.565311836938321,8.9548609001314006,13.853376083467051,11.381876413781100
baseflor_north,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,0,-1.3093305214214146,1.2485352182116660,-2.0861388977739370,3.2516269402135811
baseflor_north,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,2,11.355709369648181,4.8778795760297422,13.879838759796304,5.1012940810013729
baseflor_north,external4,taxonomy_phylogeny,taxonomy_scaled,pooled_edges,4,-2.9234892028565440,-0.30072223538430976,-3.7113901742037214,2.6428381253005284
baseflor_north,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,0,1.7876454614740633,2.8944252877536547,1.2913730104025745,3.9985306838323242
baseflor_north,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,2,9.7319346614713425,4.3327015899810917,11.034752867380792,4.8254608850746061
baseflor_north,external4,taxonomy_phylogeny,taxonomy_scaled,equal_sector,4,0.63176475743451643,1.1297464718126315,0.28736315039175064,3.0978887749367301
```
