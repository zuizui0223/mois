# MOIS — Species-to-colour turnover across spatial scales
2026-12-04. Source-verified record of the preceding multi-lag analysis and a new aggregate synthesis. Extends v0.4 and its addenda, using only existing MOIS data.

## Sources and support
Verified the original archive MOIS_turnover_across_scales_20261204.zip SHA256 4ff84b40a958f025b889199b489dbf2c0a807c2a0117a1e4711e97f720c7446c and all 14 manifest member digests. Its receipt pins native_pairs.npz b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693, membership-conditioned archive 7401b549358a73213668eb8b56688e1946c15efd7ebab3451cd36fb69858bd6c and four-block prediction archive 6322e3f7cdc73c37f038e3190468992b67c90be5f84a79024af256507cfedc45. Same 34,781 native-recorded source keys, 2,271,852 incidences, 5,389 cells with at least 100 keys. No new original GEOS overlay. Projected EPSG:6933 cardinal lags, not geodesic distance bins. All same-sector horizontal/vertical positive-direction pairs: 6,944 / 5,787 / 4,404 / 3,338 / 1,908 at 100 / 200 / 500 / 1,000 / 2,000 km respectively (22,381 pairs). Fixed anchor-direction sensitivity: 366 combinations with valid endpoints at every lag, counts 37/2/182/55/47/43 in six sectors. The common support is geographically imbalanced. Pairs, anchor cells and species recur. Full9 and fixed7 (remove observed white and bronze keys before forming membership; 11,811 retained, minimum 11 per cell). Fixed7 is not the conditional7 held-out prediction, which instead recloses original nine-category predictions without using observed target labels to select prediction keys.

## Exact map from species composition to categorical trait composition
For normalized equal-species memberships a and b, define d=a-b. L is the one-hot K-by-S label matrix. TV(a,b)=sum |d_s|/2=1-m/max(n_i,n_j), with m shared species keys. By triangle inequality TV(La,Lb)<=TV(a,b). A more explicit identity: for label k let P_k=sum of positive d_s in k and M_k=sum of absolute negative d_s in k. Then TV(a,b)-TV(La,Lb)=sum_k min(P_k,M_k). This is cancellation of opposing species membership changes within a category. The inequality is algebraic and expected for any partition of species, not itself a new ecological finding or proof of functional redundancy. Observed magnitude and departure from a composition-preserving null are empirical.

T=sum d_s^2=1/n_i+1/n_j-2m/(n_i*n_j); Q=||Ld||^2. Under global fixed-count exchangeability, E(Q)=T*N/(N-1)*(1-||p||^2) where N is catalogue size and p its global category frequencies. Under independent observed-count permutations within strata g, let D_g=sum of d_s within g, N_g stratum size, p_g observed hue frequencies, v_g=1-||p_g||^2. E(Q)=||sum_g D_g p_g||^2 + sum_{g:N_g>1} [v_g*N_g/(N_g-1)]*[sum_{s in g}d_s^2-D_g^2/N_g]. Singleton strata contribute deterministic means and zero variance. This separates squared expected composition contrast and finite-count uncertainty. It does not identify causal drivers. Strict strata are genus × original native footprint bands × dominant geographic affinity as in membership-conditioned diversity; observed label counts preserved in target cells' species pool, so this is not prediction of unknown labels. Primary 999 globally synchronized draws for each palette (1,998 total), maxT across five lags in each design.

## Original distance-specific results
| Projected lag km | Pairs | Full9 species TV | Full9 colour TV | Full9 observed/strict Q | Full9 maxT p | Fixed7 observed/strict Q |
|---:|---:|---:|---:|---:|---:|---:|
|100|6944|.467331|.043699|1.016077|.601|1.008512|
|200|5787|.542389|.050189|1.049926|.014|1.037088|
|500|4404|.652056|.060035|1.082119|.010|1.048382|
|1000|3338|.744966|.072376|1.128929|.001|1.054350|
|2000|1908|.830694|.084920|1.113990|.013|1.067943|

Full9 ratio of sums colour TV / species TV .0921–.1022 across all-pair lags; fixed7 .1520–.1671. This is not a causal estimate of functional redundancy. Strict family p across five lags: pooled all-pair full9=.001, fixed7=.021; equal-sector .002/.023; matched-anchor pooled .052/.224, equal-sector .078/.404. Q/T is a membership-normalized squared contrast, not a bounded diversity index. Broad excess is sensitive to support; not a universal distance threshold.

## New aggregate synthesis
Let delta denote 2000 km minus 100 km of the pair-mean Q. Exact identity: delta Q = delta E_global + delta(E_strict - E_global) + delta(Q - E_strict). The three terms are expected increase from known membership geometry plus global label counts, additional expectation from the strict observed-count stratification, and residual. These are nested arithmetic contrasts, not explained variance or causal contributions.

| Palette/cohort | Global expectation | Additional stratified expectation | Residual | Total strict expectation |
|---|---:|---:|---:|---:|
| Full9 all pairs |33.6218%|52.8883%|13.4899%|86.5101%|
| Full9 matched |32.6063%|54.3243%|13.0694%|86.9306%|
| Fixed7 all pairs |48.8292%|42.1848%|8.9860%|91.0140%|
| Fixed7 matched |54.9043%|34.8375%|10.2582%|89.7418%|

New retrospective endpoint diagnostic using stored synchronized draws: change in observed-minus-strict Q/T from 100 to 2000 km (not a fitted distance slope). Eight tests because two palettes, two supports, two weightings; Holm8 as descriptive safeguard. Endpoints already inspected. Full9 all-pair pair-T/sector-equal residual change +.120201/+.109514; adjusted p=.040/.042. Matched +.161223/-.002704, adjusted p=.114/1.000. Fixed7 all-pair +.060898/+.069248, adjusted p=.066/.066; matched +.094870/+.003580, adjusted p=.088/1.000. The equal-sector matched result is essentially zero for both palettes, emphasizing geographic support. Retain original maxT5 as main test; no new independent validation or evidence that residual slope is universal.

## Held-out directional prediction
From the original frozen predictions, full9 full-model gain against zero signed difference rises 15.66% to 37.88% for all pairs (genus 14.19% to 25.15%). On the SAME 366 anchor-directions, full model gain rises 17.62% to 38.28% (genus 15.00% to 26.23%); incremental difference in gains +2.62 to +12.05 percentage points. Conditional7 reclosed predictions matched anchors full gain 18.54% to 31.40% (genus 17.69% to 23.01%); incremental difference +.85 to +8.40 pp. These descriptive contrasts address point prediction, not amplitude under realized categorical draws or conditional observed-count expectations. Models/outer folds were reused, no new fits. Increased prediction gain at long lags persists in matched pooled support but has not been independently tested, and does not identify environmental causes.

## Reproduction and manuscript boundary
Original archive receipt: 614 direct checks and 4,200 independent arithmetic checks (max independent error 1.1879386363489175e-13), 1,998 permutations. New executed aggregate script verified 14 original member hashes and 120 arithmetic comparisons (max 2.220446049250313e-16); no new permutations or source-level refit. New archive MOIS_turnover_synthesis_20261204.zip, SHA256 d3ab42ef8e67fc812a20d10d5a23a75249eae5a12717c69876793fbcea7153ef, 124,150 bytes, 10 manifest members verified. Includes synthesize.py, plot.py, growth/compression/endpoint/prediction tables, receipt, README, FigS7 PNG/SVG. Original FigS6 and source archive preserved. No raw species IDs or occurrence coordinates exported. The photo-derived labels are not independently authenticated; recorded native memberships are not full flora census. All literature comparison limitations of v0.4 remain. Main branch unchanged, no submission.
