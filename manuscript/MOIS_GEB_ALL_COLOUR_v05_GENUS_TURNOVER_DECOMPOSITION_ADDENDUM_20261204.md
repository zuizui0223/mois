# MOIS v0.5 addendum — Between-genus and within-genus components of colour turnover
2026-12-04. Continuation of the buffered transfer at 7c9aaf0b06972d54d2cf0ca2ad9e8afe0b766bed. Existing MOIS data only; preserve v0.5 main and earlier addenda.

## Exact midpoint decomposition
For cells i,j, let a_g,b_g be the genus masses and p_g,q_g their within-genus colour proportions. Define B=sum_g (a_g-b_g)(p_g+q_g)/2 and W=sum_g (a_g+b_g)(p_g-q_g)/2. If a genus is absent at one endpoint use the present endpoint's hue vector for both, so its within-genus term is zero. The signed colour difference is exactly B+W; its squared norm Q=||B||²+||W||²+2 B·W. The cross term can be negative. B depends on both genus mass and mean local composition; it is not exclusively a genus-level biological mechanism. This midpoint allocation is an arithmetic convention, not an independent variance partition. The linear species weights defining B and W allow the previous exact finite-count permutation expectation to be evaluated separately; expected cross is expected total minus expected squared terms. No new null permutations or component-specific significance tests.

## Observed contrasts and previous strict-null replay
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

## Buffered held-out prediction error decomposition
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

## Verification and archive
Actual local execution: 96 replay fits converged, maximum gradient 6.778892137566304e-7; 200 direct observed formula checks (max 8.951e-16), 560 archived conditional-total replays (max 3.331e-16), 2,292 direct buffered genus checks (max 7.502e-15), 2,292 buffered loss replays (max 1.110e-16), 6,908 aggregate checks (max 3.464e-14). Four 12-tile chunks completed. Archive MOIS_genus_turnover_decomposition_20261204.zip, 577095 bytes, SHA256 d22be686b7dfa5cf868351e81d01dd4d82c4819577f9322994b722bf92b4311e, 27 manifest entries verified. Includes code, aggregate components, growth and residual tables, incremental gains and paired resampling summaries, receipts and Figure S8 PNG/SVG. No raw species identities, occurrence coordinates or pixels. Figure top shows observed and strict expectation components; bottom stacked incremental gain and total conditional intervals. This is a new arithmetic and predictive decomposition on existing data, not new biological data, independent test region, CI rerun or independent flower-organ validation. Preserve main v0.5; addendum is a proposed supporting section and figure, not a submission. The result sharpens the multiscale trait-turnover interpretation; avoid additional ad hoc tests without a defined question. Main branch unchanged.