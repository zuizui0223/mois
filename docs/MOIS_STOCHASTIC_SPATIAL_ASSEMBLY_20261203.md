# MOIS — Shared species, probabilistic means and realized spatial colour contrasts (2026-12-03)

## Reproduction boundary
The preceding conversational stochastic analysis had no durable numerical archive. This is a new, independently seeded reproduction using the exact previous inputs and model specification, not a byte-identical replay of that unarchived simulation. Existing MOIS only. Native NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693; full four-block archive 6322e3f7cdc73c37f038e3190468992b67c90be5f84a79024af256507cfedc45 (all 16 members verified); environment ZIP 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Same alternative native reconstruction, not new original GEOS overlay. Exactly 5,389 cells, 6,944 same-sector edges, 44,382 species-sector test rows. Six existing full-model specifications refitted solely to reconstruct species probabilities; global and genus offsets reconstructed. Every cell/category mean and species log-loss entry for models 0, 1 and 15 matches stored results (maximum absolute difference 9.975e-17). No new predictors, tuning or independent validation folds.

## Realization design
Seed 20261203; 499 categorical draws for each of three models in each of six sectors = 8,982 model-sector realizations. In each draw one source-key colour is sampled from its training-only probability vector and reused across all recorded cells of that key within the target fold. Across folds, overlapping test keys may receive different sampled labels; pooled simulation quantiles combine independent fold draws, not globally coherent simultaneous species outcomes or confidence/posterior intervals. Full9 and three conditional palettes evaluated by reclosing realized counts; no zero retained denominator. Separate 499 globally synchronized label permutations preserve OBSERVED hue counts within genus × footprint breadth (1,2–5,6–20,21–100,101+) × dominant coordinate sector (>=65%, otherwise mixed), holding all incidences fixed. 19,111 exchangeable species in 3,638 mixed strata. This conditional null uses target observed colour counts and is not an unknown-label prediction.

## Adjacent JS amplitude
Ratios of mean simulated JS divergence to mean observed JS divergence, not variance explained or prediction accuracy:

| Palette | Observed JS | Full plug-in mean | Global realization | Genus realization | Full realization | Conditional null |
|---|---:|---:|---:|---:|---:|---:|
| Nine | .004093 | .0002784 | 89.89% | 91.97% | 92.85% | 98.35% |
| No white | .009544 | .0005326 | 78.46% | 81.03% | 83.78% | 97.78% |
| No bronze | .003935 | .0002617 | 91.72% | 94.13% | 94.10% | 98.76% |
| Seven | .010741 | .0005353 | 78.19% | 81.85% | 82.75% | 98.81% |

Full-model mean JS conditional simulation quantiles: nine .003673–.003914; seven .008441–.009362. Observed above all 499 pooled draws for each. Conditional null: nine .003928–.004126, seven .010215–.011040; observed lies inside both. These are descriptive conditional distribution diagnostics with reused folds, not causal tests or evidence of equivalence. Even the global-prior realizations reproduce most mean adjacent JS magnitude on the known assemblages. The gain from genus/environment is modest for this scalar calibration endpoint, although their mean-composition accuracy is better. Mean realized entropy remains too high: full9 observed/plugin/realization 1.228349/1.369997/1.354459 nats; seven 1.273920/1.422885/1.387768. Conditional-null entropy means 1.242182 and 1.296063, respectively. Recovery of adjacent contrast does not establish calibration of the whole joint distribution.

## Exact shared-species variance identity (full9)
Let w_cs be the known species incidence weight in cell c (1/n_c if present, 0 otherwise). Z_s is an independent categorical one-hot variable with probability p_s, sampled once per key. For edge (i,j), d_s = w_is-w_js. With K=9:
E[||sum_s d_s Z_s||²/K] = ||sum_s d_s p_s||²/K + sum_s d_s²(1-||p_s||²)/K.
For independent draws in each cell, replace d_s² in the variance term by w_is²+w_js². Exact expected squared point error of a shared-species realization against the fixed observed difference equals squared error of the mean prediction plus the same nonnegative variance term. Thus a stochastic realization does not improve expected squared point prediction. The identity applies to full9, not directly to random-denominator reclosed palettes.

| Model | Observed mean squared contrast | Plug-in contrast | Shared-species variance | Expected realized contrast | Independent-cell expected contrast |
|---|---:|---:|---:|---:|---:|
| Global | .000252465988 | ~0 | .000234722617 | .000234722617 | .000520382270 |
| Genus | .000252465988 | .000025370718 | .000214966221 | .000240336939 | .000500142033 |
| Full | .000252465988 | .000029110769 | .000210423088 | .000239533856 | .000492232282 |

Full: plug-in 11.53%, shared 94.88%, independent-cell 194.97% of observed squared contrast. Species sharing reduces conditional variance by 54.56% relative to the independent-cell construction. Full mean squared point-prediction error .000212929068; expected realized error .000423352156 (1.988 times larger). Analytic expectations agree with MC estimates to at most 0.412 Monte Carlo standard errors. Independently calculated first/last realization statistics agree for all models, sectors, palettes; no denominator failure.

## Interpretation and manuscript change
Distinguish predictability of the conditional mean, calibration of the magnitude of variation, and accuracy for particular adjacent pairs. Known species membership and turnover are already biological/geographical information; label draws are a model of uncertainty about fixed catalogue labels, NOT time-varying flower colour, evolutionary neutrality or a mechanistic simulation of natural selection. The previously reported attenuation of plug-in JS is largely accounted for by realized categorical variation on known memberships. Residual contrast and excessive entropy are not fully explained; no claim that omitted local processes are absent. Reused sectors, independent species draws and source photo-label measurement constrain inference. The model may underestimate cross-species covariance. White-specific diagnostics remain secondary. Preserve v0.3 and add v0.4.

## Archive and verification
MOIS_stochastic_assembly_20261203.zip, 1,255,519 bytes, SHA256 4d849f30c5a2b555418077878e23183ffe53ef06e31811627b3a392c7e5da29a; 18 manifest members verified. Includes actual stochastic.py, summarize.py, plot.py, per-fold and globally synchronized aggregate draws, analytic.csv, pooled.csv, sector.csv, receipt.json, and Fig6 PNG/SVG. No raw source-key IDs, locations, images or private records included. No independent CI rerun, external biological database, newly authenticated flower organs, main merge or submission.
