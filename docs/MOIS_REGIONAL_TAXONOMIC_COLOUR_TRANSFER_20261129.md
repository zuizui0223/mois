# MOIS — Predicting regional floral-colour composition from geographically external congeners (2026-11-29 JST)

## Executed empirical result (MOIS only)

Follows the [November 26 regional moisture test](https://github.com/zuizui0223/mois/blob/50c5e1f9b74fc0a01757885afefefc28acdb8d35/docs/MOIS_REGIONAL_DIRECTIONAL_MOISTURE_HETEROGENEITY_20261126.md). No Island traits, new photos, occurrence downloads or other biological data. Re-executed the earlier decoder and native status reconstruction from MOIS_native_beta_null_20261125.zip, SHA256 aa1867ea665a6e95268c6308b29a63a03afe8623a4ccb4ae6bda95e565b0bc23. All previous source gates passed; the resulting native NPZ has exactly the prior SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693. All 18,577 x 9 signed grid counts, 2,271,852 native species-cell pairs, 37,104 source species and 34,781 native donor species were verified, including unique species-cell membership. Catalogue CSV SHA256 6ce4ac5289dccfdfce3dae946de3b1617bbc646eba76de75086c59795e5a4603, native count/coordinate reference CSV SHA256 e07c5906c10bc6944189053ee11ef35da6b76f0f93365b74ac0d13f1d71b327e. The original full GEOS geographic overlay was not independently rerun; this is the same hash-identical previous alternative reconstruction.

## Design and inference

For each of six fixed coordinate sectors, hold out **every species recorded in any strict-native grid of the target sector**, including species also recorded in a training sector. Learn from unique native-recorded species elsewhere that are absent from the target sector's recorded species set. No target-sector species hue enters training. Each species gets one training vote, irrespective of its range or number of records. Test all target species, not only those with congeners in the donor pool. Primary baseline is training-only global nine-hue frequency, with 0.5 pseudocount per category. Primary genus model is (n_genus,hue + 5 p_global,hue)/(n_genus + 5), falling back exactly to global frequencies for an unsupported genus. Alpha=5 fixed before execution; alpha=1,20 and minimum three donor congeners are sensitivity analyses, not tuned models. Genus is allowed to overlap between regions: this is species/region transfer, **not genus-held-out prediction**.

Species-level metrics: categorical logloss, summed multiclass Brier score, accuracy, binary-white Brier. For all target cells with >=100 eligible native species, average the predicted probability vectors across distinct recorded species; compare with observed proportions of the same species. Nine-category MSE averaged over colours, white-only MSE and total variation. All target occurrence membership and genus identities are known: predicting composition conditional on known assemblages, not estimating plant distributions in unobserved regions. Every region and species has a strictly out-of-training prediction, but widespread species can occur in multiple target folds. Pooled species results therefore use species-sector rows, not 44,382 unique species. Report six-sector equal-weight macro sensitivity too. Bootstrap 20,000 genera (cluster all repeated species-fold rows of a genus) or 500km spatial blocks conditional on the fixed predictions, not a refit or novel-region uncertainty interval. These six coordinate sectors are not formal biogeographic realms.

## Primary full9 results

| Sector | Donor species | Held-out species | Held-out with donor congener | Cells >=100 | Species logloss improvement | Cell MSE improvement |
|---|---:|---:|---:|---:|---:|---:|
| Africa_Eurasia_W_N | 28,114 | 6,667 | 4,852 | 992 | 11.02% | 23.30% |
| Africa_Eurasia_W_S | 28,722 | 6,059 | 3,282 | 345 | 3.62% | 6.23% |
| Americas_N | 24,587 | 10,194 | 6,966 | 1,334 | 8.47% | 22.40% |
| Americas_S | 27,405 | 7,376 | 4,666 | 781 | 5.38% | 22.56% |
| Asia_Oceania_E_N | 27,155 | 7,626 | 5,674 | 1,294 | 9.92% | 24.80% |
| Asia_Oceania_E_S | 28,321 | 6,460 | 2,252 | 643 | 3.84% | 26.40% |

Total 44,382 species-sector rows (34,781 distinct species), 27,692 rows have >=1 external congener, 21,927 have >=3. All 5,389 target cells are evaluated once. Donor coverage differs considerably between sectors; the mean cell coverage ranges from 45.07% in Asia_Oceania_E_S to 79.93% in Asia_Oceania_E_N.

| Pooled metric | Global baseline | Genus alpha5 | Gain (relative) |
|---|---:|---:|---:|
| Species logloss | 1.4060757166 | 1.3050648938 | 7.18% |
| Cell nine-hue MSE | .0013849156123 | .0010613349247 | 23.36% |
| Cell white MSE | .0079362333893 | .0061394107265 | 22.64% |
| Cell total variation | .1076699190 | .0939935405 | 12.70% |

Genus cluster bootstrap (6,416 genera): mean species logloss gain +.1010108228, conditional percentile 95% interval [.0833896513,.1194816910]; summed multiclass Brier gain .0403597522 [.0318867611,.0497292373]; white Brier gain .0148135323 [.0115855332,.0182261451]. Cell block bootstrap (618 500km blocks): nine-hue MSE gain .0003235807 [.0002931283,.0003546457]; white MSE gain .0017968227 [.0015605705,.0020372418]; total variation gain .0136763785 [.0127617921,.0145885435]. Six-region equal-weight macro gains are 6.97% for logloss and 22.63% for nine-hue MSE. Both improve in all six sectors. White-only cell MSE improves in five of six, worsens by 24.44% in Africa_Eurasia_W_S. No claim of perfect predictions or independent external replication.

### Regional mean and within-region spatial variation

Exact MSE identity: total = squared region mean error + within-region centered MSE. For the same 5,389 cells, weighted across target sectors:
- Global baseline: .000814742368 mean-error component + .000570173244 within-sector component.
- Genus: .000631308817 + .000430026108.
- Within-sector MSE reduces by **24.58%**, and this component accounts for 43.31% of total MSE gain; remaining gain is reduced regional mean error.

This is an evaluation-only decomposition using observed and predicted regional means after prediction; the means were not used to fit predictions. It demonstrates the gain is not solely an improvement in regional mean composition, but does not imply perfect calibrated mapping or causal mediation by genus.

### Sensitivity (equal sector weight)

| Model or retained cohort | Species logloss gain | Cell MSE gain | Number of sectors improving (species / cell) |
|---|---:|---:|---:|
| Full9 alpha1 | 3.53% | 31.23% | 5/6, 6/6 |
| Full9 alpha5 | 6.97% | 22.63% | 6/6, 6/6 |
| Full9 alpha20 | 6.32% | 12.76% | 6/6, 6/6 |
| Full9 alpha5 min3 donors | 6.35% | 20.03% | 6/6, 5/6 |
| Exclude bronze, 8 categories alpha5 | 8.52% | 26.50% | 6/6, 6/6 |
| Sampling consensus single only, alpha5 | 9.31% | 18.87% | 6/6, 3/5 |

Consensus-only spatial sensitivity has just 74 cells meeting the original >=100 eligible-species threshold (25/22/5/0/10/12 in sector order above), hence not representative. Non-bronze exclusion conditions on the observed hue and consensus restriction on observed measurement status; neither is a prospective classifier for arbitrary unknown species. Do not replace the full9 primary result by the largest sensitivity gain. No photo hue labels are independently botanical-validated.

## Scientific interpretation

Cross-geographic taxonomic information predicts composition in held-out recorded native assemblages even when target species are excluded from training. Combined with the prior conditional null and weak environmental increment results, it motivates treating species/genus composition as a major source of large-scale structure, not a nuisance to be ignored. This is **not** proof that genus accounts for all biological flower-colour differences, that environment has no influence, that taxonomic effects are causal, or that colour is conserved along a known phylogeny. The baseline is global hue frequency, not a fully competitive climate-only or family model. The next distinct analysis is to compare taxonomy-only versus taxonomy plus pre-existing species environment covariates with precisely the same region/species splits and training-only preprocessing; no new external trait database is required. Proposed, not executed yet.

## Reproducibility and output verification

Actual local execution, 90 region x cohort x model metric rows, 5,389 cells (10,778 baseline/genus prediction rows). Independent pandas donor cross-tab and direct per-cell prediction recalculation in 15 fixed cells per region (90 cells) maximum error 2.33e-15; all cell prediction scores and MSE decomposition verified, maximum loss error 1.02e-16. No target species in training; no raw species-cell records or images exported. Archive MOIS_regional_taxonomic_transfer_20261129.zip (1,539,602 bytes), SHA256 c0b9e907f04252fd5062e4ead0ff629252a5c37a1659574cb716175b78dee73a, contains exact executed transfer.py (SHA e0b2c301e6dce76d204bbd0b7324af87088a04344f0d52b1d053e87cf573cd39), verify.py, cell-level predictions, aggregate metrics, coverage, error decomposition, summary and verification JSON, README and manifest. Archive validated member hashes. Code and numerical results provided in conversation ZIP; GitHub commit records this report. No new GitHub Actions execution, no main merge. Draft PR #206 retained.
