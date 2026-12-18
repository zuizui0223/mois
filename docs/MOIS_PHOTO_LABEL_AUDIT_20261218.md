# MOIS photographic label audit | 18 December 2026

## Where the labels come from

The [species-first implementation](https://github.com/zuizui0223/mois/blob/8c2b93c2fff89eba4e37ca81863f10c77d2183a1/scripts/analysis/mois_species_first_palette9.py) accepts strict9 ROI vectors. Its defaults average the nine components within taxon and observation before voting. A vote requires a leading component ≥0.60 and a lead ≥0.20. Known observation IDs vote first. If none vote, classified entries including photo-ID fallbacks can supply the label. Ties use alphabetical order. Consensus requires at least three known observations, all classifiable and unanimous. Secondary colours with ≥2 votes yield sampled multicolour. The mean vector also includes ambiguous entries, so its maximum need not equal the modal vote.

The [bridge](https://github.com/zuizui0223/mois/blob/8c2b93c2fff89eba4e37ca81863f10c77d2183a1/scripts/analysis/mois_gbif_colxr_nine_colour_traits_bridge.py) checks dominant_hue9 against source_hue9. These are upstream code rules. The historical runtime and the original pixels were not replayed here.

## Matched native-recorded keys

Rows count keys once. Equality uses four broad classes excluding bronze. BHL uses explicit petal or corolla evidence. Baseflor uses the frozen BHL-disjoint set. The two directional columns are discordances, with neither source assigned ground truth.

| Source and status | n | Equal | Both white | Photo only white | Text only white | Other mismatch |
|---|---:|---:|---:|---:|---:|---:|
| BHL | 1129 | 700 | 352 | 327 | 31 | 71 |
| BHL_multicolour_candidate | 262 | 153 | 90 | 76 | 8 | 25 |
| BHL_provisional_single | 371 | 219 | 115 | 113 | 15 | 24 |
| BHL_sampled_multicolour | 404 | 256 | 100 | 121 | 7 | 20 |
| BHL_sampling_consensus_single | 92 | 72 | 47 | 17 | 1 | 2 |
| Baseflor | 686 | 455 | 193 | 205 | 8 | 18 |
| Baseflor_multicolour_candidate | 164 | 96 | 45 | 60 | 3 | 5 |
| Baseflor_provisional_single | 135 | 90 | 47 | 40 | 2 | 3 |
| Baseflor_sampled_multicolour | 319 | 216 | 75 | 91 | 2 | 10 |
| Baseflor_sampling_consensus_single | 68 | 53 | 26 | 14 | 1 | 0 |

Among photo-white, text-nonwhite keys, BHL has 158 blue/purple, 91 red/pink and 78 yellow/orange. Baseflor has 54, 96 and 55 respectively. The largest count varies by source. In both, the direction persists among consensus keys, which have restricted colour composition. Differences across statuses are descriptive and confounded by composition.

## Source and alternative aggregation checks

[Verified run](https://github.com/zuizui0223/mois/actions/runs/50252720855) at ebd97a428d8d261bcdeacc1db3ec182c58fba168. All 37,104 original GBIF coverage table keys matched the analysis ENV table on source_hue9 and hue_status. The GBIF receipt records upstream COL-XR ZIP SHA256 abcd3aee766c85a92b86a8f93f8ed696bbe49d0f6cf2f64e5f75b457abf78e6a. The comparison verifies transfer between tables only.

Comparing mean9_top against source_hue9 on the same four-class support excludes 2 BHL and 1 Baseflor keys with unmapped means.

| Source | Paired n | Modal matches | Mean matches | Changed | Resolved | Newly discordant | Photo-only white, modal → mean |
|---|---:|---:|---:|---:|---:|---:|---:|
| BHL |1127|700|697|44|15|18|326 → 333|
| Baseflor |685|454|465|21|15|4|205 → 198|

Median observed_mean_white in photo-only white versus both-white groups was 0.6524 versus 0.7927 for BHL and 0.5704 versus 0.7969 for Baseflor. Even at ≥0.80, 78 of 245 BHL and 30 of 124 Baseflor photo-white keys with that support had nonwhite descriptions. This descriptive threshold is uncalibrated.

Keep the original coding for reproducibility. Report directional disagreement explicitly. Neither vote aggregation nor provisional status alone accounts for the imbalance. Prioritize blinded organ-level reannotation of high-white discordances with matched concordant controls, recording petal boundaries, other organs, background, exposure and within-taxon variation. These mechanisms have not been distinguished. No climate model was reestimated here.
