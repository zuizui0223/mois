# MOIS — Exact-neighbourhood review retention and priority143 reconciliation (2026-12-01 JST)

## Executed scope and access blocker

Follow-up to the frozen local coflowering candidates (commit f0df6892fc589a292a92b1be9faa9a1f2e574a72). MOIS existing private review archive SHA256 e25c08d62d0bc15044dbd1b52a33c39dfbe23002acbf849cbe46dedd326003ca; all internal manifest entries matched; priority143 roster SHA256 d65f9c92567edd135a29f9d29fbc495415671d2c6461e3c1d033ff3b3bee3e46. Sorted priority photo-ID set SHA256 8ebafc9796cd9ad16b6901b0ef42216f99a4052ae999c70d38b8f3d60a18ee07. All 143 photo/observation/review IDs unique, and both independently ordered reviewer sheets match the exact roster, with all answer fields empty. No Island or external biological data used.

Attempted to retrieve one existing source medium-image URL using Python requests; DNS resolution failed in the local execution environment. A second web-open attempt on that URL also could not retrieve it. This is not evidence of a deleted or nonflowering photograph; the other 142 URLs have not been tested. **New image pixels obtained: 0; independent botanical labels: 0.** Do not infer floral stage or true hue from prior ROI success. No actual frequency-selection test fitted. No GitHub Actions run.

## Actual neighbourhood retention simulation

Recomputed nominal haversine distances, exact calendar-date differences, same actual year and different-genus membership for all focal observations in the two closed priority/reference pools. Every original donor species count matches the frozen roster. The 143-photo pool contains 47 focal observations / 31 focal species in two 10km cells (35 and 12 focal records); all 143 comprise 49 species and 38 genera. The 767-photo pool contains 359 focal observations / 171 focal species in 24 cells.

Simulate 10,000 replicates for each scale, each assumed acceptance rate and each of two scenarios: independent photo-level acceptance, or perfectly correlated acceptance of all records of a species. Focal observation must pass, and at least ten different-genus donor species with one or more passing observations must remain inside the same original radius/date window. All donors from the complete frozen pool, no additional focal selection. The 100% retention draws exactly reproduce all 47/359 focal counts and 31/171 focal species. These are hypothetical support scenarios, not fitted validation rates, selection effects, or statistical power.

| Assumed retention | 1km/7d independent photo: mean (95% simulation range) | 5km/7d independent photo | 1km/7d species-correlated mean | 5km/7d species-correlated mean |
|---:|---:|---:|---:|---:|
| 50% | 1.6065 (0,10) | 14.9801 (0,35) | .3587 | 5.4475 |
| 70% | 9.9336 (0,23) | 77.3861 (46,111) | 5.7075 | 54.2621 |
| 80% | 18.6531 (6,33) | 142.4665 (104,182) | 14.0475 | 117.8383 |
| 90% | 31.7645 (18,43) | 236.0197 (199,271) | 28.4559 | 219.9318 |
| 100% | 47 | 359 | 47 | 359 |

At assumed 80% retention, mean focal cells are 1.274 vs 13.021 (independent), 1.143 vs 11.703 (species-correlated). The strict 143-photo set is best treated as a feasibility cohort, not a global ecological test; 767 is a larger prospective validation cohort, still geographically selective. Do not choose acceptance rates after seeing hue results.

## Review instrument and gate

Created two standalone private HTML review pages containing exactly the original independently ordered 143 records each; no prior hue, species, coordinates or date. External provider image access attempted only on user action; alternative URL variants and local-image option provided, none prevalidated. Manual labels remain distinct from load success. Pages export/resume exact-schema CSV, guard against changed IDs/URLs and hide hue entry until accessible/open/perianth flags are positive. A source public page may disclose metadata. Reconciliation requires both reviewer tables with the same frozen identities. Distinguish agreement on accessible photo, visible open perianth, clean agreed hue, and single photo9 category without secondary hue. Green/brown/mixed remain independent descriptors. Unknowns are not negatives; inconsistent donor-species colour records are excluded from the single-colour context support. The gate does not verify independence of actual reviewers or prove source-image identity; those require independent review procedure.

Executed checks: blank input yields zero accepted rows; synthetic all-white clean/open agreement yields 143 accepted and exactly 47 original focal observations; photo-ID substitution rejected; definite colour with no open flower rejected; disagreement excluded from hue agreement but not open-perianth agreement. All synthetic labels discarded. Both HTML rosters identical to signed blanks in exact order and JS syntax checks passed. Actual browser image loading/full browser interaction not tested.

Local numerical/code archive MOIS_local_review_gate_20261201.zip SHA256 a10ce3398a90f73be25102dfc4abecc12d3c010bc7b259ae25e0a23b061b380e; private browser archive MOIS_priority143_private_browser_review_20261201.zip SHA256 85e52dea74943f2dc90fb66e7bbb0ec26a62b92c65c3d4e098e22434991d3a13. Every member verified against manifests. The 767-photo support simulation is complete; HTML/reconciliation currently covers only the 143 priority set. No private roster, individual source IDs, coordinates or photo pixels committed to the public repository. This commit records aggregate results and limitations; scripts are in the local archive. No main merge. Next required data are actual photo access and independently recorded review answers, after which rerun the strict support gate.