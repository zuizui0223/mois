# MOIS — Flowering annotation and local spatiotemporal support audit (2026-11-30 JST)

## Scope and scientific question
Follow-up to the seasonal heterogeneric frequency-context result in PR #206. Does the existing MOIS database contain enough independently identified, flowering-annotated observations of different genera at similar locations and actual dates to test local coflowering colour context? This is a data-support audit, not an estimate of reproductive fitness or frequency-dependent selection. No new images, API queries, Island data, external traits, or new occurrence records. Seven identified archived QA/refill cohorts were audited; this is not a claim of exhaustive flowering-annotation coverage across every repository artifact.

## Sources
All nine frozen source ZIP SHA256s and selected CSV member SHA256s were checked during execution. Full pins in the reproducibility archive.
- 400 seasonal QA: MOIS artifact 12084148144, SHA256 bd173f98df5a07ab8a2c5b1948adf4135bea87731858ec3dc9cd02d2f6e80574.
- 64 Asclepias QA: artifact 12053099092, SHA256 5f0456eafcfe066684c58fe0b9d86712da1c05fd8c711c75498ad8bee3c6c8ec.
- 220 failed-ROI QA: artifact 14113413250, SHA256 48224a2f74a56d3c91f370e1a402e6e730d6294dbab623a5cfd447f7eb37054f.
- 538 QA180: artifact 14335713019, SHA256 de70c24744abe65881877825bcd0c99acc14059afd8ef2f965929c125395f82d.
- 34 H9 rescue: artifact 12126720541, SHA256 851684b64e2abcfba1af90813ec11eb0b0719e3487f9bd696dd39eea050ab36e.
- 48 priority QA: artifact 14541906843, SHA256 a6c96f5e2db118bef282688a237d720362d651a16a611ca01907ad12c5cb0998.
- 46 annotated priority QA: artifact 14635796309, SHA256 c2ae31d6d492ba08b07457ff68dfc39c76870723974383219700d7ec7ed5395e.
- Canonical observation/climate source artifact 12955803563, SHA256 66add2828a81a4fafd4def0f542aace00bcaec5a8faca5cd18e26c1ee8aa4593; 1,032,882 canonical rows, 401,703 strict9 successes.
- GBIF and species photo9 catalogue artifact 14166701658, SHA256 422f6d6489e61c6e57c5d51db614e47f613039781a901e3fd3481c13b2b085c2; 37,104 source species.

## Actual annotation coverage
Positive means an observation-level Flowers annotation is included (including coexisting phenology values where available), or the existing H9 source receipt documents the Flowers 12:13 query. Annotation absence is not nonflowering. Exclude taxon/photo identity discrepancies. Deduplicate across cohorts by the official numeric observation ID, match source taxon and date to canonical photo/observation ID or known UUID alias; do not infer coordinates from species distributions. Conflicting coordinates within a record are unavailable; cross-source conflicts excluded. H9 records have source coordinates. Coordinates are nominal and not all positional uncertainties are available. Exact unique iNaturalist source taxon joins to the frozen photo9 species catalogue. No new native status test. Counts refer to these particular selected QA sources rather than a population prevalence of flowering.

| Archived cohort | Photo rows | Positive links | Identity-eligible positive links | Unique positive observations within cohort | Located + dated + catalogue |
|---|---:|---:|---:|---:|---:|
| 400 season QA | 400 | 56 | 56 | 56 | 9 |
| 64 Asclepias QA | 64 | 2 | 2 | 2 | 2 |
| 220 failed ROI QA | 220 | 119 | 119 | 110 | 0 |
| 538 QA180 | 538 | 221 | 218 | 214 | 185 |
| 34 H9 rescue | 34 | 34 | 34 | 34 | 0 |
| 48 priority QA | 48 | 5 | 5 | 5 | 0 |
| 46 annotated priority QA | 46 | 46 | 46 | 46 | 6 |

Total 1,350 source photo rows, 483 positive links, 480 eligible links, **467 unique positive observation IDs**, 280 nominal taxa. Among these, 346 have dates and coordinates, 314 have a catalogue label, 202 have both (133 catalogue species, 120 genera). 312 unique observations matched canonical records; 37 matched observations have a strict9 canonical measurement, 34 have strict9 on the exact annotated photo and a catalogue label plus date/coordinates. Independent botanical open-flower confirmation: 0. The source QA cohorts were not sampled as local coflowering assemblages.

## Local support
Compute unordered different-genus observation pairs, same actual calendar year, nominal great-circle distance and absolute observation-date difference. The 202 located dated catalogue-matched observations give 1 pair within 1 km/7 days, 2 within 10 km/15 days, 2 within 25 km/30 days and 4 within 100 km/30 days. All pairs in the stricter 34 exact-photo strict9 cohort are zero at every tested distance (1,10,25,50,100 km) and date window (7,15,30 days). No focal observation has ten different-genus reference species; maximum one in the 202 cohort. No colour frequency coefficient or selection test fitted. This is insufficient support, not a null effect or evidence against frequency dependence.

## Candidate support in existing larger photographic database
Separate descriptive preflight from the frozen historical_main cohort of canonical strict9 photos: 304,668 observations; exact unique catalogue taxon match 283,422; 2019–2025 dated, located 221,753 observations / 10,299 species. No independent flowering flags, no native re-filter. Project to EPSG:6933; use fixed grid cells and 15/30-day within-calendar-year bins, deduplicate species within each cell-time unit. Count a focal species-cell-period as eligible if at least ten distinct species of other genera appear in the same cell-period. Grid membership is not a radial distance threshold; actual coflowering and common pollinators remain unknown.

| Grid (km) | Days | Eligible species-cell-time units | Candidate observations | Distinct species | Eligible cell-periods | Distinct cells |
|---:|---:|---:|---:|---:|---:|---:|
|10|15|479|585|306|40|24|
|10|30|1199|1493|600|90|53|
|25|15|2712|3134|1224|208|102|
|25|30|7152|8443|2229|507|193|
|50|15|9758|11479|2675|655|185|
|50|30|20247|24192|4008|1293|347|
|100|15|25042|29278|4235|1568|287|
|100|30|48255|57305|5414|2841|475|

The 585 historical 10-km/15-day observations are a bounded priority candidate pool for reviewing existing pixels and recovering existing annotation evidence, before any new acquisition. They are not an independently confirmed coflowering sample; attrition is expected, and representation and positional precision remain uncertain. No list of individual observation IDs or new acquisition queue was committed. Existing selection criteria are reproducible from the signed sources. If further work is permitted, first freeze candidate identities and evaluate actual floral organs and timing, then recompute support, rather than fitting a selection model to two nominal pairs.

## Verification and preservation
Actually executed two local scripts. All nine ZIP and selected member SHA256 checks passed, aggregate coverage consistency, monotonic pair-count checks, all exact-photo pair counts zero and candidate year sums verified. Archive MOIS_flowering_annotation_support_20261130.zip (12,203 bytes), SHA256 85ecb8c280b1045c7180e5d86c276203821d5006d0b7b166a50aeb937cdf9045. Executed audit.py SHA256 5e9d24cc6cce86417aa4707d0de8d2049f301e37e738c3cc2edac241b380bc9d; candidate_support.py SHA256 87130ae96e2175849a840d6787c1ac62533b974e8e2b8d23ab1af2c59e3f1ddc. Archive contains aggregate CSVs, code, pinned inputs and verification manifest. No raw identities, coordinates, images or individual observations redistributed. No Actions run, no main merge. The result is a measurement-support boundary for the frequency-dependence hypothesis, not a biological effect.
