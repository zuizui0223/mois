# MOIS — Local coflowering candidate freeze and exact-radius support (2026-12-01 JST)

## Completed empirical data-support audit (MOIS only)

Follow-up to the 2026-11-30 annotation support audit (commit 83267b3d85a6684b539058905acb1648d0cd1afa). No new images, observation API requests, external datasets, Island traits, or independent botanical labels. This is a candidate-support result, not a test of frequency-dependent selection.

The historical_main strict9 source was rebuilt from artifact 12955803563 (ZIP SHA256 66add2828a81a4fafd4def0f542aace00bcaec5a8faca5cd18e26c1ee8aa4593) and catalogue 14166701658 (422f6d6489e61c6e57c5d51db614e47f613039781a901e3fd3481c13b2b085c2); previous archive MOIS_flowering_annotation_support_20261130.zip SHA256 85ecb8c280b1045c7180e5d86c276203821d5006d0b7b166a50aeb937cdf9045. The previously integrated native species-cell dataset was reconstructed using the archived decoder and region map, with exact prior NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693, 2,271,852 pairs and zero discrepancies across the signed 18,577 x 9 cell counts. Original full GEOS overlay was not independently repeated. Only documented 100-km GBIF species-cell membership and strict WCVP regional native status are inferred, not native status of individual plants.

## 1. Freeze the previous target and all reference plants

Reproduce 221,753 dated located observations / 10,299 species (2019–2025) from 1,032,882 canonical observations. The previous fixed 10-km EPSG:6933 grid and nonoverlapping 15-day bins give exactly 585 focal observations / 306 species / 479 species-cell-period units / 40 cell-periods in 24 cells; counts for all seven years match the previous table. Sorted focal photo ID set SHA256 bded55c4816c9a99e33505e61bbc2e18c81d10461e437ba7228cd817558507e9. Include all reference observations in these same cell-periods: **609** observations, including 24 nonfocal reference records, 317 species. Private roster SHA256 1cb47faf765744b3d4e72849f1b824d321a460a886f1d2498896434851c80abc. All photo IDs and source observation IDs unique. No exact photo overlaps with the seven archived QA cohorts in this 609-record roster. Of 599 comparable four-category ROI versus coarsened catalogue labels, 502 agree. This is not independent flower-colour validation; ROI and catalogue label are different photographic quantities.

The original focal candidate pool is geographically unbalanced: 527/585 in the northern Americas, 50 in northern western Africa/Eurasia, 8 in southern Americas. No other sectors in this original support.

Hypothetical independent per-photo retention sensitivity (5,000 simulations per assumed rate; species retained if at least one photo retained): of the 40 cell-periods, mean number meeting the original >=10 heterogeneric species criterion is 2.316 at 50% retention, 8.919 at 70%, 15.734 at 80%, 26.146 at 90%, 40 at 100%. These are design scenarios, not measured annotation validity rates.

## 2. Exact-radius expansion, existing source only

Use nominal great-circle point distance, same actual calendar year and absolute observation-date difference, allowing observations before and after the focal date. The 15-day difference thus allows up to a 31-day total window and is NOT equivalent to the previous fixed 15-day bin; the difference in candidate counts cannot be attributed to geography alone. Use >=10 distinct other-genus species around each focal observation. No evidence of actual coflowering, common pollinators or flowering abundance implied; positional uncertainty is incompletely available.

All-source radius <=10 km and date difference <=15 days: **5,992 focal observations, 1,796 species**. Restrict to the 90,610 native-recorded source observations / 7,287 species, and require every counted reference to satisfy that same native-recorded membership criterion: **2,854 focal observations, 730 species, 430 genera**. Full reference closure contains **4,927 unique photo observations**, 2,073 nonfocal references. Nested-scale support:

| Radius km | Absolute date difference days | Focal observations | Focal species | Focal 10km cells | Focal cell-periods | Complete focal + reference review pool |
|---:|---:|---:|---:|---:|---:|---:|
|1|7|47|31|2|9|143|
|1|15|153|51|3|17|219|
|5|7|359|171|24|68|767|
|5|15|943|302|64|201|1821|
|10|7|1225|429|111|294|2277|
|10|15|2854|730|223|854|4927|

Cells and periods in this table are the original 10-km/15-day bins occupied by focal observations, not independent samples or radial neighborhoods. Among the full 4927-record roster, one exact match to archived QA180, with no positive observation-level flowering flag and no independent botanical verification. No matches within the most restrictive 143-record review set. Missing annotation does not imply absence of flowering.

Freeze the 4927-record private radius roster SHA256 7c3b3d747df55d735dc1e95d11a67686dcc1c8a90717611e363df0409d3e3f98, focal photo ID set SHA256 745106c3df958b05b437b636653562e2f60700ec74d2360a14876481174bf556. Prepare a separate 143-photo first-tier review set (47 focal and 96 additional references), two differently ordered reviewer templates with all answer fields blank, plus the expanded queue. No model colour, location or species name in reviewer CSV; linked public photo pages may expose metadata. Reference URLs constructed from existing photo IDs are not tested for availability. Do not redistribute individual identifiers and coordinates in the repository.

## 3. Decision and verification

The 1-km/7-day subset is a feasibility review, concentrated in only two 10-km cells; not sufficient as a global ecological test. The 5-km/7-day subset is a larger conditional candidate design (767 photos), not a validated community sample. Review flower presence, perianth identity and visible colour independently, then re-evaluate the distinct-species support and sensitivity to positional uncertainty. No frequency-dependent fitness test can be inferred from these candidate counts. No new botanical labels have been obtained.

The local execution includes source SHA checks, exact previous year counts, frozen identity and count assertions, 90 independent direct haversine support checks, duplicate and blank-review checks. Aggregate reproducibility ZIP MOIS_local_support_20261201.zip SHA256 bab2e65cff57de45360fecf4a4bb36d26df05f10f72bedddd1fed76227cdc855 (15,394 bytes) contains both executed scripts, summaries, receipts and manifest. Separate private review ZIP MOIS_private_flower_review_20261201.zip SHA256 e25c08d62d0bc15044dbd1b52a33c39dfbe23002acbf849cbe46dedd326003ca (618,779 bytes) contains frozen original and expanded rosters and both priority/full review templates. All ZIP members verified. No individual records committed, no Actions run or main merge; draft PR #206 retained.
