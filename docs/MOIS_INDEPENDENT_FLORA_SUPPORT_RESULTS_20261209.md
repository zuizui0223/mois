# Independent flora source qualification after MOIS v0.15 — 9 December 2026

**Source recovery succeeded; six-sector replication is HOLD before new biological prediction outcomes.** The October 2023 Baseflor original workbook was recovered at exactly the previous SHA256. Its separately compiled generic flower-colour data provide 686 exact TPL tips from mapped accepted identities not represented in the previously used BHL colour archive, with 1,147 eligible cells and 3,948 geographic edges. Three northern coordinate sectors, rather than all six, meet the pre-fixed structural gate. This is substantial new support, not a completed external replication of the tree-position effect.

## Provenance and semantic boundary

[Design](MOIS_INDEPENDENT_FLORA_SUPPORT_DESIGN_20261209.md) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48318775619), job 148355276362. The source-first run was committed before the new outcomes: code 586deeeea5d5d786fd6199c5ceedd3309a225c0d; workflow bf1254847760ee5f11b49961263fca0af93c95e4. Original workbook URL: https://web.archive.org/web/20231002005253id_/https://philippe.julve.pagesperso-orange.fr/baseflor.xlsx. Recovered hash ffdb16bc5f9ca45b94994ba2205cc8c0661bf1c306bffd71c1c3ff2cff40629b exactly matches the island archive's previous recorded source digest. Incremental evidence was retrieved from the pinned island commit ecb9ec4444d81cbad2f5e0ef421bdd8aa94a2194, Git blob 4705c6db4f7c61d99dd75ab33f71a2b08673f180, SHA256 3b9204acecd8b66e1f58dd9ae7165a4b3c43375d8fe2fed5ecf30ea03a55e298, 13227 rows across all traits/providers. These are separate source frames; the archive subset and full Baseflor workbook must not be summed as independent samples. FloraBase is the previously archived subset of the Western Australian Herbarium's taxon descriptions, not a new full crawl. Source fields are general flower colour, not explicit petal/corolla anatomy. Source-specific field/short-clause re-parsing rejects unrecognized and out-of-palette terms. The previous evidence audit is AI-assisted, not expert truth. No raw workbook or text descriptions were committed in this turn.

The frozen native GBIF/WCVP membership frame and exact TPL tree were reused, with source hashes and membership gates. The exclusion uses all 7966 exact BHL colour names and 5453 uniquely mapped accepted IDs, not just the earlier 732/1,149-tip cohorts. It certifies disjointness within this crosswalk, not exhaustive synonym resolution or distinct original documentary lineages. No new geographic occurrence source was recovered, and photo labels remain the original unverified catalogue. A structural source gate is not a phenotype validation or an effect test.

## 1. Source inventory and matched support

| Provider / frame | Flower-colour rows | Binomials | Single / multiple / unresolved | Exact photo names | Native single-class matched keys | Excluded previous BHL | Duplicate accepted keys flagged | New native keys | Exact TPL tips |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| baseflor_2023_10 / island_incremental_archive | 648 | 648 | 472 / 53 / 123 | 180 | 124 | 0 | 0 | 124 | 84 |
| florabase_western_australia / island_incremental_archive | 694 | 694 | 245 / 165 / 284 | 206 | 73 | 0 | 0 | 73 | 25 |
| baseflor_2023_10 / full_exact_workbook | 5287 | 4189 | 3138 / 306 / 745 | 2030 | 1511 | 588 | 2 | 923 | 686 |

The duplicate-accepted-key flag overlaps BHL exclusion for the two full-workbook rows; exclusion counts are not additive. The full workbook has 5,287 nonempty species-rank colour records, representing 4,189 binomials, not 5,287 species. 3,138 names have one operational broad class. Of 1,511 native single-class common keys, 588 overlap the BHL names or mapped identities; 923 remain before exact-tree matching. The full workbook is a far larger usable source than the previous incremental Baseflor extract. It remains a compiled geographically selective dataset rather than an exhaustive flora census.

| Provider / frame | TPL tips | Families | Native incidences | Eligible cells | Edges | Common origin-directions | Supported sectors / 6 | Decision |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| baseflor_2023_10 / island_incremental_archive | 84 | 26 | 5424 | 87 | 216 | 0 | 0/6 | HOLD |
| florabase_western_australia / island_incremental_archive | 25 | 19 | 1779 | 0 | 0 | 0 | 0/6 | HOLD |
| baseflor_2023_10 / full_exact_workbook | 686 | 64 | 141155 | 1147 | 3948 | 45 | 3/6 | HOLD |

Fixed thresholds: >=20 matched keys and >=100 parent native keys per cell; >=100 exact tips, >=5 of each broad class in both sources; each of six sectors must provide >=11 edges, >=11 strict donors and all four donor classes in both sources. The original 500 projected-km square endpoint exclusion and entire parent target-sector accepted-ID exclusion remain fixed. This support gate was newly specified for this replication; it is not a change to past tests or proof of inferential power.

## 2. Exact full Baseflor workbook: regional support

| Sector | Eligible cells | Test pairs | Target-sector keys | Strict donor keys | Target keys with training congener | Four donor classes in both? | Pass |
|---|---:|---:|---:|---:|---:|---|---|
| 0: Northern western sector (longitude < -30) | 60 | 80 | 52 | 634 | 19 | yes | yes |
| 1: Southern western sector | 0 | 0 | 11 | 675 | 4 | yes | no |
| 2: Northern central sector (-30 <= longitude < 60) | 732 | 3031 | 662 | 24 | 46 | yes | yes |
| 3: Southern central sector | 0 | 0 | 26 | 660 | 8 | yes | no |
| 4: Northern eastern sector (longitude >=60) | 355 | 837 | 237 | 432 | 113 | yes | yes |
| 5: Southern eastern sector | 0 | 0 | 6 | 680 | 1 | yes | no |

All 3,948 edges lie in northern sectors 0, 2 and 4. Sector 2 accounts for 3,031 edges (76.8%) and has only 24 strict donors, including one photo red/pink donor and one photo blue/purple donor. This reflects distribution and donor imbalance, not a prediction outcome. No southern sector admits an eligible cell. Lag counts 100/200/500/1,000/2,000 km are 1314/1024/701/581/328 and the common-origin panel contains 45 origin-directions. Whole-pool photo counts in white/yellow-orange/red-pink/blue-purple order: 398/195/45/48; external counts 201/242/150/93. These are eligibility counts, not accuracy or worldwide colour prevalence.

The incremental Baseflor pool has 216 edges only in sector 2, which has zero strict donors. The incremental FloraBase pool has no eligible cells under the unchanged 20-key threshold. Neither is promoted. All three sources fail the full six-sector structural target before any new biological prediction, memory association or randomization outcome was computed.

## 3. Next independent question: distinct geographically restricted target

The recovered full Baseflor frame supports a separately specified northern-sector transfer study, not a rescue or PASS of the global six-sector gate. Retain exact identity, palette, tree, memberships, 500-km exclusion and all three supported sectors. The support imbalance is known before effect opening: pooled edge error heavily weights the central sector, whose donor class coverage is minimal. A subsequent distinct regional design must pre-fix pooled and equal-sector performance summaries, per-sector donor/pair support, and mobility/informativeness checks for the two existing taxonomy-preserving tree nulls. Do not lower cell thresholds, remove the central sector after inspecting results, or mix sources to manufacture global support. The unchanged six-sector target requires a genuinely wider independent colour source. The separate Dellinger et al. dataset (DOI 10.1002/ajb2.70044; Phaidra o:2098641) remains a candidate, but CHUN's pinned transport diagnosis at 69e63041fec84aa3444bc85e95337bde65a6d9fa reports a public source-access HOLD; it is not treated as downloaded here.

## Reproduction

[Code](../scripts/analysis/mois_independent_flora_support_20261209.py) · [workflow](../.github/workflows/mois-independent-flora-support-20261209.yml) · [artifact 16293511867](https://github.com/zuizui0223/mois/actions/runs/48318775619/artifacts/16293511867). Artifact ZIP reported sha256:a3737634abcf0e2450418a4a6cf5e4521caad09d47fb4093052a2d0dbdcece4f, 23090 bytes; four CSV hashes in [log-derived receipt](../results/source_receipts/mois_independent_flora_support_20261209_log_receipt.json). The workflow checked source digests, including the exact original workbook. The result ZIP and qualified-tip CSV have not been separately downloaded or byte-verified in this turn. 64 independent row, palette and support-accounting checks of the full-precision structured successful-job log pass. All new predictive effects remain unopened. Original manuscript v0.15, main branch, CHUN and turnover remain unchanged.
