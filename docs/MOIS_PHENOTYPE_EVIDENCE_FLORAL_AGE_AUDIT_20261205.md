# MOIS: phenotype evidence audit and age-dependent colour — 2026-12-05

Scope: support manuscript v0.11 (daef42717215162ea0e53c4665dcaa141f324536). This is a new cross-source and aggregate calculation on existing measured records, not a new photo download, mask validation, model fit, or biological experiment. Preserve all frozen main-analysis labels and figures.

## 1. Existing accepted catalogue: colour-specific selection into the consensus subset

Source: [37,104 species audit at fixed acquisition-branch commit](https://github.com/zuizui0223/mois/blob/8c2b93c2fff89eba4e37ca81863f10c77d2183a1/docs/MOIS_COMPLETE_HUE_QA_AND_COLXR_GBIF_20261115.md). The nine published count rows were parsed directly; sums 37104 and 2686 reproduced. Consensus is an operational status, not an accuracy outcome.

| Photo modal9 | All accepted keys | Sampling consensus single | Consensus proportion |
|---|---:|---:|---:|
| white | 20911 | 2051 | 9.81% |
| yellow | 6491 | 564 | 8.69% |
| orange | 243 | 0 | 0.00% |
| red | 1214 | 28 | 2.31% |
| pink | 1591 | 10 | 0.63% |
| magenta | 528 | 1 | 0.19% |
| purple | 1258 | 9 | 0.72% |
| blue | 1259 | 13 | 1.03% |
| bronze | 3609 | 10 | 0.28% |
| Total | 37104 | 2686 | 7.24% |

White+yellow: 2615/27402 (9.54%); other seven labels: 71/9702 (0.73%). Ratio of these observed status proportions: **13.04**. White/yellow are 73.85% of the catalogue and 97.36% of the consensus subset. This is a descriptive selection contrast on a frozen catalogue, not a sensitivity/specificity estimate, not an independent probability sample, and not causal evidence that colours differ in detection accuracy. Source audit also records 2,466 accepted keys with different modal and mean-vector maximum hues (6.65%). Retain distinct summaries.

## 2. Existing 19-photo diagnostic: exact linkage and independent botanical text

The fixed [46-row thumbnail triage](https://github.com/zuizui0223/mois/blob/8c2b93c2fff89eba4e37ca81863f10c77d2183a1/analysis_specs/MOIS_FIRST16_46_FLOWERING_ANNOTATED_THUMBNAIL_PETAL_TRIAGE_20261120.csv) and [19-row original/large ROI measurement](https://github.com/zuizui0223/mois/blob/8c2b93c2fff89eba4e37ca81863f10c77d2183a1/analysis_specs/MOIS_FCP19_REAL_ROI9_PROVISIONAL_NOT_PETAL_VERIFIED_20261120.csv) were parsed and checked. All 46 observation UUIDs are distinct; the 19 clear-candidate photo IDs match the 19 FCP outcomes exactly by photo ID, observation UUID and species. Every row explicitly flags true petal organ verification and catalogue inclusion as false. No individual IDs or images are republished here. Of 19 images, 6 yielded numerical ROI9 and 5 a single provisional hue (4 white, 1 red); 13 failed numeric ROI. The original diagnostic was deliberately selected and its thumbnail notes are preliminary AI triage, not independent expert reference labels.

All nine species represented in the 19-photo set were checked against botanical descriptions on 2026-12-05. Reference wording below is paraphrased. Pale/chromatic is a coarse grouping of the original visual notes, not a taxon-wide fixed colour assignment; a single species can express both states.

| Species | Preliminary visual group | Images | Numeric ROI | Single hue outputs | Independent description |
|---|---|---:|---:|---|---|
| *Lonicera caerulea* | pale | 2 | 1 | white | yellowish white; white/yellow boundary; [Bean's Trees and Shrubs](https://www.treesandshrubsonline.org/articles/lonicera/lonicera-caerulea/) |
| *Eremophila latrobei* | chromatic | 3 | 1 | red | red to purplish red; rare yellow; [Flora of NSW / PlantNET](https://plantnet.rbgsyd.nsw.gov.au/cgi-bin/NSWfl.pl?lvl=sp&name=Eremophila~latrobei&page=nswfl) |
| *Pedicularis lapponica* | pale | 2 | 0 | none | cream to pale yellow/white corolla; pigmented calyx; [Flora of the Canadian Arctic Archipelago](https://nature.ca/aaflora/data/www/scpelp.htm) |
| *Chamaecrista absus* | chromatic | 2 | 0 | none | typically yellow, orange, pink or red; occasional white; [Kew POWO, Flora of Tropical East Africa](https://powo.science.kew.org/taxon/urn%3Alsid%3Aipni.org%3Anames%3A54310-2/general-information) |
| *Hedysarum hedysaroides* | chromatic | 3 | 0 | none | purple; regional flora description; [InfoFlora / Flora Helvetica](https://www.infoflora.ch/en/flora/hedysarum-hedysaroides.html) |
| *Amphilophium paniculatum* | pale | 1 | 1 | white | white, often maroon-tinged, changing to deep purple; [Flora of Barro Colorado Island (Croat), CoTRAM](https://cotram.org/taxa/index.php?clid=0&taxauthid=1&tid=34390) |
| *Glycine canescens* | chromatic | 2 | 0 | none | pinkish purple or mauve, fading to blue; [Flora of NSW / PlantNET](https://plantnet.rbgsyd.nsw.gov.au/cgi-bin/NSWfl.pl?constat=&dist=&lvl=sp&name=Glycine~canescens&page=nswfl&showsyn=) |
| *Lythrum virgatum* | chromatic | 2 | 1 | none | purple to pink petals; [WFO / Flora of China](https://www.worldfloraonline.org/taxon/wfo-0000366909) |
| *Banisteriopsis muricata* | chromatic | 2 | 2 | white, white | pinkish red at opening, white on the second day; [Botanical Journal of the Linnean Society, species account in Factors maintaining floral oil gland polymorphism](https://academic.oup.com/botlinnean/article/211/4/502/8283671) |

| Thumbnail-note group | Numeric ROI | Single label | White labels |
|---|---:|---:|---:|
| pale | 2/5 (40.00%) | 2/5 (40.00%) | 2 |
| chromatic | 4/14 (28.57%) | 3/14 (21.43%) | 2 |

This small selected diagnostic does not support formal group differences or population-level error rates. In particular two pink-appearing *Banisteriopsis muricata* photos yielded white ROI labels; the independent species account explicitly documents white flowers at a later floral age. These outputs are discordant with preliminary image notes but compatible with the **species-level** colour set. They cannot be counted as definite errors or successes without an independent image-level organ and floral-age review. The five outputs are broadly compatible with at least one documented species colour (counting yellowish white as compatible with white). That permissive compatibility statistic is not accuracy and has no generalization beyond these five selected outcomes.

Three of the nine investigated species have explicit developmental colour changes in the retrieved descriptions: *B. muricata*, *A. paniculatum*, *G. canescens*. This is a case demonstration, not an estimate of global prevalence. Distinguish developmental colour change from genetic polymorphism, mixed organs, segmentation errors, colour-boundary ambiguity and lighting.

## 3. Traceable original aggregation rule, not a full rebuild

Read the actual [species-first source function](https://github.com/zuizui0223/mois/blob/8c2b93c2fff89eba4e37ca81863f10c77d2183a1/scripts/analysis/mois_species_first_palette9.py). It requires finite nonnegative strict9 vectors summing to one, averages repeated photos within source observation IDs, then accepts the dominant component if fraction >=0.60 and margin over the second component >=0.20. The known-observation votes determine the modal label; ties are resolved lexicographically. If no known observation votes, fallback uses available nonempty observation/photo-key labels, not proof of independent replication. The single-consensus status requires >=3 known observations and complete agreement among eligible known observation votes; sampled multicolour requires at least two votes for the runner-up. The initial species-first code is verified as written. Exact cumulative 37,104-key catalogue execution, all ROI segmentation/palette boundary processing and canonical alias resolution have **not** been independently replayed from raw bytes; do not claim this as a complete final catalogue provenance certificate.

## 4. Decision for the article and independent validation

The main estimand remains geographic turnover of recorded representative photo labels. No phenotype claims upgraded. Do not discard white/bronze globally based on these selected examples or use consensus-only labels as ground truth: their taxonomic and colour supports differ markedly. Keep the existing full9/fixed7 and repeated-photo sensitivities. An external validation must compare two distinct estimands: (a) organ-level accuracy on the same image with floral-stage annotation; (b) compatibility of a representative species label with an independently sourced set of possible corolla/perianth colours. Neither is interchangeable with the other, and independent text can contain region-specific descriptions or miss rare states.

Potential wider external sources (data not acquired in this turn): [Dellinger et al. 2026](https://doi.org/10.1002/ajb2.70044), 2,815 selected animal-pollinated/dispersed species, data landing page https://phaidra.univie.ac.at/o:2098641 ; [NHM botanical description extraction](https://data.nhm.ac.uk/dataset/angiosperm-functional-traits-extracted-from-botanical-descriptions), an NLP-derived rather than independently human-verified source. Existing [NHM white/blue evidence summary](https://github.com/zuizui0223/mois/blob/daef42717215162ea0e53c4665dcaa141f324536/results/source_receipts/nhm_independent_botanical_colour_summary.json) documents a previous 2,476 species overlap with an earlier source, not the 37,104-key nine-colour catalogue match or a confusion matrix.

Predefine species matching, explicit organ, stage, possible multi-colour sets, incompatible vs unresolved status and the broad palette crosswalk before any global comparison. The current runtime cannot resolve external file hosts or GitHub API for local data download; the exact older catalogue ZIP was not found in accessible Library search, and the Dellinger data landing page was inaccessible via browsing. No full-catalogue external concordance, new accuracy estimate, or expert annotation was obtained. Existing QA180 remains 180 species/538 photos/534 canonical observations with independent expert labels still outstanding. Do not merge main or alter source labels. 

## Reproduction

All inputs are pinned by the acquisition branch commit above. Parse the published nine count rows and calculate k/n for each hue, then sum white/yellow and remaining seven. Read the two CSVs by standard CSV parser; select thumbnail_visual_triage=clear_candidate; verify exact photo ID, observation UUID and species match with the 19 terminal outcomes, check unique identities and both biological verification flags false. Count technical_numeric_roi9=True and nonempty technical_provisional_9hue. Group by the explicit nine-species preliminary-note groups listed above. Independent descriptions were consulted for every represented species, with no claim of blind photo evaluation or new field observations.

Source blob SHAs (Git object hashes, not SHA256): 
- docs/MOIS_COMPLETE_HUE_QA_AND_COLXR_GBIF_20261115.md: 772f822a59fc609958ae962e210d0a2218df5452
- analysis_specs/MOIS_FIRST16_46_FLOWERING_ANNOTATED_THUMBNAIL_PETAL_TRIAGE_20261120.csv: c5be6b13239c651f1d5d89b742e41c1da7c51d13
- analysis_specs/MOIS_FCP19_REAL_ROI9_PROVISIONAL_NOT_PETAL_VERIFIED_20261120.csv: 92ac28ee3820ec75f127dcbfdf66503b5011925b
- scripts/analysis/mois_species_first_palette9.py: 18b5fdaee21f30a27269de93c3ea4f67e27a2c8d
