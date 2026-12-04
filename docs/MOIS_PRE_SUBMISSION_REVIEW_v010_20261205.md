# MOIS pre-submission scientific and editorial audit — v0.10

Date: 2026-12-05. Parent v0.9 at fd54b9501b23fa7e73e81ede6ceb43c4ef3ff642. Revised main at 29de3a14271dfc0cdfd9874d82aa0673e43be76f, revised consolidated SI at 5adf5f44c910dbc4a63233881f16e131170f691b. This is an internal reviewer-oriented revision, not journal peer review, independent phenotype validation or external replication.

## Material scientific correction

A large between-genus B share is not a diagnostic of taxonomically structured colour. Archived exact global-label exchangeability retains memberships and the midpoint decomposition. All-pair observed/global B shares are 82.9174/82.7620% for full9 and 88.0129/83.9856% for fixed7. Genus and strict expected B shares are larger than observed. The observed absolute 100–2000-km increase in mean Q is 2.9743 and 2.0480 times the global expectation, respectively; on common anchors 3.0669 and 1.8214. Genus expectations correspond to 73.03/80.30% of observed all-pair growth; strict expectations 86.51/91.01%. These are descriptive comparisons, not significant component-wise departures or causal shares. The previous B-share dominance and repeated-photo robustness remain descriptive. The withheld-label genus prediction gains are a distinct line of evidence conditional on known memberships. Original residual tests remain support-sensitive; no universal lag rule.

The v0.10 main changes the title, abstract, methods, result subsection 3.2, interpretation and caption, and the SI adds S4.1. Figure 2 now displays absolute growth and expected component shares together. No new model fits, label permutations, or data acquisition. Three previous archive digests, 83 manifest members, 560 component/total rows, and 56 archived growth rows checked. Maximum difference for total table 3.9552e-16; component closure 2.0123e-16. Initial pandas attribute-name collision corrected. The archive MOIS_v010_review_figures_and_evidence_20261205.zip has SHA256 c69764eaecd7701ddefc99276f43aad892dda94f68345377afbed470a643312b (3,437,153 bytes; 53 verified members). Four main and twelve supplementary PNG/SVG pairs; fifteen unchanged. Catalogue/output and environmental receipt checks additionally verify four and three original members. No individual records or source images exported.

## Remaining gates and decision

Status: major revision before external submission, rather than submission-ready. Most important is validity/provenance of the photo-derived response.

| Item | Review decision / next concrete requirement |
|---|---|
| Taxonomic component interpretation | Corrected in v0.10; distinguish expected relative shares, absolute contrast growth and held-out prediction. |
| Model and null scope | Preserve exact fixed-count vs held-out estimands, known ranges, same-source retrospective folds, conditional fixed-loss intervals. No additional result claimed. |
| Trait measurement | 37,104 original catalogue keys: all botanical_petal_hue_validated and flower_color_at_occurrence_measured flags false. Agreement is not accuracy. Recover exact image eligibility, segmentation, colour boundaries, species-modal aggregation and ties; independent flower-organ/label assessment remains required for stronger botanical claims. No numerical misclassification rate inferred from flags. |
| Reproducibility | Local receipt and figure archives exist. Full original polygon overlay and all raw-input-to-catalogue processing were not independently rerun. Inventory source assets, environment versions, scripts and dependencies; prepare anonymous stable archive with lawful data access. |
| GBIF attribution | The original source archive citation.txt gives 1 November 2026 snapshot DOI 10.15468/dl.jeesns. Local receipt verified; DOI external resolution not verified (direct access unavailable). Confirm provider datasetKey inventory and derived-dataset citation requirements before submission. No invented derived DOI. |
| Environmental products | Source records identify WorldClim v1.4 current/LGM summary, MOD17 2001–2023 NPP, MODIS 2001–2021 NDVI and ESA 2020 woody AGB; exact versions, processing, source citations and licences require final confirmation. |
| Novelty | Previously credited Siefert, Villéger, Kitagawa and recent functional dissimilarity work. Abstract-level comparison with Boyko and Siefert does not establish exclusive methodological novelty. Full-text comparison and complete reference metadata remain open. |
| Editorial format | Current main 4,408 whitespace-delimited words, abstract 247, seven alphabetically ordered keywords, four main figures; meets broad Research Article length guidance. Current manuscript Markdown and SI are working drafts, not final anonymized line-numbered submission files. |
| Ethics, rights and author approval | Confirm all coauthors, corresponding author, affiliations, ORCID, contributions, funding, conflict declarations and image/data licence permissions. Do not publish or submit on their behalf without approval. |

## Public guidance inspected

GEB Wiley Author Guidelines: https://onlinelibrary.wiley.com/page/journal/14668238/homepage/forauthors.html . Research Articles approximately 5,000 main-text words, structured abstract no more than 300 words; double-anonymous reviewing, line numbering, running title under 40 characters, editable main and separate SI, cover letter, and stable repository for data/code. The guidelines state that GitHub alone does not meet the stable-archive criterion. The journal supports private anonymous review links through Dryad. The reviewed instructions require complete figure/table captions and source attribution. The 12 supplementary figure identifiers and final document layout still need journal-format appendix numbering and an anonymity check. Initial search result contained the official guideline text; subsequent direct page requests were unavailable, so this is not a claim that every current submission-portal field has been inspected.

GBIF citation guidance: https://www.gbif.org/citation-guidelines ; public-cloud snapshot documentation: https://github.com/gbif/occurrence/blob/dev/aws-public-data.md . Snapshot DOI is the minimum cloud-data citation, and substantially filtered data should track contributing dataset keys and use a derived dataset record. Image licences are separate. The currently archived citation.txt does not establish that the derived dataset citation and all source rights are complete.

No new biological data, external model validation, peer review, repository deposit, manuscript submission or main-branch merge. Prior versions preserved.
