# MOIS v0.20 — reviewer-stage package and remaining submission gates

Completed [run 48704845932](https://github.com/zuizui0223/mois/actions/runs/48704845932), job 149713302028, build commit be4f26205a0b2d7d8a5915b46a37550a64d1f020. Input manuscript v0.20 at 4a46918f16effa1a65b64983c025198b540e9684 remains unchanged. No new ecological fit, new observations, public data deposit, or submission.

## Staged author retrieval files (NOT anonymous hosting)

The repository is public. The links below identify the originating repository and must never be supplied to reviewers as anonymous links. The packages contain no newly supplied personal information; the editor template has unfilled author and declaration fields. The Actions retention period is 14 days, not permanent preservation.

- [Review-stage ZIP wrapper, artifact 16482484852](https://github.com/zuizui0223/mois/actions/runs/48704845932/artifacts/16482484852). Contains review_stage.zip (26 files): editable Markdown manuscript and S1–S32, current main SVGs, original 600 slope rows, 60 null-test summaries, 30 sector-omission estimates, data/support summaries, aggregate checker, figure generators, and extracted original rainfall kernel with synthetic self-test. The original numeric main tables are unchanged. Direct account/project references and identifying provenance links were masked; author-only inventory/crosswalk passages replaced by accurate review-stage inventory. External scientific citations retained. The GBIF download DOI is withheld pending requester-identity/attribution verification.
- [Editor-only ZIP wrapper, artifact 16483117374](https://github.com/zuizui0223/mois/actions/runs/48704845932/artifacts/16483117374). Title page template, author-side submission checklist and provenance. **Do not include this package in reviewer files.**

## Verification

| Check | Count | Maximum discrepancy |
|---|---:|---:|
| Slope composition/partition closure | 390 | 1.4099832412739488e-14 |
| Holm4 | 60 | 0 |
| Stored white-null slope reconciliation | 90 | 9.547918011776346e-15 |
| Figure 3 common-unit data | 96 | 4.440892098500626e-16 |
| Sector omission identities | 12 | 4.440892098500626e-16 |
| Main SVG regeneration | 3 | identical SHA256 |

Both original rainfall slope files match their audited original SHA256. The synthetic numerical-kernel self-test, direct-identifier scan, ZIP CRC checks and output upload passed. The emitted inner ZIP SHA256 values and outer artifact digests are recorded in [receipt](../results/source_receipts/mois_v020_review_stage_20261211_receipt.json). No separate download or byte-verification of these newly uploaded wrapper ZIPs has been performed. The direct-identifier scan does not guarantee anonymity against searching a public development history; final editorial handling must respect that history.

## Remaining gates

1. This is a review-stage Markdown/aggregate package, not final submission-format Word/PDF files. Final layout and metadata checks, supporting-figure correspondence and numbering remain.
2. Full real-data reproducibility requires the frozen paired-label incidence matrices, aligned local environmental data, native/source crosswalks and original photo-label provenance, plus the complete earlier analysis dependencies. They have not been copied to the reviewer package pending source rights and completeness checks. Aggregate verification and the synthetic kernel test do not constitute a raw-input refit or fresh permutation run.
3. The [GEB official author instructions](https://onlinelibrary.wiley.com/page/journal/14668238/homepage/forauthors.html) indexed text (checked 11 December 2026) requires separate identifying title information, double-anonymous manuscript and a stable data/code archive; GitHub is not sufficient. It identifies Dryad private peer-review links as an option. No account, DOI, deposit or reviewer URL has been created. Confirm licence/attribution, data eligibility, author details/approval and current repository terms before creating a deposit. Never publish raw third-party data without verifying rights.

**Next task:** inventory and qualify the analysis-ready input frames and rights, prioritizing the exact BHL/Baseflor rainfall matrices. Do not present this stage as a completed anonymous data deposit or add another exploratory ecological model.
