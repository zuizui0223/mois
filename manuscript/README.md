# Current MOIS manuscript — 10 December 2026

## Current version

The current working drafts in [draft PR #206](https://github.com/zuizui0223/mois/pull/206) are **[Research Article v0.18](MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v018_20261210.md)** and **[Supporting Information v0.18](MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v018_20261210.md)**. Their title is *Regional bias and lineage information in geographic floral-colour prediction*. The target journal is provisional; the manuscript is not submitted.

The historical v0.12 revision added the independently sourced BHL botanical-text comparison to the abstract, Methods 2.6, Results 3.5, discussion, conclusion and references; SI S15 provides the full comparison. Figures 1–4 and S1–S12 and the original photographic numerical analyses are retained. [Figure S13](../figures/mois_independent_bhl_20261206/FigS13_independent_bhl.pdf) adds four panels comparing turnover, conditional contrast growth and genus-informed prediction across label sources. [Its caption](../figures/mois_independent_bhl_20261206/caption.md) defines the estimands and limitations.

## Completed in earlier revisions

1. Recovered the completed [BHL workflow](https://github.com/zuizui0223/mois/actions/runs/47629252207) archive and verified its SHA256, ZIP integrity and all 13 extracted files, including all 12 CSV digests.
2. Preserved the [original aggregate outputs](../results/mois_independent_bhl_matched_turnover_20261206/) byte for byte and recalculated manuscript summaries from their full numeric precision. [Derived tables](../results/mois_independent_bhl_manuscript_20261206/) and a [reproduction script](../scripts/analysis/mois_bhl_manuscript_summary_20261206.py) accompany the figure.
3. Distinguished the pre-native agreement pool (1,177 names), complete matched native pool (1,129 source keys; 175,115 incidences) and primary evaluation support (2,987 cells). Corrected prior rounded-log summaries and disclosed source-specific marginal colour frequencies.
4. Integrated the evidence and its limits into the manuscript and SI in v0.12.
5. Completed the accepted-identity audit in v0.13: 46 original sector loss rows reproduced, zero extra training exclusions, 9,999 fixed-loss spatial block resamples. No labels, turnover results or figures changed.

## Interpretation to preserve

The current central result is that absolute and signed prediction must be separated. In the northern Baseflor sample, the same genus predictor worsens absolute endpoint losses through increased sector mean error while centered loss decreases and signed gains are positive in point estimates. Combined lineage models improve both tasks; a universal signed advantage is unsupported. Actual tree-position information also appears in absolute, sector mean and centered losses in selected northern Baseflor comparisons. Under the broader Holm32 families, strict BHL has no rejection, inclusive BHL has two text signed rejections and northern Baseflor has nine comparisons at or below .05. No exclusive signed advantage or formal difference between loss effects; earlier signed-only tests retain their original correction families. The original BHL results below are valid only on their own supports. The six-sector global replication remains HOLD.

Genus information improved primary six-sector prediction in both label sources, by 13.08% for photographs and 15.65% for botanical text. The squared-contrast growth ratios differed (1.45 versus approximately 1.00 relative to each source's own global expectation). This does not establish equivalence to the null or a universal geographic trait rule. Categorical aggregation contracts total variation, and the observed attenuation alone does not establish functional equivalence or convergence.

Broad-class agreement was 729/1,177 (61.94%). In the same matched-name pool, photographs labelled 705 names white (59.90%) and botanical text labelled 394 white (33.47%). These are selected-sample agreement and marginal frequencies, not expert accuracy or global phenotype prevalence. The four-class BHL sector design and the original buffered nine-class photographic design have different populations and withholding rules.

## Remaining work and scope (historical gates, updated in S14/S23)

The manuscript integration and accepted-identity audit are complete. Scientific and submission limitations remain documented in SI S14–S16:

1. The WCVP accepted-identity audit is complete (SI S16; [results](../docs/MOIS_BHL_ACCEPTED_IDENTITY_GUARD_RESULTS_20261208.md)). No mapped accepted IDs overlap training and target sets, and pooled gains are unchanged under the parent-catalogue guard. Fixed-loss spatial ranges are positive in both primary label sources. Expert phenotype validity and independent geographic validation remain open.
2. Assess label validity and uncertainty if stronger phenotype or source-equivalence claims are pursued. The present comparison adds conditional fixed-loss intervals, but no expert authentication, independent-region/refit uncertainty, new permutations or significance tests.
3. Resolve original image-to-label rules, remaining environmental/GBIF attribution, anonymous reproduction access, full-text literature comparison, typesetting and author approval before submission. The matched botanical-text environmental comparison is complete (SI S17); contemporary predictor gains are cohort-dependent and all-environment additions are negative for botanical text. Independent geographic validation and causal mechanisms remain open.

The [results report](../docs/MOIS_INDEPENDENT_BHL_MATCHED_TURNOVER_RESULTS_20261206.md) and [integration receipt](../results/source_receipts/mois_bhl_manuscript_integration_20261206.json) identify the frozen inputs and verification. Earlier manuscript versions remain historical records. The ALAN programme remains in [zuizui0223/alan](https://github.com/zuizui0223/alan).

## 8 December: v0.14 matched environmental results

[Results and provenance](../docs/MOIS_BHL_ENVIRONMENT_TRANSFER_RESULTS_20261208.md) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48076502680). All 644 ridge fits and original-loss replay succeeded. The primary botanical-text cohort does not reproduce positive modern-climate or vegetation increments from photographs, although both increments are positive in the more inclusive reference. All-environment addition worsens primary prediction in both sources. Preserve genus transfer as the strongest cross-source result; do not infer the absence of environmental selection.

## 9 December: cross-repository phylogenetic bridge

[MOIS × CHUN × turnover design](../docs/MOIS_CHUN_TURNOVER_CROSS_SCALE_BRIDGE_20261209.md) · [completed exact TPL results](../docs/MOIS_CROSSREPO_PHYLOGENETIC_MEMORY_RESULTS_20261209.md) · [workflow](https://github.com/zuizui0223/mois/actions/runs/48281613247). The matched primary family-level signal is positive for both label sources but reproduced by genus-conditioned expectations. Branch composition and colour composition show different descriptive turnover magnitudes; additional phylogenetic prediction over genus is cohort-dependent. This is an analysis addendum to v0.14, not a revised submitted manuscript or a reopening of the frozen CHUN/turnover programmes.

## 9 December: nested colour resolution (CHUN bridge)

[Completed nested-resolution analysis](../docs/MOIS_CHUN_NESTED_COLOUR_RESOLUTION_RESULTS_20261209.md) · [fixed design](../docs/MOIS_CHUN_NESTED_COLOUR_RESOLUTION_DESIGN_20261209.md) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48297419066). Same 732/1,149 exact TPL tip pools; 8/12 common marginal families. Botanical-text conditional 2→4 information persists (Holm .003 in both overlapping cohorts), whereas photo 4→8 conditional information is unsupported on sparse support. No genus-conditioned comparison passes Holm. Finer categories mechanically increase TV but do not show a universal increase in excess geographic contrast growth. This is a new MOIS analysis addendum; frozen CHUN, turnover and manuscript v0.14 are preserved.

## 9 December: geographic branch-turnover prediction (turnover bridge)

[Completed geographic prediction](../docs/MOIS_PHYLOGENETIC_GEOGRAPHIC_TRANSFER_RESULTS_20261209.md) · [fixed design](../docs/MOIS_PHYLOGENETIC_GEOGRAPHIC_TRANSFER_DESIGN_20261209.md) · [successful run](https://github.com/zuizui0223/mois/actions/runs/48306927393). Primary 732 tips and 7,574 pairs; inclusive 1,149 tips and 10,700 pairs. With 500-km endpoint guards, branch additions over geometry improve photo4 in both cohorts but text4 only in the inclusive cohort; all four branch-over-genus/family four-colour fixed-loss ranges include zero. Common-anchor comparisons are sparse and less stable. Distinguish contrast-magnitude prediction from earlier genus-prior label transfer. At execution this was an analysis addendum to v0.14.

## 9 December: signed lineage transfer (MOIS × CHUN × turnover)

[Completed signed prediction](../docs/MOIS_SIGNED_LINEAGE_TRANSFER_RESULTS_20261209.md) · [fixed design](../docs/MOIS_SIGNED_LINEAGE_TRANSFER_DESIGN_20261209.md) · [successful run](https://github.com/zuizui0223/mois/actions/runs/48309194604). Strict accepted-ID and 500-km guard: 732/1,149 tips and 7,574/10,700 edges. Branch-kernel addition over genus/family identity improves four-colour signed MSE by 2.03/0.69% (primary photo/text) and 2.75/5.02% (inclusive), or 1.88/0.49% and 1.91/3.59% over variance-matched taxonomy. Fixed-loss ranges include zero for primary text only among these four all-edge comparisons. Keep separate from scalar turnover prediction and from edge learning with shared species. Direction is spatial, not temporal. Combined strict predicted mean TV remains substantially below observed. No random-tree control or independent source validation; v0.14 and frozen cross-repository manuscripts unchanged.

## 9 December: taxonomy-preserving tree-position nulls

[Completed tree-position nulls](../docs/MOIS_TAXONOMY_PRESERVING_TREE_NULL_RESULTS_20261209.md) · [design](../docs/MOIS_TAXONOMY_PRESERVING_TREE_NULL_DESIGN_20261209.md) · [successful corrected run](https://github.com/zuizui0223/mois/actions/runs/48314336383). The strict donor frame is unchanged, and 60 prior model losses replayed. Both botanical-text four-colour all-pair real kernels outperform 199 equal-size genus-block permutations (Holm8 .040 each), while the photo tests fail correction and all within-genus/family tests fail correction. This limits the branch interpretation to conditional, genus-position-associated predictive information; non-rejection within genus is not equivalence. The prior positive branch gains over taxonomy remain distinct from these new randomization comparisons. At execution this was an analysis addendum to v0.14.

## 9 December: v0.15 integration

The five completed phylogenetic addenda are now integrated in Methods 2.8–2.9, Results 3.7–3.8, Discussion 4.3, main-text Table 3 and SI S18–S23. The title and primary genus-information claim are retained. The real-tree/null distinction, weak absolute primary-text increment, sparse within-genus mobility and incomplete magnitude calibration are explicit. No new fit or phenotype claim. Original v0.14 files and all five original report/receipt packages are preserved. Prior addendum descriptions above document their state at execution. [Integration record](../docs/MOIS_V015_PHYLOGENETIC_INTEGRATION_20261209.md). Next: independent source qualification, not further mining of the matched cohorts.

## Independent-source qualification after v0.15

[Completed source audit](../docs/MOIS_INDEPENDENT_FLORA_SUPPORT_RESULTS_20261209.md) · [fixed design](../docs/MOIS_INDEPENDENT_FLORA_SUPPORT_DESIGN_20261209.md) · [successful run](https://github.com/zuizui0223/mois/actions/runs/48318775619). Exact October 2023 Baseflor workbook recovered at pinned SHA256; 923 new native keys and 686 exact TPL tips disjoint from mapped prior BHL identities, 1,147 cells and 3,948 edges. Only three northern sectors qualify; all frames remain structural HOLD for the fixed six-sector replication. No biological prediction outcomes opened. Distinguish a future fixed northern-region target from global replication; generic floral colour and shared GBIF memberships are not independent petal-level or distribution validation. v0.15 remains unchanged.

## Completed northern Baseflor replication after v0.15

[Independent-label results](../docs/MOIS_BASEFLOR_NORTHERN_REPLICATION_RESULTS_20261209.md) · [fixed design](../docs/MOIS_BASEFLOR_NORTHERN_REPLICATION_DESIGN_20261209.md) · [successful run](https://github.com/zuizui0223/mois/actions/runs/48325868908). 686 BHL-disjoint mapped identities, 1,147 cells, 3,948 edges in the three prespecified northern sectors. Original qualification ZIP and its four CSV hashes reverified. The real genus-block positions outperform constrained assignments in both photo and Baseflor four-colour signed prediction under pooled-edge and equal-sector weighting (Holm8 .040 each); the within-genus photo tests also pass, text tests do not. Equal-sector gains over variance-scaled taxonomy are +2.10%/+2.93%, pooled +0.47%/+1.27% with zero-inclusive fixed-loss ranges. **The genus-prior cell-composition gain does not replicate:** pooled -10.40%/-3.26%; equal-sector -25.59%/-1.17%. Revise the interpretation of absolute versus signed composition at the next manuscript integration. Source/target cohorts and distribution data remain selected; no independent occurrence or expert phenotype validation. Global six-sector HOLD and v0.15 preserved.

## 10 December: v0.16 integration and next decisive test

[Integration record](../docs/MOIS_V016_BASEFLOR_INTEGRATION_20261210.md). Methods 2.10, Results 3.9, Table 4 and SI S24–S25 incorporate the completed northern study, with revised title, abstract, discussion and conclusions. Positive BHL absolute gains and negative northern absolute gains are retained. The new signed result is conditional on selected taxa, known memberships and model/reference; no direct identical-model comparison of intrinsic absolute versus relative predictability has been performed. Next: a pre-fixed paired common-predictor error decomposition, not a search for another favourable model. No new fits, new occurrence source, main merge or submission in this revision.

## 10 December: common-predictor error decomposition

[Completed results](../docs/MOIS_COMMON_PREDICTOR_ERROR_DECOMPOSITION_RESULTS_20261210.md) · [design](../docs/MOIS_COMMON_PREDICTOR_ERROR_DECOMPOSITION_DESIGN_20261210.md) · [run](https://github.com/zuizui0223/mois/actions/runs/48456345807). Identical donor fits and endpoint predictions on 732/1,149 BHL and 686 Baseflor tips. Baseflor genus-prior pooled level/signed gains -5.65/+3.01% (photo), -3.00/+4.80% (text); equal-sector -28.75/+8.44% and -0.66/+7.00%. Increased sector mean-bias loss accounts for absolute deterioration while centered loss falls. Combined and incremental branch comparisons do not establish a general signed-over-level advantage. Prior result archives and 24 original losses verified, all affine target scores valid. This is a completed addendum to v0.16; integrate the bounded result, not a universal law.

## 10 December: v0.17 integration

[Integration and verification record](../docs/MOIS_V017_COMMON_PREDICTOR_INTEGRATION_20261210.md). Main title and abstract revised; Methods 2.11, Results 3.10, Table 5 and SI S26 added. Discussion separates regional bias, centered variation and actual tree-position information. The common-predictor test replaces the earlier untested cancellation hypothesis. A condensed main retains the core broad-catalogue, BHL and Baseflor evidence; S27 reproduces the shortened earlier technical passages verbatim. No new model fit or new source. The full six-sector replication remains HOLD. No universal signed advantage, causal selection or independent occurrence claim. Next distinct inference question, if pursued: compare the same fixed tree-position nulls for absolute and centered losses as well as signed losses; do not reopen broad predictor searches.

## 10 December: common-predictor four-loss tree-position nulls

[Results](../docs/MOIS_TREE_POSITION_ERROR_PARTITION_RESULTS_20261210.md) · [fixed design](../docs/MOIS_TREE_POSITION_ERROR_PARTITION_DESIGN_20261210.md) · [run](https://github.com/zuizui0223/mois/actions/runs/48483613860). Two fixed cohorts completed; inclusive BHL pending at the saved snapshot. In northern Baseflor equal-sector genus-block tests, photo centered/signed and text absolute/mean-bias losses favor actual tree positions under Holm32; text signed is .050. Strict BHL has no Holm32 pass. Do not infer a difference between endpoints from significance patterns, or a universal signed advantage. Prior signed-only correction families remain distinct. v0.17 preserved.

## 10 December: four-loss tree-position nulls completed

[Final three-cohort results](../docs/MOIS_TREE_POSITION_ERROR_PARTITION_RESULTS_20261210.md) · [design](../docs/MOIS_TREE_POSITION_ERROR_PARTITION_DESIGN_20261210.md) · [successful run](https://github.com/zuizui0223/mois/actions/runs/48483613860). All 3,184 archived null losses and 96 real losses replayed. Strict BHL 0/32; inclusive BHL 2/32 (text signed, both weights, genus-block Holm .032); northern Baseflor 9/32 (7 below .05, 2 at .050). Actual positions also predict text level/mean error and photo centered variation in Baseflor equal-sector comparisons. No exclusive signed advantage or formal difference-of-effects test. Global six-sector Baseflor gate remains HOLD. v0.17 retained; prior incomplete snapshot is now historical.

## 10 December: v0.18 four-loss integration

[Integration and verification record](../docs/MOIS_V018_FOUR_LOSS_TREE_INTEGRATION_20261210.md). All three completed cohorts, Methods 2.12, Results 3.11 and SI S28; abstract, discussion, conclusions and archive-status statements updated. The regional-bias result remains the central matched-predictor finding. The actual-tree claim now includes non-signed losses in Baseflor and the non-rejection in strict BHL. All earlier main tables and figures retained. No new fits or further outcome mining. Next phase: a bounded submission-evidence and presentation audit, including raw label provenance, independent validation limits and reviewer-accessible archive inventory, rather than another exploratory permutation family.
