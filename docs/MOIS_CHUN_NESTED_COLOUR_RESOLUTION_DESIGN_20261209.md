# MOIS × CHUN nested colour resolution: fixed comparison design (2026-12-09)

This is a retrospective extension of the [exact-backbone bridge](MOIS_CROSSREPO_PHYLOGENETIC_MEMORY_RESULTS_20261209.md), not a new preregistration or a reopening of turnover's frozen BIEN programme. The analysis code was committed before the new outcome was read, at 325f96c9783e75c9337ef1e10c85f2f418f3f1c0; workflow commit 24e04bd3b69d1e082f4102494bd86bac884232cd. [Run 48297419066](https://github.com/zuizui0223/mois/actions/runs/48297419066).

## Biological question

CHUN found that the scale of visible or biochemical phenotype representation carrying phylogenetic information varies among radiations. MOIS asks how an explicitly nested visible-colour representation retains phylogenetic information and changes geographically aggregated composition. turnover provides the patristic-distance/dissimilarity convention and exact TPL source. The new test uses the same known native occurrences and exact tree tips, not the molecular data of CHUN.

## Frozen inputs and hierarchy

Reuse the original 732 exact-tip petal/corolla matched pool (primary) and 1,149 generic-flower exact-tip pool (overlapping sensitivity). No bronze labels in this selected four-class comparison. No new grafts. TPL source and SHA gates follow the previous successful workflow.

- 2 states: white / nonwhite.
- 4 states: white / yellow-orange / red-pink-magenta / blue-purple.
- 8 states: white / yellow / orange / red / pink / magenta / purple / blue.
- Botanical text supports the 2 and 4 operational categories; the 8-state analysis is photographic only. Do not create fine botanical states from broad text.

All marginal family comparisons require >=20 shared tips, nonconstant patristic distances and >=10 same-label and >=10 different-label pairs in all five representations, with identical family and pair support. This differs from the previous broad4 eligibility. Conditional refinements use only pairs sharing the parent state, with >=10 same-child and >=10 different-child pairs and nonconstant distances; eligible families can differ among refinements. The conditional 2->4 and 4->8 tests are distinct from comparing marginal AUCs.

## Endpoints

1. Within-family AUC = probability that a different-state pair has larger patristic distance than a same-state pair, with half credit for ties. Spearman rho between distance and binary mismatch provides the turnover-style diagnostic. Equal-family means, 999 synchronized whole-tip permutations of nested labels within family or within genus; label counts and hierarchy retained. Marginal AUC changes are descriptive, and paired permutation ranges address the no-association exchangeability null, not equality of true AUCs.
2. Conditional child AUC within identical parent states. Whole-child-state shuffles within parent (or genus × parent) preserve parent membership, tested pair set and child counts. Report numbers of potentially mobile tips (groups with >1 observed child state), which do not measure effective number of independent permutations. Holm within cohort, within marginal/conditional test family and within null family, not across the entire historical project.
3. Geographic colour TV at 100, 200, 500, 1,000 and 2,000 projected km on the exact same species memberships, eligible cells and same-sector axial pairs across resolutions. Common origin-direction anchors sensitivity. Nested TV must be nondecreasing under refinement by algebra, not necessarily by ecology. Q = squared compositional difference, T = squared membership difference. Use global fixed-count and genus-preserving exact Q expectations, and for finer palettes parent-state and genus × parent-state expectations. These preserve the coarse geographic assignments and child counts; descriptive excess and growth, not independent geographic inference or causal convergence. No new permutation P-values for geographic Q.
4. Reproduce all 20 prior broad4 lag/source means and exact native cell/incidence denominators. No claims of gene expression, pigment concentration, perceptual functional equivalence, causal selection or a universal preferred resolution.

## Deliverables

The [script](../scripts/analysis/mois_nested_colour_resolution_20261209.py) and [workflow](../.github/workflows/mois-nested-colour-resolution-20261209.yml) produce family rows, marginal/conditional summaries, paired resolution changes, geographic contrast/expectation tables, growth summaries and a receipt. The execution subsequently completed successfully. See [actual results](MOIS_CHUN_NESTED_COLOUR_RESOLUTION_RESULTS_20261209.md) and [log-derived receipt](../results/source_receipts/mois_nested_colour_resolution_20261209_log_receipt.json). The previous MOIS v0.14, CHUN, and turnover originals remain unchanged.
