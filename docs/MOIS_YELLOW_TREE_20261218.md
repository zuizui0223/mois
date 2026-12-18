# Which records account for the yellow/orange rainfall gradient?

In the 4,130-cell BHL comparison, the multiple-class share of yellow/orange records rose by 2.534 points per SD. Sets mentioning red/pink contributed +2.835 [1.961, 3.709]. The other multiple-class sets contributed −0.301 [−1.498, 0.896]. The red grouping is a post hoc summary.

| Exact set | Keys | Contribution | Holm p across 84 |
|---|---:|---:|---:|
| Y only |318|−2.534|complement|
| YW |68|−0.026|1|
| YR |75|+1.521|.000121|
| YWR |22|+0.733|.153|
| YB |53|+0.426|1|
| YWB |54|−0.702|1|
| YRB |15|+0.214|1|
| YWRB |29|+0.368|1|

YR alone contributed +1.319 to +1.868 in all 12 overlapping designs (largest Holm-84 p = .00407). Among *all* keys the YR estimate was smaller and did not survive the 84-test correction in the primary model. A decline in Y alone also changes the conditional proportion. There is no demonstrated increase in bicoloured individuals.

The genus expectation was +2.258 versus +2.534 observed. The residual was +0.276 [−0.386, 0.937], permutation p = .625. Only 216 of 634 keys across 374 genera could exchange multiple-class status. Across designs raw permutation p was at least .602. This in-sample decomposition cannot estimate a causal fraction or establish absence of within-genus sorting.

Exact tree matches covered 409 keys (211 multiple, 255 genera, 82 families) on the same 4,130 cells. The observed slope was +2.353. Expectations were +0.748 by family, +1.169 for 61 clades at 80% root depth, +2.127 for 218 clades at 95%, and +2.401 by genus. The 50% cut yielded one group and was dropped. Only 121 tree-matched keys could exchange status within genera. Finer partitions have more fixed labels by construction. The tree comparison does not demonstrate an independent phylogenetic effect.

## What was tested

The expanded BHL perianth sample has 1,974 matched keys. Each of the 634 keys mentioning yellow/orange (Y) contributes to exactly one set. W is white, R red/pink and B blue/purple. Different hues can come from separate organs, individuals or descriptions. Single-class records can include multiple words in one broad class.

The main response is the fraction of Y keys with another class. Each combination uses the same Y denominator, so the seven slopes sum to the original conditional slope. The all_ rows instead divide by all matched keys. We use the same 100-km cells, 500-km fixed effects, 1,000-km clustered intervals and covariates as the [four-colour analysis](MOIS_MULTI_HUE_20261218.md). Effects are percentage points per SD of log(1 + annual rainfall). Holm correction covers seven combinations per design and separately all 84 combination-by-design tests for each denominator. Nominal intervals condition on membership.

For each Y key we replaced its multiple-class indicator by the proportion of multiple-class records among Y keys of its genus. This holds local Y membership fixed, unlike the earlier ratio of expected counts over all species. Subtracting this expectation gives the residual. We shuffled the indicator 999 times within genera, keeping each key's entire geographic footprint intact. The two-sided test uses absolute departures from the analytical expectation. For exact name matches to GBOTB.extended.TPL we repeated the analysis by family, genus and clades defined at 50%, 80% and 95% of median root-to-tip length. The 80% cut and genera also have permutation tests. The 36 tests across all designs form one Holm family. Small clades and singleton genera limit exchangeability. Clade composition is descriptive and cannot identify an evolutionary constraint.


[Grid workflow](https://github.com/zuizui0223/mois/actions/runs/50269529345) · [Fit](../scripts/analysis/mois_yellow_tree_fit_20261218.py) · [Estimates](../results/mois_yellow_tree_20261218.csv). The temporary yellow-tree.zip digest was b946303014a1faadcd0147900d19a31fc52693b368be116c35d5fdb81b8ddd4b. All 12 reference slopes reproduced to absolute tolerance 1e-9. The previous Baseflor comparison did not independently confirm the colour-specific pattern.
