# Lineage sensitivity of the yellow/orange plus red/pink gradient

The original slope was +1.521 [0.917, 2.124] across 4,130 cells. No one source genus or assigned family was necessary for a positive association. The magnitude depended strongly on a small group of lineages.

| Omission | YR keys removed | Cells | Refit [nominal 95% CI] |
|---|---:|---:|---:|
| Lonicera |3|4125|1.242 [0.704, 1.780]|
| Top three genera |5|4122|0.866 [0.373, 1.359]|
| Top five genera |7|4104|0.565 [0.049, 1.080]|
| Top three families |9|3973|0.972 [0.468, 1.477]|
| Top five families |15|3914|0.589 [0.033, 1.144]|
| Five genera with most negative Y-only slopes |1|4090|1.543 [0.908, 2.179]|

The five largest original contributions were Lonicera (+0.345), Warszewiczia (+0.237), Lotus (+0.201), Palicourea (+0.195) and Anacardium (+0.194). Together they account for 1.172 of 1.521 points with the original denominator. These are signed contributions, not variance explained. The leading families were Rubiaceae, Caprifoliaceae, Rosaceae, Anacardiaceae and Acanthaceae. Caprifoliaceae caused the largest refitted slope reduction among families. Removing Rubiaceae alone left +1.387.

All 374 individual genus omissions and all 93 individual family omissions retained positive nominal lower limits. Of the 634 Y keys, 409 had exact tree matches, 183 additional keys received a family by genus, and 42 remained unresolved. Removing the unresolved group left +1.678. Joint removal of the top five genera retained positive lower limits in all 12 designs. Top-five family removal yielded positive estimates in all 12 (0.460 to 0.658), with positive lower limits in eight. Removing the five genera with the most negative Y-only slopes left positive lower limits throughout. This last result tests a concentrated denominator explanation only. A diffuse denominator effect remains possible.

## Design

We estimated the cell percentage of yellow/orange keys (Y) mentioning exactly yellow/orange and red/pink (YR) in the expanded BHL perianth sample. This is a property of taxon-level records. The primary model uses 100-km cells, 500-km sector-specific fixed effects and 1,000-km clustered nominal intervals. Units are percentage points per original SD of log(1 + annual precipitation), adjusting for temperature, elevation and log(1 + matched richness).

For each lineage, contribution is the slope of its YR count divided by all Y keys in each cell, times 100. Contributions sum to the original slope. The fixed column removes only this numerator contribution. The solo column measures the slope of that lineage's Y-only keys as a percentage of all matched keys. It has a different denominator.

The refit removes every key assigned to the lineage, recalculates all four colour counts, matched richness and log richness, reapplies the matched richness and minimum per-colour thresholds and removes newly singleton fixed-effect blocks. Background parent eligibility, climate scaling and the regional frame remain fixed. We tested each lineage containing Y in the primary model. We froze the five largest positive contribution ranks and the five most negative solo ranks from that model for the other designs. Cumulative omissions are exploratory stress tests, selected using these data. The 12 designs overlap. Intervals do not account for ranking or source uncertainty.

Families use exact TPL binomials followed by unambiguous genus-level assignments. Unresolved keys remain in the baseline and are checked as a separate bin where present. Source genera are retained. The [original YR slopes](../results/mois_yellow_tree_20261218.csv) were checked to absolute tolerance 1e-9 before deletion.


[Aggregation run](https://github.com/zuizui0223/mois/actions/runs/50272359458) · [Offline fit](../scripts/analysis/mois_yellow_influence_fit_20261218.py) · [Full results](../results/mois_yellow_influence_20261218.csv). Input yellow-influence.zip SHA256 dd0c4adff408a8f257efee100492877fdcc3287ad0f80bd7ddd95ec84cc2b739. This temporary archive contains cell aggregates. These results concern colour descriptions, without evidence of individual flower patterns or selection.
