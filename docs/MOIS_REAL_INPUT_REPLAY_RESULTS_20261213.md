# MOIS — completed real-data derived-input replay (13 December 2026 JST)

**PASS: all fixed rainfall results reproduced.** [Design](MOIS_REAL_INPUT_REPLAY_DESIGN_20261213.md) · [successful run 49059032287](https://github.com/zuizui0223/mois/actions/runs/49059032287) · [source code](../scripts/analysis/mois_real_input_replay_20261213.py) · [full log-derived receipt](../results/source_receipts/mois_real_input_replay_20261213_receipt.json). Build commit 1e7cfabf3b3b7e5ff0852970f158e47538908b3b. No new model, ecological outcome or source change. This is a rerun of the previously established BHL and northern Baseflor rainfall slope partition, not a new independent replication or an audit of every earlier MOIS analysis.

## 1. Reconstructed inputs

The job independently retrieved the eight frozen source files/archives and the three WCVP members, replayed strict native membership and Baseflor qualification, verified original input digests, and serialized three cohort matrices with their paired labels and a shared 18,577-row grid/environment frame. The 34,781 parent keys and 2,271,852 parent native incidences reproduce; 12,295 grid rows have all seven environmental variables. The original key ordering, full native footprint, equal membership, genus/range/affinity strata, seed, fixed designs and thresholds are unchanged. Preparation and replay ran in separate Python processes; replay used the serialized inputs and an extracted original numerical kernel without calling the source loaders. The logged input manifest matches across stages.

| Cohort | Matrix dimensions | Native incidences | Genera | Nonempty cells | Paired four-class agreement |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 18577 × 1129 | 175115 | 635 | 7985 | 700/1129 |
| include_generic_flower | 18577 × 1732 | 252856 | 950 | 8184 | 1106/1732 |
| baseflor_north | 18577 × 686 | 141155 | 341 | 6088 | 455/686 |

The two BHL cohorts overlap. These label agreements are selected-cohort consistency, not expert truth or new independent validation. Full matrix support is distinct from fitted cell support; 2,903/1,109 cells enter the primary within500 BHL/Baseflor models. All five cohort/threshold supports and mobile strata, and all fifteen cohort-by-design fits, match the original metadata and rainfall SD.

## 2. Real-data rerun

| Output | Rows | Numeric fields compared | Max absolute difference | Original CSV byte-identical? |
|---|---:|---:|---:|---|
| BHL slopes | 480 | 1920 | 0 | yes |
| BHL null tests | 48 | 240 | 0 | yes |
| Baseflor slopes | 120 | 480 | 5.773159728050814e-15 | no |
| Baseflor null tests | 12 | 60 | 2.020605904817785e-14 | no |
| Baseflor omission slopes | 30 | 120 | 1.3322676295501878e-15 | no |

All 2820 numeric fields pass the frozen numerical check (1e-10 times max(1, absolute reference value)); maximum difference 2.020605904817785e-14. All original p-values, Holm-adjusted p-values and joint-test covariance ranks match exactly. BHL's two original CSV digests match the new outputs exactly. The Baseflor differences are at numerical roundoff scale; its three files are **not byte-identical**. The precise cause of the tiny differences (e.g., numeric layout or operations) was not separately isolated, so no claim of byte reproducibility for Baseflor. The original committed CSVs and original receipts remain authoritative; the replay confirms their numerical results and does not overwrite them. No new biological claims.

The successful [aggregate-only replay artifact](https://github.com/zuizui0223/mois/actions/runs/49059032287/artifacts/16652818234) reports 34315 bytes and outer SHA256 34067f9ff93c8cb601253c0cc2c88c7bb7299ae619bccb9dd6307615512abebb; its new ZIP has not been separately downloaded and byte-verified in this turn. All per-file input and output hashes, ordered-key digests, aggregate margins, fit metadata and checks are preserved in the receipt.

## 3. Scope of packaging and remaining rights

No reconstructed species-level matrices, label arrays, raw workbook or occurrence records were uploaded. The transient workspace held the derived files during the run; they are not downloadable from this aggregate artifact. The code, explicit input schema, manifests and source recovery commands are sufficient for authorized users who can recover the same frozen sources to repeat the local two-stage procedure. Some upstream artifacts are time-limited and access-dependent; this is not yet a permanently available input archive or anonymous reviewer deposit. It verifies fresh regression/999-draw conditional ranks for the rainfall analyses only, not new label validity, all earlier predictive models, or the original image classification pipeline.

See the [source-rights inventory](MOIS_RAINFALL_INPUT_RIGHTS_INVENTORY_20261213.md) for the next publication gate. The v0.20 manuscript and previous review-stage packages remain unchanged. Do not upload the combined input tables under a blanket open license before verifying source-specific rights, publisher attribution and code/data terms.
