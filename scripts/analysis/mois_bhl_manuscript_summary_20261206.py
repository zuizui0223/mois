#!/usr/bin/env python3
"""Verify archived aggregate outputs and build MOIS manuscript tables/Figure S13.

This script reads the completed 2026-12-06 BHL analysis outputs only. It does
not load species-level inputs, fit models, permute labels, or download data.
Dependencies: Python standard library and matplotlib (figure export).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE_SHA256 = "8673a54ea186977b0ec75f35d98fbf7bedf316ee8d61fcb5f961accd177127b2"
RECEIPT_SHA256 = "61af486161b3e132f05e62f00e0dbd2d9e4502b1081b1c6b68d0392463e2de37"
RUN_URL = "https://github.com/zuizui0223/mois/actions/runs/47629252207"
ARTIFACT_URL = RUN_URL + "/artifacts/15978727419"
SOURCE_COMMIT = "0e95ac32b1fd2a30aff13334b43876db338e6450"
PALETTE = ("white", "yellow_orange", "red_pink", "blue_purple")
COHORTS = (
    "explicit_perianth_20", "explicit_perianth_50",
    "include_generic_flower_20", "include_generic_flower_50",
)
LABELS = ("photo", "external")
LAGS = (100, 200, 500, 1000, 2000)
COLOURS = {"photo": "#336DAD", "external": "#16846C", "species": "#565A62"}
COHORT_TITLES = (
    "Petal/corolla, ≥20", "Petal/corolla, ≥50",
    "+ generic flower, ≥20", "+ generic flower, ≥50",
)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict]) -> None:
    require(bool(rows), "No rows for " + str(path))
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def metadata(receipt: dict, cohort: str) -> dict:
    reference, threshold = cohort.rsplit("_", 1)
    return receipt["cohorts"][reference]["thresholds"][threshold]


def verify_inputs(source: Path, archive: Path | None) -> tuple[dict, dict]:
    require(digest(source / "receipt.json") == RECEIPT_SHA256,
            "Source receipt differs from the completed workflow artifact")
    receipt = json.loads((source / "receipt.json").read_text(encoding="utf-8"))
    expected = receipt["output_sha256"]
    require(len(expected) == 12, "Expected 12 aggregate CSV files")
    require({p.name for p in source.glob("*.csv")} == set(expected),
            "Aggregate CSV inventory differs from receipt")
    for name, sha in expected.items():
        require(digest(source / name) == sha, "CSV digest mismatch: " + name)
    manifest = {
        "workflow_commit": SOURCE_COMMIT,
        "workflow_run_url": RUN_URL,
        "artifact_id": 15978727419,
        "artifact_url": ARTIFACT_URL,
        "expected_archive_sha256": ARCHIVE_SHA256,
        "archive_bytes_verified_in_this_execution": archive is not None,
        "receipt_sha256": RECEIPT_SHA256,
        "aggregate_csv_count": 12,
        "all_aggregate_csv_sha256_verified": True,
        "input_sha256": {"receipt.json": RECEIPT_SHA256, **expected},
    }
    if archive is not None:
        require(digest(archive) == ARCHIVE_SHA256, "Artifact ZIP digest mismatch")
        with zipfile.ZipFile(archive) as z:
            require(z.testzip() is None, "Artifact ZIP CRC failure")
            require(set(z.namelist()) == {"receipt.json", *expected},
                    "Artifact ZIP inventory mismatch")
            for name in z.namelist():
                require(z.read(name) == (source / name).read_bytes(),
                        "Repository file differs from artifact ZIP: " + name)
        manifest["archive_bytes"] = archive.stat().st_size
        manifest["archive_crc_verified"] = True
        manifest["all_13_files_byte_identical_to_archive"] = True
    return receipt, manifest


def summarize(source: Path, receipt: dict) -> dict:
    growth, pooled, transfer, turnover, agreement, confusion_long = [], [], [], [], [], []
    for cohort in COHORTS:
        meta = metadata(receipt, cohort)
        reference, threshold = cohort.rsplit("_", 1)
        tr = read_csv(source / (cohort + "_transfer.csv"))
        tv = read_csv(source / (cohort + "_turnover.csv"))
        require(len(tv) == 20, cohort + ": expected 20 turnover rows")
        for row in tr:
            entry = {"cohort": cohort}
            for key, value in row.items():
                entry[key] = (value if key == "label_source" else
                              int(value) if key in {"zone", "cells", "train_keys", "test_keys",
                                                    "test_keys_with_training_congener"} else float(value))
            require(math.isclose(entry["relative_gain"],
                                 1 - entry["genus_mse"] / entry["global_mse"], abs_tol=1e-12),
                    cohort + ": sector gain mismatch")
            require(entry["train_keys"] + entry["test_keys"] == meta["common_native_keys"],
                    cohort + ": training/testing pool does not partition native keys")
            transfer.append(entry)
        for row in tv:
            entry = {"cohort": cohort}
            for key, value in row.items():
                entry[key] = (value if key in {"support", "label_source"} else
                              int(value) if key in {"lag_km", "pairs"} else float(value))
            require(entry["colour_tv"] <= entry["species_tv"] + 1e-12,
                    cohort + ": categorical contraction failure")
            turnover.append(entry)
        for label in LABELS:
            sectors = [r for r in transfer if r["cohort"] == cohort and r["label_source"] == label]
            cells = sum(r["cells"] for r in sectors)
            require(cells == meta["eligible_parent_cells"], cohort + ": evaluation cell mismatch")
            global_mse = math.fsum(r["cells"] * r["global_mse"] for r in sectors) / cells
            genus_mse = math.fsum(r["cells"] * r["genus_mse"] for r in sectors) / cells
            pooled.append({
                "cohort": cohort, "label_source": label, "cells": cells,
                "global_mse": global_mse, "genus_mse": genus_mse,
                "relative_gain": 1 - genus_mse / global_mse,
                "improved_sectors": sum(r["genus_mse"] < r["global_mse"] for r in sectors),
                "eligible_sectors": len(sectors),
                "smallest_sector_cells": min(r["cells"] for r in sectors),
                "largest_sector_cells": max(r["cells"] for r in sectors),
            })
            for support in ("all_pairs", "common_anchors"):
                rows = [r for r in turnover if r["cohort"] == cohort
                        and r["label_source"] == label and r["support"] == support]
                require(tuple(r["lag_km"] for r in rows) == LAGS, "Lag inventory mismatch")
                if support == "common_anchors":
                    require(all(r["pairs"] == meta["common_anchors"] for r in rows),
                            "Common anchor-direction mismatch")
                a, b = rows[0], rows[-1]
                delta = {k: b[k] - a[k] for k in ("observed_Q", "expected_Q_global",
                                                 "expected_Q_genus", "expected_Q_strict")}
                require(delta["observed_Q"] > 0 and delta["expected_Q_global"] > 0,
                        "Nonpositive growth denominator")
                growth.append({
                    "cohort": cohort, "label_source": label, "support": support,
                    "minimum_common_keys": int(threshold),
                    "matched_native_pool_keys": meta["common_native_keys"],
                    "matched_native_pool_incidences": meta["common_native_incidences"],
                    "eligible_parent_cells": meta["eligible_parent_cells"],
                    "common_anchor_directions": meta["common_anchors"],
                    "pairs_100": a["pairs"], "pairs_2000": b["pairs"],
                    "species_tv_100": a["species_tv"], "species_tv_2000": b["species_tv"],
                    "colour_tv_100": a["colour_tv"], "colour_tv_2000": b["colour_tv"],
                    "observed_Q_growth": delta["observed_Q"],
                    "global_expected_Q_growth": delta["expected_Q_global"],
                    "genus_expected_Q_growth": delta["expected_Q_genus"],
                    "strict_expected_Q_growth": delta["expected_Q_strict"],
                    "observed_over_global_growth": delta["observed_Q"] / delta["expected_Q_global"],
                    "genus_over_observed_growth": delta["expected_Q_genus"] / delta["observed_Q"],
                    "strict_over_observed_growth": delta["expected_Q_strict"] / delta["observed_Q"],
                })
        for lag in LAGS:
            for support in ("all_pairs", "common_anchors"):
                rows = [r for r in turnover if r["cohort"] == cohort and r["lag_km"] == lag
                        and r["support"] == support]
                require(len(rows) == 2 and rows[0]["pairs"] == rows[1]["pairs"]
                        and rows[0]["species_tv"] == rows[1]["species_tv"],
                        "Photo and external support mismatch")
        if threshold != "20":
            continue
        cm = read_csv(source / (cohort + "_confusion.csv"))
        require(tuple(r["external"] for r in cm) == PALETTE, "Confusion matrix class order")
        total = sum(int(r[k]) for r in cm for k in PALETTE)
        diagonal = sum(int(r[r["external"]]) for r in cm)
        require(total == meta["single_class_n"] and diagonal == meta["single_class_agree"],
                "Confusion matrix disagrees with receipt")
        bhl_counts = {r["external"]: sum(int(r[k]) for k in PALETTE) for r in cm}
        photo_counts = {k: sum(int(r[k]) for r in cm) for k in PALETTE}
        agreement.append({
            "reference": reference, "matched_names": meta["matched_names"],
            "single_class_n_before_native_filter": total, "single_class_agree": diagonal,
            "agreement_fraction": diagonal / total,
            "set_compatibility_n": meta["set_compatibility_n"],
            "set_compatible": meta["set_compatible"],
            "set_compatibility_fraction": meta["set_compatible"] / meta["set_compatibility_n"],
            **{"bhl_" + k + "_count": bhl_counts[k] for k in PALETTE},
            **{"photo_" + k + "_count": photo_counts[k] for k in PALETTE},
        })
        for row in cm:
            for colour in PALETTE:
                confusion_long.append({"reference": reference, "bhl_class": row["external"],
                                       "photo_class": colour, "species": int(row[colour])})
    require(len(growth) == 16 and len(pooled) == 8 and len(agreement) == 2,
            "Summary row counts changed")
    return {"growth_comparison": growth, "pooled_transfer": pooled,
            "sector_transfer": transfer, "turnover": turnover,
            "agreement_summary": agreement, "confusion_long": confusion_long}


def draw_figure(summary: dict, figures: Path) -> list[Path]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.titlesize": 10.5, "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .7, "svg.fonttype": "none", "pdf.fonttype": 42,
        "svg.hashsalt": "MOIS_BHL_FigS13_20261206", "savefig.facecolor": "white",
    })
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.6))
    fig.subplots_adjust(left=.17, right=.98, bottom=.09, top=.87, wspace=.54, hspace=.43)
    fig.suptitle("Botanical descriptions and photographic labels on matched native records",
                 x=.52, y=.975, fontsize=13, fontweight="bold")
    fig.text(.52, .943, "Four broad colour classes • identical memberships within each label comparison",
             ha="center", fontsize=9.5, color="#454850")
    handles = [Line2D([], [], color=COLOURS["photo"], marker="o", linewidth=1.7,
                      markersize=5, label="Photographic labels"),
               Line2D([], [], color=COLOURS["external"], marker="s", linewidth=1.7,
                      markersize=5, label="BHL botanical-text labels")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, .927),
               ncol=2, frameon=False, fontsize=9.5)

    ax = axes[0, 0]
    primary = [r for r in summary["turnover"] if r["cohort"] == "explicit_perianth_20"
               and r["support"] == "all_pairs"]
    photo = [r for r in primary if r["label_source"] == "photo"]
    ax.plot(LAGS, [r["species_tv"] for r in photo], color=COLOURS["species"], marker="D",
            linestyle="--", linewidth=1.5, markersize=4, label="Species composition")
    for label, marker in (("photo", "o"), ("external", "s")):
        rows = [r for r in primary if r["label_source"] == label]
        ax.plot(LAGS, [r["colour_tv"] for r in rows], color=COLOURS[label], marker=marker,
                linewidth=1.8, markersize=5)
    ax.set_xscale("log")
    ax.set_xticks(LAGS, ["100", "200", "500", "1,000", "2,000"])
    ax.minorticks_off()
    ax.set_ylim(0, .82)
    ax.set_yticks([0, .2, .4, .6, .8])
    ax.set_xlabel("Projected cardinal grid offset (km)")
    ax.set_ylabel("Mean total variation")
    ax.set_title("A  Turnover in the primary matched cohort", loc="left", pad=10, fontweight="bold")
    ax.legend(loc="upper left", frameon=False, fontsize=8.5)
    ax.text(.03, .32, "Petal/corolla fields; ≥20 matched keys/cell\n2,987 eligible cells; pair support varies with lag",
            transform=ax.transAxes, fontsize=8.2, color="#454850", va="top")
    ax.grid(axis="y", alpha=.18, linewidth=.6)

    ax = axes[0, 1]
    ax.axvline(1, color="#6B6B6B", linestyle="--", linewidth=1, zorder=0)
    for i, cohort in enumerate(COHORTS):
        for label, shift in (("photo", -.14), ("external", .14)):
            rows = {r["support"]: r for r in summary["growth_comparison"]
                    if r["cohort"] == cohort and r["label_source"] == label}
            vals = [rows[s]["observed_over_global_growth"] for s in ("all_pairs", "common_anchors")]
            ax.plot(vals, [i + shift] * 2, color=COLOURS[label], linewidth=.8, alpha=.5)
            ax.scatter(vals[0], i + shift, color=COLOURS[label], s=38, marker="o", zorder=3)
            ax.scatter(vals[1], i + shift, edgecolor=COLOURS[label], facecolor="white",
                       s=40, marker="s", linewidth=1.4, zorder=4)
    ax.set_yticks(range(4), COHORT_TITLES)
    ax.set_ylim(3.6, -.6)
    ax.set_xlim(.8, 2.2)
    ax.set_xticks([1, 1.5, 2])
    ax.set_xlabel("Observed / global-expected growth in mean Q")
    ax.set_title("B  Growth from 100 to 2,000 projected km", loc="left", pad=10, fontweight="bold")
    ax.grid(axis="x", alpha=.15, linewidth=.6)
    ax.legend(handles=[Line2D([], [], color="#555555", marker="o", linestyle="none",
                              markersize=5, label="All eligible axial pairs"),
                       Line2D([], [], color="#555555", marker="s", markerfacecolor="white",
                              linestyle="none", markersize=5, label="Common anchor-directions")],
              loc="lower right", bbox_to_anchor=(1.02, -.30), frameon=False, fontsize=8.0)

    ax = axes[1, 0]
    for i, cohort in enumerate(COHORTS):
        for label, shift in (("photo", -.17), ("external", .17)):
            row = next(r for r in summary["pooled_transfer"]
                       if r["cohort"] == cohort and r["label_source"] == label)
            gain = 100 * row["relative_gain"]
            ax.barh(i + shift, gain, height=.29, color=COLOURS[label], alpha=.90)
            ax.text(gain + .25, i + shift, f"{gain:.2f}%", va="center", fontsize=8.5,
                    color=COLOURS[label], fontweight="medium")
    ax.set_yticks(range(4), COHORT_TITLES)
    ax.set_ylim(3.55, -.55)
    ax.set_xlim(0, 19.2)
    ax.set_xticks([0, 5, 10, 15])
    ax.set_xlabel("Cell-weighted pooled MSE reduction (%)")
    ax.set_title("C  Gain from training-only genus information", loc="left", pad=10, fontweight="bold")
    ax.grid(axis="x", alpha=.18, linewidth=.6)
    ax.set_axisbelow(True)

    ax = axes[1, 1]
    rows = [r for r in summary["sector_transfer"] if r["cohort"] == "explicit_perianth_20"]
    zones = sorted({r["zone"] for r in rows})
    for i, zone in enumerate(zones):
        for label, shift, marker in (("photo", -.10, "o"), ("external", .10, "s")):
            row = next(r for r in rows if r["zone"] == zone and r["label_source"] == label)
            gain = 100 * row["relative_gain"]
            ax.scatter(gain, i + shift, color=COLOURS[label], marker=marker, s=35, zorder=3)
            ax.text(gain + 1, i + shift, f"{gain:.1f}", va="center", color=COLOURS[label], fontsize=8.0)
    labels = [f"Sector {z} (n={next(r['cells'] for r in rows if r['zone'] == z):,})" for z in zones]
    ax.set_yticks(range(6), labels)
    ax.set_ylim(5.5, -.5)
    ax.set_xlim(0, 54)
    ax.set_xticks([0, 10, 20, 30, 40, 50])
    ax.set_xlabel("Sector-specific MSE reduction (%)")
    ax.set_title("D  Primary cohort: each geographic sector", loc="left", pad=10, fontweight="bold")
    ax.grid(axis="x", alpha=.18, linewidth=.6)
    fig.text(.09, .025, "Q = squared colour-composition contrast. Ratios and gains are descriptive; no uncertainty intervals are estimated here.",
             ha="left", fontsize=8.2, color="#454850")
    figures.mkdir(parents=True, exist_ok=True)
    stem = figures / "FigS13_independent_bhl"
    outputs = []
    for suffix in ("png", "pdf", "svg"):
        path = stem.with_suffix("." + suffix)
        meta = {"Creator": "MOIS aggregate-output manuscript summary"}
        if suffix == "pdf":
            meta.update({"CreationDate": None, "ModDate": None})
        if suffix == "svg":
            meta["Date"] = "2026-12-06"
        fig.savefig(path, dpi=240, metadata=meta)
        outputs.append(path)
    plt.close(fig)
    return outputs


CAPTION = """# Figure S13. Botanical-text and photographic labels on matched native records

**(A)** Mean species and four-class colour total variation across 100, 200, 500, 1,000 and 2,000 km cardinal grid offsets in EPSG:6933, using the primary petal/corolla cohort and at least 20 matched keys per evaluation cell. The matched native pool contains 1,129 source keys and 175,115 incidences across its full native footprint. Evaluation is restricted to 2,987 cells that also contained at least 100 keys in the original native catalogue; the 175,115 incidences are not all within those eligible cells. Positive horizontal/vertical pairs must remain within the same coordinate sector. Pair counts decrease from 3,411 to 756 between the endpoint offsets. These are projected offsets, not geodesic distance bins, and “all pairs” refers only to those eligible axial pairs. Categorical aggregation necessarily contracts total variation; a low colour/species ratio alone does not demonstrate ecological equivalence.

**(B)** Observed growth in pair-mean squared colour contrast, delta Q = mean Q(2,000) − mean Q(100), divided by the corresponding growth under the global fixed-count label expectation. Colours identify the label source; filled circles show all eligible axial pairs and open squares the origin–direction combinations valid at every lag. Horizontal connecting segments link the two support definitions and are not uncertainty intervals. The vertical dashed line marks a ratio of one, not a significance threshold. Cohorts differ by botanical field eligibility and the minimum number of matched keys per evaluation cell (20 or 50). Common-anchor counts are 127 and 12 for petal/corolla, and 191 and 32 when generic flower fields are included. An origin can contribute two directions. The primary photo/BHL ratios are 1.449516/0.996519 for all eligible pairs and 1.470727/1.090252 on common anchor-directions.

**(C)** Pooled cell-composition prediction error reduction from training-only genus priors relative to training-only global priors, computed as 1 − sum_z(n_z MSE_genus,z)/sum_z(n_z MSE_global,z). The four cohorts contain 2,987, 1,044, 3,707 and 1,724 evaluation cells, respectively. These are ratios of pooled losses, not means of the six sector gains. The two label sources share exactly the same species memberships and evaluation cells within each cohort.

**(D)** The corresponding primary-cohort gains separately for each of the six coarse coordinate sectors; n gives the eligible cell count. Every source key recorded anywhere within a target sector is excluded from that sector's training set. Distinct source names mapping to the same accepted WCVP identity are not additionally withheld as a group in this analysis; accepted-taxon separation is unverified, and this is a design limitation rather than evidence of measured label leakage. The same key and its label can still be used in other folds, and folds are not independent. Predictions concern unknown labels conditional on known target memberships; occurrences are not predicted. The six sectors are coordinate subdivisions, not formal biogeographic realms, and this comparison has no additional spatial buffer.

The broad palette is white, yellow/orange, red/pink/magenta and blue/purple; bronze photographic labels have no mapping. The primary external cohort requires petal/corolla fields to resolve to a single broad class across all relevant records. Any unrecognized or out-of-palette relevant field makes the species unresolved. The secondary cohort additionally admits generic flower fields. Labellum-only descriptions are excluded. Matched-cohort eligibility is selected using the full botanical-text labels before the geographic prediction splits; the held-out task is conditional on that selected cohort. BHL evidence was previously extracted by NLP and is an independent information source, not expert image truth. No new model fits, permutation draws, significance tests or confidence intervals were produced for this figure. The saved successful analysis is summarized without changing its inputs or outputs. Relative gain sizes cannot be compared as a test of which label source is more accurate because their response distributions differ.

Source: [completed workflow](https://github.com/zuizui0223/mois/actions/runs/47629252207), [artifact 15978727419](https://github.com/zuizui0223/mois/actions/runs/47629252207/artifacts/15978727419), workflow commit 0e95ac32b1fd2a30aff13334b43876db338e6450. Artifact ZIP SHA256: 8673a54ea186977b0ec75f35d98fbf7bedf316ee8d61fcb5f961accd177127b2. The 12 source CSV hashes and receipt bytes were checked before summarization. Source tables are in results/mois_independent_bhl_matched_turnover_20261206/; all plotted numerical summaries and a verification manifest are in results/mois_independent_bhl_manuscript_20261206/. Reproduce with scripts/analysis/mois_bhl_manuscript_summary_20261206.py. Numerical summaries use the full stored CSV precision rather than rounded workflow-log printouts.
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path,
                        default=ROOT / "results/mois_independent_bhl_matched_turnover_20261206")
    parser.add_argument("--out", type=Path,
                        default=ROOT / "results/mois_independent_bhl_manuscript_20261206")
    parser.add_argument("--figures", type=Path,
                        default=ROOT / "figures/mois_independent_bhl_20261206")
    parser.add_argument("--archive", type=Path, help="Optional original ZIP for byte-level archive verification")
    args = parser.parse_args()
    receipt, provenance = verify_inputs(args.source, args.archive)
    summary = summarize(args.source, receipt)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in summary.items():
        write_csv(args.out / (name + ".csv"), rows)
    figure_paths = draw_figure(summary, args.figures)
    caption = args.figures / "caption.md"
    caption.write_text(CAPTION, encoding="utf-8")
    summary_document = {
        "status": "VERIFIED_ARCHIVED_AGGREGATES_SUMMARIZED_NO_MODEL_RERUN",
        "arithmetic_precision": "Full stored CSV precision, double-precision arithmetic; not rounded log values",
        "new_model_fits": 0, "new_permutations": 0, "new_significance_tests": 0,
        "native_memberships_independently_resampled": False,
        "independent_expert_photo_truth": False,
        "pool_and_evaluation_boundary": "Native pool key/incidence counts precede eligible-cell filtering; evaluation cells require original native richness>=100 and matched richness>=20 or >=50",
        "pair_definition": "Positive x/y cardinal offsets within each coarse sector in EPSG:6933; not geodesic distance bins",
        "common_anchors_definition": "Origin-direction combinations eligible at every offset; one origin can contribute two directions",
        "pooled_gain_definition": "1 - sum(cells*genus_mse)/sum(cells*global_mse)",
        "confusion_boundary": "Exact unique-binomial matches and mappable photo labels before native restriction; agreement is not accuracy",
        "holdout_boundary": "Target-sector source keys are wholly withheld; distinct names sharing a WCVP accepted identity are not additionally withheld as a group; accepted-taxon separation is unverified",
        "cohort_selection_boundary": "Full botanical-text labels determine cohort eligibility before splitting; prediction performance is conditional on this selected cohort",
        "provenance": provenance,
        **summary,
    }
    summary_path = args.out / "summary.json"
    summary_path.write_text(json.dumps(summary_document, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    import matplotlib
    outputs = sorted(args.out.glob("*.csv")) + [summary_path, *figure_paths, caption]
    manifest = {
        **provenance, "python": platform.python_version(), "matplotlib": matplotlib.__version__,
        "summary_script_sha256": digest(Path(__file__)),
        "output_sha256": {str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p): digest(p)
                          for p in outputs},
    }
    (args.out / "verification_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": summary_document["status"],
                      "pooled_transfer": summary["pooled_transfer"],
                      "growth_rows": len(summary["growth_comparison"]),
                      "verified_source_csvs": 12,
                      "figures": [str(p) for p in figure_paths]}, indent=2))


if __name__ == "__main__":
    main()
