#!/usr/bin/env python3
"""Matched 45.01--50.00 ns analysis for dA40/dT40 at 15, 20 and 25 °C."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


SCRIPT = Path(__file__).resolve()
SSDNA = SCRIPT.parents[2]
CORE_PATH = SSDNA / "comparison" / "scripts" / "analyze_equal_window.py"
SPEC = importlib.util.spec_from_file_location("equal_window_core", CORE_PATH)
CORE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(CORE)

SEQUENCE_COLORS = {"dA40": "#c23b22", "dT40": "#2468a2"}
TEMPERATURE_COLORS = {15: "#2468a2", 20: "#777777", 25: "#c23b22"}
METRICS = [
    ("rg_A", "Radius of gyration (Å)"),
    ("end_to_end_A", "5′–3′ distance (Å)"),
    ("shape_anisotropy", "Shape anisotropy"),
    ("adjacent_stacks", "Adjacent stacked pairs"),
    ("unstacked_neighbor_fraction", "Unstacked-neighbor fraction"),
    ("outward_projection_mean", "Mean outward-base projection"),
    ("nonlocal_contact_pairs", "Nonlocal residue contacts"),
    ("syn_fraction", "syn fraction"),
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def save_figure(fig: plt.Figure, output: Path, stem: str) -> None:
    fig.tight_layout()
    fig.savefig(output / f"{stem}.png", dpi=220, bbox_inches="tight")
    fig.savefig(output / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def condition_sources(manifest: Path, workspace: Path | None) -> list[dict[str, object]]:
    records = json.loads(manifest.read_text())["conditions"]
    required = {f"{sequence}_{temperature}C" for sequence in ("dA40", "dT40") for temperature in (15, 20, 25)}
    labels = {str(record["label"]) for record in records}
    if labels != required:
        raise ValueError(f"Manifest labels must be {sorted(required)}")
    conditions = []
    for record in records:
        condition = dict(record)
        for key in ("psf", "dcd"):
            path = Path(condition[key])
            if not path.is_absolute():
                if workspace is None:
                    raise ValueError(f"Relative {key} path requires --workspace")
                path = workspace / path
            condition[key] = path.resolve()
        conditions.append(condition)
    return conditions


def summarize(result: dict[str, object], condition: dict[str, object]) -> dict[str, object]:
    frame = result["frame"]
    environment = result["environment"]
    row: dict[str, object] = {
        "sequence": condition["sequence"],
        "temperature_C": condition["temperature_C"],
        "temperature_K": {15: 288.15, 20: 293.0, 25: 298.15}[int(condition["temperature_C"])],
        "frames": len(frame),
        "source_start_ns": frame.source_time_ns.iloc[0],
        "source_end_ns": frame.source_time_ns.iloc[-1],
    }
    for metric, _ in METRICS:
        row[f"{metric}_mean"] = frame[metric].mean()
        row[f"{metric}_sd"] = frame[metric].std(ddof=1)
    for metric in ["K_within_3p5A", "Cl_within_3p5A", "waterO_within_3p5A", "K_box_molar", "Cl_box_molar"]:
        row[f"{metric}_mean"] = environment[metric].mean()
        row[f"{metric}_sd"] = environment[metric].std(ddof=1)
    return row


def periodic_audit(
    result: dict[str, object],
    info: dict[str, object],
    condition: dict[str, object],
    sample_stride: int = 10,
) -> tuple[pd.DataFrame, dict[str, object]]:
    dna = info["dna"]
    heavy = np.flatnonzero(dna.mass.to_numpy() > 2)
    selected = info["selected"]
    coordinates = result["coords"]
    dcd = CORE.DCD(info["dcd_path"])
    shifts = [np.asarray(shift) for shift in itertools.product((-1, 0, 1), repeat=3) if shift != (0, 0, 0)]
    rows = []
    for local_index in range(0, len(selected), sample_stride):
        frame_index = int(selected[local_index])
        _, box = dcd.frame(frame_index)
        xyz = coordinates[local_index, heavy].astype(float)
        nearest = min(cKDTree(xyz + box * shift).query(xyz, k=1)[0].min() for shift in shifts)
        rows.append(
            {
                "sequence": condition["sequence"],
                "temperature_C": condition["temperature_C"],
                "source_time_ns": (dcd.firststep + frame_index * dcd.stride) * 2.0e-6,
                "nearest_nonzero_image_A": nearest,
            }
        )
    dcd.close()
    table = pd.DataFrame(rows)
    summary = {
        "sequence": condition["sequence"],
        "temperature_C": condition["temperature_C"],
        "audited_frames": len(table),
        "minimum_nonzero_image_A": table.nearest_nonzero_image_A.min(),
        "fraction_below_12A": (table.nearest_nonzero_image_A <= 12.0).mean(),
        "fraction_below_4p5A": (table.nearest_nonzero_image_A <= 4.5).mean(),
    }
    return table, summary


def plot_temperature(summary: pd.DataFrame, output: Path) -> None:
    fig, axes = plt.subplots(2, 4, figsize=(15, 7.5))
    for ax, (metric, title) in zip(axes.flat, METRICS):
        for sequence in ("dA40", "dT40"):
            data = summary[summary.sequence == sequence].sort_values("temperature_C")
            ax.errorbar(
                data.temperature_C,
                data[f"{metric}_mean"],
                yerr=data[f"{metric}_sd"],
                marker="o",
                capsize=3,
                lw=1.8,
                color=SEQUENCE_COLORS[sequence],
                label=sequence,
            )
        ax.set_xlabel("Temperature (°C)")
        ax.set_ylabel(title)
        ax.set_xticks([15, 20, 25])
        ax.grid(alpha=0.2)
    axes[0, 0].legend(frameon=False)
    save_figure(fig, output, "01_temperature_response")


def plot_distributions(timeseries: pd.DataFrame, output: Path) -> None:
    selected_metrics = METRICS[:6]
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    positions = np.arange(6)
    labels = ["dA15", "dA20", "dA25", "dT15", "dT20", "dT25"]
    groups = [
        timeseries[(timeseries.sequence == seq) & (timeseries.temperature_C == temp)]
        for seq, temp in (("dA40", 15), ("dA40", 20), ("dA40", 25), ("dT40", 15), ("dT40", 20), ("dT40", 25))
    ]
    colors = [SEQUENCE_COLORS["dA40"]] * 3 + [SEQUENCE_COLORS["dT40"]] * 3
    for ax, (metric, title) in zip(axes.flat, selected_metrics):
        violin = ax.violinplot([group[metric] for group in groups], positions=positions, showmeans=True, widths=0.8)
        for body, color in zip(violin["bodies"], colors):
            body.set_facecolor(color)
            body.set_alpha(0.45)
        ax.set_xticks(positions, labels, rotation=30)
        ax.set_ylabel(title)
        ax.grid(axis="y", alpha=0.2)
    save_figure(fig, output, "02_temperature_distributions")


def plot_residue_profiles(per_residue: pd.DataFrame, output: Path) -> None:
    fields = [
        ("unstacked_neighbor_fraction", "Unstacked-neighbor occupancy"),
        ("outward_projection_mean", "Mean outward projection"),
        ("syn_occupancy", "syn occupancy"),
        ("C1_RMSF_A", "C1′ RMSF (Å)"),
    ]
    fig, axes = plt.subplots(2, 4, figsize=(17, 8), sharex=True)
    for row, sequence in enumerate(("dA40", "dT40")):
        for col, (field, title) in enumerate(fields):
            ax = axes[row, col]
            for temperature in (15, 20, 25):
                data = per_residue[(per_residue.sequence == sequence) & (per_residue.temperature_C == temperature)]
                ax.plot(data.resid, data[field], lw=1.5, color=TEMPERATURE_COLORS[temperature], label=f"{temperature}°C")
            ax.set_title(f"{sequence}: {title}")
            ax.set_xlabel("Residue")
            ax.grid(alpha=0.2)
    axes[0, 0].legend(frameon=False)
    save_figure(fig, output, "03_residue_profiles")


def plot_periodic(periodic: pd.DataFrame, output: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    for ax, sequence in zip(axes, ("dA40", "dT40")):
        for temperature in (15, 20, 25):
            data = periodic[(periodic.sequence == sequence) & (periodic.temperature_C == temperature)]
            ax.plot(data.source_time_ns, data.nearest_nonzero_image_A, marker="o", ms=2.5, lw=1.2,
                    color=TEMPERATURE_COLORS[temperature], label=f"{temperature}°C")
        ax.axhline(12.0, color="black", ls="--", lw=0.9, label="12 Å cutoff")
        ax.axhline(4.5, color="black", ls=":", lw=0.9, label="4.5 Å contact")
        ax.set_title(sequence)
        ax.set_xlabel("Production time (ns)")
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("Nearest nonzero DNA image (Å)")
    axes[0].legend(frameon=False, ncol=2, fontsize=8)
    save_figure(fig, output, "04_periodic_image_audit")


def representative_c1(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "C1'":
            rows.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    coordinates = np.asarray(rows)
    if coordinates.shape != (40, 3):
        raise ValueError(f"Expected 40 C1' atoms in {path}")
    return coordinates


def plot_representatives(output: Path) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), layout="constrained")
    for row, sequence in enumerate(("dA40", "dT40")):
        for col, temperature in enumerate((15, 20, 25)):
            label = f"{sequence}_{temperature}C"
            c1 = representative_c1(output / f"{label}_representative.pdb")
            ax = axes[row, col]
            ax.plot(c1[:, 0], c1[:, 2], color=SEQUENCE_COLORS[sequence], lw=1.6)
            scatter = ax.scatter(c1[:, 0], c1[:, 2], c=np.arange(1, 41), cmap="viridis", s=24, zorder=3)
            ax.set_aspect("equal", adjustable="datalim")
            ax.set_title(f"{sequence}, {temperature}°C")
            ax.set_xlabel("x (Å)")
            ax.set_ylabel("z (Å)")
    fig.colorbar(scatter, ax=axes.ravel().tolist(), label="Residue", shrink=0.72, pad=0.02)
    fig.savefig(output / "05_representative_structures.png", dpi=220, bbox_inches="tight")
    fig.savefig(output / "05_representative_structures.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workspace", type=Path)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--output", type=Path, default=SCRIPT.parent.parent / "results")
    parser.add_argument("--replot-representatives", action="store_true")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if args.replot_representatives:
        plot_representatives(output)
        return
    if args.manifest is None:
        parser.error("--manifest is required unless --replot-representatives is used")

    workspace = args.workspace.resolve() if args.workspace is not None else None
    conditions = condition_sources(args.manifest.resolve(), workspace)
    results: dict[str, dict[str, object]] = {}
    summaries = []
    timeseries = []
    residue_summaries = []
    environment_tables = []
    periodic_tables = []
    periodic_summaries = []
    validations: dict[str, object] = {}
    input_hashes: dict[str, str] = {}

    for condition in conditions:
        label = str(condition["label"])
        info = CORE.source_setup(label, condition["psf"], condition["dcd"], 500, int(condition["start"]))
        result = CORE.analyze_one(info, output)
        results[label] = result
        frame = result["frame"].copy()
        frame["sequence"] = condition["sequence"]
        frame["temperature_C"] = condition["temperature_C"]
        timeseries.append(frame)
        local = result["summary"].copy()
        local["sequence"] = condition["sequence"]
        local["temperature_C"] = condition["temperature_C"]
        residue_summaries.append(local)
        environment = result["environment"].copy()
        environment["sequence"] = condition["sequence"]
        environment["temperature_C"] = condition["temperature_C"]
        environment_tables.append(environment)
        summaries.append(summarize(result, condition))
        periodic_table, periodic_summary = periodic_audit(result, info, condition)
        periodic_tables.append(periodic_table)
        periodic_summaries.append(periodic_summary)
        validations[label] = result["validation"]
        input_hashes[f"{label}_psf"] = sha256(Path(condition["psf"]))
        input_hashes[f"{label}_dcd"] = sha256(Path(condition["dcd"]))
        print(f"completed {label}", flush=True)

    summary = pd.DataFrame(summaries).sort_values(["sequence", "temperature_C"])
    frame_table = pd.concat(timeseries, ignore_index=True)
    residue_table = pd.concat(residue_summaries, ignore_index=True)
    environment_table = pd.concat(environment_tables, ignore_index=True)
    periodic_table = pd.concat(periodic_tables, ignore_index=True)
    periodic_summary = pd.DataFrame(periodic_summaries).sort_values(["sequence", "temperature_C"])

    summary.to_csv(output / "summary.csv", index=False, float_format="%.8g")
    frame_table.to_csv(output / "timeseries.csv", index=False, float_format="%.8g")
    residue_table.to_csv(output / "per_residue_summary.csv", index=False, float_format="%.8g")
    environment_table.to_csv(output / "environment_timeseries.csv", index=False, float_format="%.8g")
    periodic_table.to_csv(output / "periodic_image_timeseries.csv", index=False, float_format="%.8g")
    periodic_summary.to_csv(output / "periodic_image_summary.csv", index=False, float_format="%.8g")
    (output / "validation.json").write_text(
        json.dumps(
            {
                "method": "PSF-bond reconstruction; matched 45.01-50.00 ns windows; 500 frames per condition",
                "conditions": validations,
                "periodic_image_audit": periodic_summaries,
                "input_sha256": input_hashes,
            },
            indent=2,
        )
        + "\n"
    )

    plot_temperature(summary, output)
    plot_distributions(frame_table, output)
    plot_residue_profiles(residue_table, output)
    plot_periodic(periodic_table, output)
    plot_representatives(output)
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()

