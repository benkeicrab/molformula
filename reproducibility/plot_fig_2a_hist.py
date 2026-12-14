# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "matplotlib>=3.8",
# ]
# ///
"""Compute mass errors (ppm), print summary statistics, and plot the stacked
mass-error histogram (Figure 2A) from examples/rna_13c_label_validation.py output.

External dependency: matplotlib
"""

import csv
from pathlib import Path
import statistics

import matplotlib.pyplot as plt

REPRO_DIR = Path(__file__).resolve().parent
INPUT_TSV = REPRO_DIR / "output" / "table_s5_c13_calculated.tsv"
OUTPUT_PREFIX = REPRO_DIR / "output" / "Figure2A_error_histogram"


def main(
    input_tsv: Path = INPUT_TSV, output_prefix: Path = OUTPUT_PREFIX
) -> None:
    unlabeled_errs: list[float] = []
    labeled_errs: list[float] = []
    calc_mzs: list[float] = []
    charges: list[int] = []
    unique_seqs: set[str] = set()

    with input_tsv.open(newline="", encoding="utf-8") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            obs_mz = float(row["observed_mz"])
            calc_mz = float(row["calculated_mz"])
            err_ppm = (obs_mz - calc_mz) / calc_mz * 1e6

            if row["is_labeled"].strip().lower() == "true":
                labeled_errs.append(err_ppm)
            else:
                unlabeled_errs.append(err_ppm)
            calc_mzs.append(calc_mz)
            charges.append(-int(row["n_deproton"]))
            unique_seqs.add(row["sequence"])

    all_abs = [abs(e) for e in unlabeled_errs + labeled_errs]
    n_total = len(all_abs)
    pct_2 = sum(e <= 2.0 for e in all_abs) / n_total * 100.0
    pct_5 = sum(e <= 5.0 for e in all_abs) / n_total * 100.0

    # Print summary statistics
    print(f"Ions: {n_total} (Unlabeled: {len(unlabeled_errs)}, 13C10-labeled: {len(labeled_errs)})")
    print(f"Unique sequences: {len(unique_seqs)}")
    print(f"Charge range: z = {max(charges)} to {min(charges)}")
    print(f"Calculated m/z range: {min(calc_mzs):.2f} to {max(calc_mzs):.2f}")
    stats_summary = {}
    for key, errs in (("unlabeled", unlabeled_errs), ("labeled", labeled_errs)):
        q1, med, q3 = statistics.quantiles(errs, n=4, method="inclusive")
        med_abs = statistics.median(abs(e) for e in errs)
        iqr = q3 - q1
        stats_summary[key] = (med, iqr, med_abs)
        print(
            f"  {key:10s} ({len(errs)} ions): "
            f"median = {med:+.2f} ppm (IQR {iqr:.2f}), "
            f"median |err| = {med_abs:.2f} ppm, "
            f"range = [{min(errs):+.2f}, {max(errs):+.2f}] ppm"
        )
    print(f"  Within +/-2 ppm: {sum(e <= 2.0 for e in all_abs)}/{n_total} ({pct_2:.1f}%)")
    print(f"  Within +/-5 ppm: {sum(e <= 5.0 for e in all_abs)}/{n_total} ({pct_5:.1f}%)")

    # Plot stacked mass-error histogram
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 9.5,
            "axes.linewidth": 0.9,
            "xtick.major.width": 0.9,
            "ytick.major.width": 0.9,
        }
    )

    c_light, c_heavy = "#0072B2", "#D55E00"
    bin_size = 0.5
    bins = [-10.5 + bin_size * i for i in range(43)]
    text_bbox = {"facecolor": "white", "edgecolor": "none", "pad": 1.2, "alpha": 0.92}

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(5.6, 3.6), dpi=300, sharex=True, gridspec_kw={"hspace": 0.14}
    )

    for ax in (ax1, ax2):
        ax.axvspan(-2, 2, color="#EAECEE", alpha=0.65, zorder=0)
        ax.axvline(0, color="#333333", lw=0.9, zorder=1)
        ax.axvline(-5, color="#888888", lw=0.75, ls="--", zorder=1)
        ax.axvline(5, color="#888888", lw=0.75, ls="--", zorder=1)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_ylim(0, 175)
        ax.set_yticks([0, 50, 100, 150])

    med_u, iqr_u, med_abs_u = stats_summary["unlabeled"]
    ax1.hist(unlabeled_errs, bins=bins, color=c_light, alpha=0.80, edgecolor="#004E7A", lw=0.6, zorder=2)
    ax1.text(-10.3, 158, f"Unlabeled ({len(unlabeled_errs)} ions)", fontsize=9.0, fontweight="bold", color="#004E7A", va="top", bbox=text_bbox, zorder=4)
    ax1.set_ylabel("Ion count", fontsize=10)

    med_l, iqr_l, med_abs_l = stats_summary["labeled"]
    ax2.hist(labeled_errs, bins=bins, color=c_heavy, alpha=0.80, edgecolor="#994000", lw=0.6, zorder=2)
    ax2.text(-10.3, 158, f"$^{{13}}$C$_{{10}}$-labeled ({len(labeled_errs)} ions)", fontsize=9.0, fontweight="bold", color="#994000", va="top", bbox=text_bbox, zorder=4)
    ax2.set_ylabel("Ion count", fontsize=10)
    ax2.set_xlabel("Mass error (ppm)", fontsize=10.5)
    ax2.set_xlim(-10.8, 10.8)
    ax2.set_xticks([-10, -5, -2, 0, 2, 5, 10])

    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{output_prefix}.pdf", bbox_inches="tight", pad_inches=0.08)
    fig.savefig(f"{output_prefix}.png", dpi=600, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)


if __name__ == "__main__":
    main()