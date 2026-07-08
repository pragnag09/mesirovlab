import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import scanpy as sc
from collections import defaultdict

# file paths
H5AD_FILE = "modified_ssgsea_input.h5ad"
SSGSEA_SCORES_FILE = "genepattern/4scGSEA_scores.tsv"
OUTPUT_FILE = "pathway_activity_change_from_baseline.png"

# pathway colors
PATHWAY_COLORS = {
    "BIOCARTA_ERK_PATHWAY": "#5BA3CF",
    "ST_JNK_MAPK_PATHWAY": "#F4C542"
}

# arm names
ARM_NAMES = {
    "A": "Letrozole alone",
    "B": "Intermittent high\ndose ribociclib",
    "C": "Continuous low\ndose ribociclib"
}

# response mapping
RESPONSE_LABELS = {
    "Responder": "Responder\n(Sensitive)",
    "Non-Responder": "Non-Responder\n(Resistant)"
}


def extract_time_status(sample_id):
    parts = sample_id.split("_")
    if len(parts) >= 2:
        return parts[1]
    return None


def get_timepoint_day(timepoint):
    timepoint_map = {
        "S": 0,
        "M": 14,
        "E": 180
    }
    return timepoint_map.get(timepoint, None)


def main():

    print("Loading h5ad metadata...")
    adata = sc.read_h5ad(H5AD_FILE)

    print(f"Loaded {adata.n_obs} observations")

    print("Loading ssGSEA scores...")
    scores_df = pd.read_csv(
        SSGSEA_SCORES_FILE,
        sep="\t",
        index_col=0
    )

    print(
        f"Loaded {scores_df.shape[0]} pathways x "
        f"{scores_df.shape[1]} samples"
    )

    sample_to_barcodes = defaultdict(list)

    for barcode in adata.obs_names:
        parts = barcode.split("_")

        if len(parts) >= 2:
            sample_id = f"{parts[0]}_{parts[1]}"
            sample_to_barcodes[sample_id].append(barcode)

    cell_metadata = {}

    for sample_col in scores_df.columns:

        matched_barcodes = sample_to_barcodes.get(sample_col, [])

        if len(matched_barcodes) == 0:
            continue

        rep_cell = matched_barcodes[0]

        arm = str(adata.obs.loc[rep_cell, "arm"])
        response = str(adata.obs.loc[rep_cell, "response"])

        if "non-responder" in response.lower():
            response = "Non-Responder"
        elif "responder" in response.lower():
            response = "Responder"

        timepoint = extract_time_status(sample_col)

        cell_metadata[sample_col] = {
            "arm": arm,
            "response": response,
            "timepoint": timepoint
        }

    print(
        f"Mapped metadata for "
        f"{len(cell_metadata)}/{len(scores_df.columns)} samples"
    )

    # create figure

    fig, axes = plt.subplots(
        2,
        3,
        figsize=(15, 8),
        sharey="row"
    )

    day_to_position = {
        0: 0,
        14: 1,
        180: 2
    }

    for row_idx, response in enumerate(
        ["Responder", "Non-Responder"]
    ):

        for col_idx, arm in enumerate(
            ["A", "B", "C"]
        ):

            ax = axes[row_idx, col_idx]

            print(
                f"Processing arm={arm}, "
                f"response={response}"
            )

            relevant_samples = []

            for sample_id, meta in cell_metadata.items():

                if (
                    meta["arm"] == arm and
                    meta["response"] == response
                ):
                    relevant_samples.append(sample_id)

            if len(relevant_samples) == 0:
                ax.text(
                    0.5,
                    0.5,
                    "No data",
                    ha="center",
                    va="center",
                    transform=ax.transAxes
                )
                continue

            for pathway in scores_df.index:

                color = PATHWAY_COLORS.get(
                    pathway,
                    "#999999"
                )

                baseline_scores = {}

                for sample_id in relevant_samples:

                    patient_id = sample_id.split("_")[0]

                    if (
                        cell_metadata[sample_id]["timepoint"]
                        == "S"
                    ):

                        baseline_scores[patient_id] = (
                            scores_df.loc[pathway, sample_id]
                        )

                # collect delta values

                timepoint_data = {
                    "S": [],
                    "M": [],
                    "E": []
                }

                patient_traces = defaultdict(dict)

                for sample_id in relevant_samples:

                    patient_id = sample_id.split("_")[0]

                    if patient_id not in baseline_scores:
                        continue

                    baseline = baseline_scores[patient_id]

                    raw_score = scores_df.loc[
                        pathway,
                        sample_id
                    ]

                    delta_score = raw_score - baseline

                    tp = cell_metadata[sample_id]["timepoint"]

                    timepoint_data[tp].append(delta_score)

                    day = get_timepoint_day(tp)

                    patient_traces[patient_id][day] = (
                        delta_score
                    )

                # mean ± SD

                days = []
                means = []
                stds = []

                for tp in ["S", "M", "E"]:

                    vals = timepoint_data[tp]

                    if len(vals) > 0:

                        days.append(
                            get_timepoint_day(tp)
                        )

                        means.append(
                            np.mean(vals)
                        )

                        stds.append(
                            np.std(vals)
                        )

                if len(days) == 0:
                    continue

                positions = [
                    day_to_position[d]
                    for d in days
                ]

                # plot patient traces

                for patient_id, tp_dict in (
                    patient_traces.items()
                ):

                    if len(tp_dict) < 2:
                        continue

                    patient_days = sorted(
                        tp_dict.keys()
                    )

                    patient_positions = [
                        day_to_position[d]
                        for d in patient_days
                    ]

                    patient_values = [
                        tp_dict[d]
                        for d in patient_days
                    ]

                    ax.plot(
                        patient_positions,
                        patient_values,
                        linestyle="--",
                        linewidth=0.8,
                        alpha=0.4,
                        color=color
                    )

                # plot mean

                ax.plot(
                    positions,
                    means,
                    linewidth=2.5,
                    color=color
                )

                ax.fill_between(
                    positions,
                    np.array(means) - np.array(stds),
                    np.array(means) + np.array(stds),
                    color=color,
                    alpha=0.3
                )

            # formatting

            ax.axhline(
                0,
                color="gray",
                linestyle="--",
                linewidth=1
            )

            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(["0", "14", "180"])

            ax.grid(
                True,
                axis="y",
                alpha=0.2
            )

            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

            if row_idx == 0:
                ax.set_title(
                    ARM_NAMES[arm],
                    fontsize=11,
                    fontweight="bold"
                )

            if col_idx == 0:

                ax.set_ylabel(
                    "Δ ssGSEA activity",
                    fontsize=11
                )

                ax.text(
                    -0.35,
                    0.5,
                    RESPONSE_LABELS[response],
                    transform=ax.transAxes,
                    rotation=90,
                    ha="center",
                    va="center",
                    fontsize=11,
                    fontweight="bold"
                )

            if row_idx == 1:
                ax.set_xlabel("Day")

            if row_idx == 0 and col_idx == 2:

                from matplotlib.patches import Patch

                legend_elements = [
                    Patch(
                        facecolor=PATHWAY_COLORS[
                            "BIOCARTA_ERK_PATHWAY"
                        ],
                        label="ERK activity"
                    ),
                    Patch(
                        facecolor=PATHWAY_COLORS[
                            "ST_JNK_MAPK_PATHWAY"
                        ],
                        label="JNK activity"
                    )
                ]

                ax.legend(
                    handles=legend_elements,
                    title="Pathway",
                    frameon=True
                )

    plt.tight_layout()

    plt.savefig(
        OUTPUT_FILE,
        dpi=300,
        bbox_inches="tight"
    )

    print(
        f"Saved figure to {OUTPUT_FILE}"
    )

    plt.show()


if __name__ == "__main__":
    main()