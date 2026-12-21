import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

"""
This script plots odds ratios and Fisher p-values for Lmin and Hstar parameter
sets. All three figures share one dataset definition and one statistics calculation. The blob numbers change between parameterizations, so the
associations are specified by their physical meaning rather than by one fixed
filename.
Plot formatting is configured by constants under the main entry point.
Bars show odds ratios from effective-sample-size-scaled integer tables, with
approximate 95% log-Wald confidence intervals and two-sided Fisher-test stars.
"""


def read_effective_sample_sizes(effective_sample_sizes_file):
    """
    Reads the effective sample size for each sequence.

    Arguments
        effective_sample_sizes_file : str
            Path to the tab-delimited effective sample-size summary.

    Returns
        dict
            Mapping of sequence names to integer effective sample sizes.
    """

    effective_sample_sizes_data = pd.read_csv(effective_sample_sizes_file, sep="\t")
    effective_sample_sizes = effective_sample_sizes_data.set_index("sequence")["n_independent_samples"].astype(int).to_dict()

    return effective_sample_sizes


def odds_ratio_and_ci(path, n_independent_samples):
    """
    Computes the odds ratio and confidence interval from an odds-ratio file.

    Reads the first row's four counts from columns 1 through 4 (zero-based).
    Counts are scaled and rounded to sum to n_independent_samples for Fisher's
    two-sided test. Approximate 95% log-Wald bounds use the raw-count standard
    error multiplied by sqrt(raw sample count / n_independent_samples).

    Arguments
        path : pathlib.Path
            Path to the odds-ratio data file.
        n_independent_samples : int
            Effective sample count used to scale the table and adjust the
            confidence interval.

    Returns
        odds_ratio : float
            The odds ratio calculated using the scaled contingency table.
        ci_lower : float
            The lower bound of the 95% confidence interval.
        ci_upper : float
            The upper bound of the 95% confidence interval.
        p_value : float
            The two-sided p-value from Fisher's exact test on scaled counts.
    """

    row = pd.read_csv(path, sep=r"\s+", header=None).iloc[0]
    a, b, c, d = map(float, row.iloc[1:5])

    counts = np.array([a, b, c, d])
    scaled = counts * (n_independent_samples / counts.sum())
    scaled_int = np.floor(scaled).astype(int)
    remainder = n_independent_samples - scaled_int.sum()
    for i in np.argsort(scaled - scaled_int)[::-1][:remainder]:
        scaled_int[i] += 1

    a2, b2, c2, d2 = scaled_int
    odds_ratio, p_value = stats.fisher_exact([[a2, b2], [c2, d2]])

    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    se *= np.sqrt(counts.sum() / n_independent_samples)
    ci_lower = np.exp(np.log(odds_ratio) - 1.96 * se)
    ci_upper = np.exp(np.log(odds_ratio) + 1.96 * se)

    return odds_ratio, ci_lower, ci_upper, p_value


def significance_stars(p_value):
    """
    Converts a p-value to a significance-star label.

    Arguments
        p_value : float
            The p-value to format.

    Returns
        stars : str
            ``***`` for p < 0.001, ``**`` for p < 0.01, ``*`` for
            p < 0.05, or an empty string for non-significant results.
    """

    if p_value < 0.001:

        return "***"
    if p_value < 0.01:

        return "**"
    if p_value < 0.05:

        return "*"

    return ""


def plot_odds_ratios_vs_lmin_hstar(statistics, output_path):
    """
    Plots grouped odds ratios with confidence intervals across Hstar for Lmin=4.

    Arguments
        statistics : dict
            Results keyed by association and then (sequence, Lmin, Hstar).
            Each result contains the odds ratio, lower and upper 95% bounds,
            and the two-sided Fisher p-value.
        output_path : pathlib.Path
            Output PDF file path.

    Returns
        None
    """

    x = np.arange(len(SEQUENCES))
    figure, axes = plt.subplots(1, len(ASSOCIATIONS), figsize=(22, ODDS_FIGURE_HEIGHT), squeeze=False, sharey=True)
    n_conditions = len(DATASETS)

    for column_index, association in enumerate(ASSOCIATIONS):
        axis = axes.flat[column_index]

        for condition_index, (lmin, hstar, directory, mapping) in enumerate(DATASETS):
            odds, lower, upper, p_values = [], [], [], []

            for sequence in SEQUENCES:
                value, ci_low, ci_high, p = statistics[association][(sequence, lmin, hstar)]
                odds.append(value)
                lower.append(value - ci_low)
                upper.append(ci_high - value)
                p_values.append(p)

            positions = x + (condition_index - (n_conditions - 1) / 2) * ODDS_BAR_WIDTH
            errors = [lower, upper]
            axis.bar(positions, odds, width=ODDS_BAR_WIDTH, yerr=errors, capsize=2, color=HSTAR_COLORS[hstar], label=HSTAR_LEGEND_LABEL_TEMPLATE.format(hstar=hstar), error_kw={"elinewidth": 0.8})

            for position, value, error, p_value in zip(positions, odds, upper, p_values):
                stars = significance_stars(p_value)
                if stars:
                    axis.text(position, value + error + 0.12, stars, ha="center", va="bottom", fontsize=8)

        axis.axhline(1.0, linestyle="--", color="black", linewidth=0.9)
        axis.set_title(association, fontsize=20)
        axis.set_xticks(x)
        axis.set_xticklabels(SEQUENCES)
        axis.set_ylim(0, 10)
        axis.tick_params(axis="both", labelsize=18)
        if column_index == 0:
            axis.set_ylabel("OR", fontsize=20)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="lower left", bbox_to_anchor=(0.06, ODDS_LEGEND_HEIGHT / ODDS_FIGURE_HEIGHT), ncol=3, fontsize=20, frameon=False)
    figure.subplots_adjust(left=0.06, right=0.995, bottom=ODDS_BOTTOM_MARGIN / ODDS_FIGURE_HEIGHT, top=1 - ODDS_TOP_MARGIN / ODDS_FIGURE_HEIGHT, wspace=0.06)
    figure.savefig(output_path, bbox_inches="tight")
    plt.close(figure)


def resolve_input_path(input_path):
    """
    Resolves the input data directory.

    Arguments
        input_path : str or pathlib.Path
            Root directory containing the parameterization directories or a
            replica_0 subdirectory.

    Returns
        pathlib.Path
            The directory containing the parameterization directories.

    Raises
        FileNotFoundError
            If neither the supplied directory nor its replica_0 child contains
            the first parameter directory listed in DATASETS.
    """

    input_path = Path(input_path)
    first_directory = DATASET_DEFINITIONS[0][2]
    if (input_path / first_directory).is_dir():

        return input_path

    replica_root = input_path / "replica_0"
    if (replica_root / first_directory).is_dir():

        return replica_root

    raise FileNotFoundError(f"Could not find {first_directory} below {input_path} or below {replica_root}.")


def get_blob_association_mappings(data_directory, lmin, hstar):
    """
    Reads resolved blob indices and creates filenames for the four physical associations.

    Arguments
        data_directory : pathlib.Path
            Directory containing the parameterization data.
        lmin : int
            Minimum blob length used for the parameterization.
        hstar : float
            Hstar value used for the parameterization.

    Returns
        dict
            Mapping of physical associations to odds-ratio filename suffixes.
    """

    blob_indices_filename = data_directory / f"blob_indices_Lmin{lmin}_Hstar{hstar}.txt"
    blob_indices = {}
    with blob_indices_filename.open() as blob_indices_file:
        for line in blob_indices_file:
            if "=" in line:
                key, value = line.strip().split("=", maxsplit=1)
                blob_indices[key] = int(value)

    variant_blob_index = blob_indices["variant_blob_index"]
    mediator_blob_index = blob_indices["mediator_blob_index"]
    n_blob_index = blob_indices["N_blob_index"]
    c_blob_index = blob_indices["C_blob_index"]
    association_mappings = {
        ASSOCIATIONS[0]: f"{variant_blob_index}_{n_blob_index}_to_{n_blob_index}_{c_blob_index}",
        ASSOCIATIONS[1]: f"{variant_blob_index}_{c_blob_index}_to_{n_blob_index}_{c_blob_index}",
        ASSOCIATIONS[2]: f"{variant_blob_index}_{mediator_blob_index}_to_{mediator_blob_index}_{n_blob_index}",
        ASSOCIATIONS[3]: f"{mediator_blob_index}_{n_blob_index}_to_{n_blob_index}_{c_blob_index}",
    }

    return association_mappings



def collect_odds_ratio_statistics(input_path, sequences, effective_sample_sizes):
    """
    Reads each contingency table once and calculates statistics for all figures.

    Arguments
        input_path : pathlib.Path
            Replica root containing the parameter directories.
        sequences : list[str]
            Sequence names to analyze.
        effective_sample_sizes : dict
            Mapping of sequence names to integer effective sample sizes used for
            Fisher tests and confidence bounds.

    Returns
        dict
            Results keyed by association and then (sequence, Lmin, Hstar).
            Values contain the odds ratio, lower and upper 95% bounds, and p-value.
    """

    statistics = {
        association: {} for association in ASSOCIATIONS
    }
    for lmin, hstar, directory, mappings in DATASETS:
        for association in ASSOCIATIONS:
            for sequence in sequences:
                filename = f"{sequence}_wrapped_centered_PIF_equil_del_odds_ratios_{mappings[association]}.txt"
                data_path = input_path / directory / filename
                n_independent_samples = effective_sample_sizes[sequence]
                statistics[association][(sequence, lmin, hstar)] = odds_ratio_and_ci(data_path, n_independent_samples)


    return statistics


def plot_pvalues_vs_hstar_for_lmins(values, output_path, selected_lmins, sequences):
    """
    Plots p-values versus Hstar for multiple selected Lmin values.

    Rows correspond to selected Lmin values and columns to associations.
    Uses a logarithmic p-value axis and a dashed reference at p = 0.05;
    column titles appear on the top row and x-axis labels on the bottom row.

    Arguments
        values : dict
            P-values keyed by association, sequence, Lmin, and Hstar.
        output_path : pathlib.Path
            Path for the output PDF.
        selected_lmins : list[int]
            The Lmin values to hold constant, with one row per value.
        sequences : list[str]
            Sequence names to include in the plot.

    Returns
        None
    """

    figure, axes = plt.subplots(1, len(ASSOCIATIONS), figsize=(PVALUE_FIGURE_WIDTH, PVALUE_FIGURE_HEIGHT), squeeze=False, sharey=True)

    selected_lmin = selected_lmins[0]
    hstar_values = sorted({dataset[1] for dataset in DATASETS if dataset[0] == selected_lmin})

    for column, association in enumerate(ASSOCIATIONS):
        axis = axes[0, column]
        for sequence in sequences:
            color = SEQ_COLORS[sequence]
            p_values = []
            for hstar in hstar_values:
                key = (sequence, selected_lmin, hstar)
                p_values.append(values[association][key])

            axis.plot(hstar_values, p_values, marker=PVALUE_MARKER, color=color, linewidth=PVALUE_LINE_WIDTH, label=sequence)

        axis.axhline(SIGNIFICANCE_THRESHOLD, color=REFERENCE_COLOR, linestyle=REFERENCE_LINE_STYLE, linewidth=PVALUE_REFERENCE_LINE_WIDTH)
        axis.set_yscale("log")
        axis.set_xlabel("H*", fontsize=LABEL_FONT_SIZE)
        axis.set_title(association, fontsize=LABEL_FONT_SIZE)
        axis.set_xticks(hstar_values)
        axis.tick_params(axis="both", labelsize=TICK_FONT_SIZE)
        axis.grid(True, axis="y", alpha=GRID_ALPHA)
        if column == 0:
            axis.set_ylabel("p-value", fontsize=LABEL_FONT_SIZE)
        else:
            axis.tick_params(axis="y", labelleft=False)

    handles, labels = axes.flat[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc=LEGEND_LOCATION, ncol=PVALUE_LEGEND_COLUMNS, bbox_to_anchor=(0, PVALUE_LEGEND_HEIGHT / PVALUE_FIGURE_HEIGHT), frameon=False, fontsize=LABEL_FONT_SIZE)

    figure.subplots_adjust(left=LEFT_MARGIN, right=PVALUE_RIGHT_MARGIN, bottom=PVALUE_BOTTOM_MARGIN / PVALUE_FIGURE_HEIGHT, top=1 - PVALUE_TOP_MARGIN / PVALUE_FIGURE_HEIGHT, wspace=PVALUE_COLUMN_SPACING)
    figure.savefig(output_path, bbox_inches=SAVE_BOUNDING_BOX)
    plt.close(figure)


def plot_pvalues_vs_lmin_for_hstars(values, output_path, selected_hstars, sequences):
    """
    Plots p-values versus Lmin for multiple selected Hstar values.

    Rows correspond to selected Hstar values and columns to associations.
    Uses a logarithmic p-value axis and a dashed reference at p = 0.05;
    column titles appear on the top row and x-axis labels on the bottom row.

    Arguments
        values : dict
            P-values keyed by association, sequence, Lmin, and Hstar.
        output_path : pathlib.Path
            Path for the output PDF.
        selected_hstars : list[float]
            The Hstar values to hold constant, with one row per value.
        sequences : list[str]
            Sequence names to include in the plot.

    Returns
        None
    """

    fig, axes = plt.subplots(len(selected_hstars), 4, figsize=(13, 4.2 * len(selected_hstars)), squeeze=False, sharey=True)

    for row, selected_hstar in enumerate(selected_hstars):
        lmin_values = sorted({dataset[0] for dataset in DATASETS if dataset[1] == selected_hstar})
        hstar_label = f"H* = {selected_hstar}"

        for column, association in enumerate(ASSOCIATIONS):
            axis = axes[row, column]

            for sequence in sequences:
                color = SEQ_COLORS[sequence]
                p_values = []

                for lmin in lmin_values:
                    key = (sequence, lmin, selected_hstar)
                    p_values.append(values[association][key])

                axis.plot(lmin_values, p_values, marker="o", color=color, linewidth=1.5, label=sequence)

            axis.axhline(0.05, color="black", linestyle="--", linewidth=3)
            axis.set_yscale("log")
            if row == len(selected_hstars) - 1:
                axis.set_xlabel("Lmin", fontsize=AXIS_LABEL_FONT_SIZE)
            axis.set_ylabel(f"p-value, {hstar_label}", fontsize=AXIS_LABEL_FONT_SIZE)
            if row == 0:
                axis.set_title(association, fontsize=AXIS_LABEL_FONT_SIZE)
            axis.set_xticks(lmin_values)
            axis.tick_params(axis="both", labelsize=TICK_FONT_SIZE)
            axis.grid(True, axis="y", alpha=0.25)
            if column > 0:
                axis.set_ylabel("")
                axis.tick_params(axis="y", labelleft=False)

    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower left", ncol=4, bbox_to_anchor=(0, -0.05), frameon=False, fontsize=AXIS_LABEL_FONT_SIZE)

    fig.subplots_adjust(left=0.06, right=0.99, bottom=0.09, top=0.96, wspace=0.30, hspace=0.20)
    fig.savefig(output_path, bbox_inches="tight")
    plt.close(fig)


def main():
    """
    Generates odds-ratio and p-value figures from the same contingency tables.

    Uses the command-line paths, sequences, and effective sample sizes configured
    by the entry point, with a single shared parameter dataset definition.

    Arguments
        None

    Returns
        None

    Output files
        odds_ratios_Lmin_Hstar_comparison.pdf
            Grouped odds ratios with confidence intervals and significance stars.
        pvalues_vs_Hstar.pdf
            P-values versus Hstar, with one row per Lmin.
        pvalues_vs_Lmin.pdf
            P-values versus Lmin, with one row per Hstar.
    """

    resolved_input_path = resolve_input_path(input_path)
    output_path.mkdir(parents=True, exist_ok=True)
    statistics = collect_odds_ratio_statistics(resolved_input_path, SEQUENCES, effective_sample_sizes)
    p_values = {
        association: {
            key: result[3] for key, result in association_statistics.items()
        }
        for association, association_statistics in statistics.items()
    }
    odds_output_path = output_path / OUTPUT_FILENAME
    hstar_output_path = output_path / HSTAR_PVALUE_FILENAME
    lmin_output_path = output_path / LMIN_PVALUE_FILENAME
    plot_odds_ratios_vs_lmin_hstar(statistics, odds_output_path)
    plot_pvalues_vs_hstar_for_lmins(p_values, hstar_output_path, SELECTED_LMINS, SEQUENCES)
    plot_pvalues_vs_lmin_for_hstars(p_values, lmin_output_path, SELECTED_HSTARS, SEQUENCES)


if __name__ == "__main__":

    # Figure dimensions, margins, and spacing.
    FIGURE_SIZE = (22, 15)
    PVALUE_FIGURE_WIDTH = 13
    PVALUE_REFERENCE_HEIGHT = 4.2 * 3
    PVALUE_PANEL_HEIGHT = PVALUE_REFERENCE_HEIGHT * (0.96 - 0.09) / (3 + 2 * 0.20)
    PVALUE_BOTTOM_MARGIN = PVALUE_REFERENCE_HEIGHT * 0.09
    PVALUE_TOP_MARGIN = PVALUE_REFERENCE_HEIGHT * (1 - 0.96)
    PVALUE_LEGEND_HEIGHT = PVALUE_REFERENCE_HEIGHT * -0.05
    PVALUE_FIGURE_HEIGHT = PVALUE_PANEL_HEIGHT + PVALUE_BOTTOM_MARGIN + PVALUE_TOP_MARGIN
    ODDS_PANEL_HEIGHT = 15 * (0.95 - 0.12) / (3 + 2 * 0.24)
    ODDS_BOTTOM_MARGIN = 15 * 0.12
    ODDS_TOP_MARGIN = 15 * (1 - 0.95)
    ODDS_LEGEND_HEIGHT = 15 * 0.05
    ODDS_FIGURE_HEIGHT = ODDS_PANEL_HEIGHT + ODDS_BOTTOM_MARGIN + ODDS_TOP_MARGIN
    LEFT_MARGIN = 0.06
    RIGHT_MARGIN = 0.995
    BOTTOM_MARGIN = 0.12
    TOP_MARGIN = 0.95
    COLUMN_SPACING = 0.06
    ROW_SPACING = 0.24
    SAVE_BOUNDING_BOX = "tight"

    # Labels and font sizes.
    TITLE_FONT_SIZE = 20
    TICK_FONT_SIZE = 18
    AXIS_LABEL_FONT_SIZE = 20
    LABEL_FONT_SIZE = 20
    LEGEND_FONT_SIZE = 20
    STAR_FONT_SIZE = 8
    Y_LABEL_TEMPLATE = "OR, Lmin = {lmin}"
    HSTAR_LEGEND_LABEL_TEMPLATE = "$H^*={hstar}$"
    Y_LIMITS = (0, 10)

    # Bars, error bars, and significance labels.
    ODDS_BAR_WIDTH = 0.25
    ERROR_CAP_SIZE = 2
    ERROR_STYLE = {
        "elinewidth": 0.8,
    }
    STAR_OFFSET = 0.12
    STAR_HORIZONTAL_ALIGNMENT = "center"
    STAR_VERTICAL_ALIGNMENT = "bottom"
    HSTAR_COLORS = {
        0.37: "#0072B2",
        0.38: "#E98E17",
        0.39: "#009607",
    }

    # Reference line and legend.
    REFERENCE_VALUE = 1
    REFERENCE_COLOR = "black"
    REFERENCE_LINE_STYLE = "--"
    REFERENCE_LINE_WIDTH = 0.9
    PVALUE_REFERENCE_LINE_WIDTH = 3
    SIGNIFICANCE_THRESHOLD = 0.05
    GRID_ALPHA = 0.25
    LEGEND_LOCATION = "lower left"
    LEGEND_ANCHOR = (0.06, 0.05)
    LEGEND_COLUMNS = 3
    PVALUE_LEGEND_COLUMNS = 4
    PVALUE_COLUMN_SPACING = 0.30
    PVALUE_RIGHT_MARGIN = 0.99
    PVALUE_MARKER = "o"
    PVALUE_LINE_WIDTH = 1.5
    LEGEND_FRAME = False
    parser = argparse.ArgumentParser(description="Plot odds ratios and Fisher p-values for Lmin and Hstar parameter sets.")
    parser.add_argument("--input_path", required=True, help="Root containing replica_0/Lmin*_Hstar* directories")
    parser.add_argument("--output_path", required=True, help="Directory in which to save the three output PDFs.")
    parser.add_argument("--effective_sample_sizes_file", required=True, help="Path to the tab-delimited effective sample-size summary.")
    parser.add_argument("--sequences", required=False, default="F66 M66 V66 L66 A66 Y66 I66", help="Space-separated sequence names.")

    args = parser.parse_args()

    input_path = Path(args.input_path)
    output_path = Path(args.output_path)
    sequences = args.sequences.split()
    effective_sample_sizes = read_effective_sample_sizes(args.effective_sample_sizes_file)

    ASSOCIATIONS = [
        r"$v$-$n$ $\rightarrow$ $n$-$c$",
        r"$v$-$c$ $\rightarrow$ $n$-$c$",
        r"$v$-$m$ $\rightarrow$ $m$-$n$",
        r"$m$-$n$ $\rightarrow$ $n$-$c$",
    ]

    # Each entry is (Lmin, Hstar, data directory).
    DATASET_DEFINITIONS = [
        (4, 0.37, "Lmin4_Hstar0.37_original_params/cutoff_5.5A_original_params"),
        (4, 0.38, "Lmin4_Hstar0.38"),
        (4, 0.39, "Lmin4_Hstar0.39"),
    ]
    resolved_input_path = resolve_input_path(input_path)
    DATASETS = [
        (lmin, hstar, directory, get_blob_association_mappings(resolved_input_path / directory, lmin, hstar))
        for lmin, hstar, directory in DATASET_DEFINITIONS
    ]

    OUTPUT_FILENAME = "odds_ratios_Lmin_Hstar_comparison.pdf"
    SEQUENCES = sequences

    SEQ_COLORS = {
        "F66": "gray",
        "M66": "deepskyblue",
        "V66": "tomato",
        "L66": "darkcyan",
        "A66": "orchid",
        "Y66": "limegreen",
        "I66": "darkviolet",
    }
    SELECTED_LMINS = [4]
    SELECTED_HSTARS = [0.37, 0.38, 0.39]
    HSTAR_PVALUE_FILENAME = "pvalues_vs_Hstar.pdf"
    LMIN_PVALUE_FILENAME = "pvalues_vs_Lmin.pdf"
    main()
