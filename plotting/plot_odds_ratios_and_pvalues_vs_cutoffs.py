import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

"""
Plots Fisher-test p-values and odds ratios versus the blob-contact cutoff distance.

The odds-ratio files contain the four contingency-table counts used to
calculate the odds ratio. This script rescales those counts to the requested
number of independent samples, matching plot_pvalues_vs_parameters.py, and
applies Fisher's exact test to the scaled table.
Odds-ratio error bars are approximate 95% log-Wald confidence intervals using
raw counts with an effective-sample-size adjustment, as in plot_all_odds_ratios.py.
Formatting and analysis constants are configured below the main entry point.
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


def scale_contingency_table(counts, n_independent_samples):
    """
    Scales frame counts to the effective sample size and preserves the sum.

    Arguments
        counts : numpy.ndarray
            The four raw contingency-table counts.
        n_independent_samples : int
            The number of statistically independent samples.

    Returns
        scaled_int : numpy.ndarray
            Integer contingency-table counts that sum to the effective sample size.
    """

    counts = np.asarray(counts, dtype=float)
    total = counts.sum()
    scaled = counts * (n_independent_samples / total)
    scaled_int = np.floor(scaled).astype(int)
    remainder = n_independent_samples - scaled_int.sum()

    if remainder > 0:
        order = np.argsort(scaled - scaled_int)[::-1]
        for index in order[:remainder]:
            scaled_int[index] += 1

    return scaled_int


def get_fisher_results(input_path, n_independent_samples):
    """
    Calculates the odds ratio, approximate 95% confidence interval, and p-value.

    Fisher's two-sided test uses scaled integer counts. The confidence interval
    uses the raw-count log-odds standard error multiplied by the square root of
    the raw sample count divided by the effective sample count.

    Arguments
        input_path : pathlib.Path
            Path to the odds-ratio data file.
        n_independent_samples : int
            The number of statistically independent samples.

    Returns
        tuple[float, float, float, float]
            Odds ratio, lower and upper 95% confidence bounds, and p-value.
    """

    row = pd.read_csv(input_path, sep=r"\s+", header=None).iloc[0]
    counts = row.iloc[1:5].astype(float).to_numpy()
    scaled_counts = scale_contingency_table(counts, n_independent_samples)
    odds_ratio, p_value = stats.fisher_exact(scaled_counts.reshape(2, 2))
    standard_error = np.sqrt(np.sum(1 / counts))
    standard_error *= np.sqrt(counts.sum() / n_independent_samples)
    ci_lower = np.exp(np.log(odds_ratio) - CONFIDENCE_Z_SCORE * standard_error)
    ci_upper = np.exp(np.log(odds_ratio) + CONFIDENCE_Z_SCORE * standard_error)

    return odds_ratio, ci_lower, ci_upper, p_value


def get_significance_stars(p_value):
    """
    Converts a p-value to a significance-star label.

    Arguments
        p_value : float
            Two-sided Fisher exact-test p-value.

    Returns
        str
            Three, two, or one stars for p < 0.001, 0.01, or 0.05 respectively;
            an empty string otherwise.
    """

    if p_value < THREE_STAR_THRESHOLD:

        return "***"
    if p_value < TWO_STAR_THRESHOLD:

        return "**"
    if p_value < SIGNIFICANCE_THRESHOLD:

        return "*"

    return ""


def resolve_input_path(input_path):
    """
    Resolves the replica root containing the parameter and cutoff directories.

    Arguments
        input_path : str or pathlib.Path
            Data root, replica root, or parameter directory containing cutoff_5A.

    Returns
        pathlib.Path
            Replica root used to resolve the relative paths in DATASETS.

    Raises
        FileNotFoundError
            If the expected directory cannot be located.
    """

    input_path = Path(input_path)
    if (input_path / "cutoff_5A").is_dir():

        return input_path.parent

    for candidate in [input_path, input_path / "replica_0"]:
        if (candidate / FIRST_DIRECTORY).is_dir():

            return candidate

    raise FileNotFoundError(f"Could not find {FIRST_DIRECTORY} below {input_path} or below {input_path / 'replica_0'}.")


def collect_odds_ratio_statistics(input_path, sequences, effective_sample_sizes):
    """
    Collects odds ratios, confidence bounds, and p-values across cutoff values.

    Arguments
        input_path : pathlib.Path
            Root containing the Lmin4_Hstar0.37 cutoff directory.
        sequences : list[str]
            Sequence names to include.
        effective_sample_sizes : dict
            Mapping of sequence names to integer effective sample sizes.

    Returns
        tuple
            Four dictionaries containing odds ratios, lower confidence bounds,
            upper confidence bounds, and p-values, in that order. Each is keyed
            first by association and then by (sequence, cutoff).
    """

    odds_ratios = {
        association: {} for association in ASSOCIATIONS
    }
    ci_lowers = {
        association: {} for association in ASSOCIATIONS
    }
    ci_uppers = {
        association: {} for association in ASSOCIATIONS
    }
    p_values = {
        association: {} for association in ASSOCIATIONS
    }
    for cutoff, directory, mappings in DATASETS:
        for association in ASSOCIATIONS:
            for sequence in sequences:
                filename = f"{sequence}_wrapped_centered_PIF_equil_del_odds_ratios_{mappings[association]}.txt"
                path = input_path / directory / filename
                if not path.exists():
                    raise FileNotFoundError(path)

                n_independent_samples = effective_sample_sizes[sequence]
                odds_ratio, ci_lower, ci_upper, p_value = get_fisher_results(path, n_independent_samples)
                odds_ratios[association][(sequence, cutoff)] = odds_ratio
                ci_lowers[association][(sequence, cutoff)] = ci_lower
                ci_uppers[association][(sequence, cutoff)] = ci_upper
                p_values[association][(sequence, cutoff)] = p_value

    return odds_ratios, ci_lowers, ci_uppers, p_values


def plot_pvalues_vs_cutoff(values, output_path, sequences):
    """
    Plots p-values versus cutoff distance for all associations.

    Panel dimensions, spacing, and physical legend placement match one row
    of the three-row figures in plot_pvalues_vs_parameters.py.

    Arguments
        values : dict
            P-values keyed by association and then (sequence, cutoff).
        output_path : pathlib.Path
            Output PDF file path.
        sequences : list[str]
            Sequence names in plotting and legend order.

    Returns
        None
    """

    cutoff_values = [dataset[0] for dataset in DATASETS]
    figure, axes = plt.subplots(1, len(ASSOCIATIONS), figsize=(PVALUE_FIGURE_WIDTH, PVALUE_FIGURE_HEIGHT), squeeze=False, sharey=True)

    for column, association in enumerate(ASSOCIATIONS):
        axis = axes[0, column]
        for sequence in sequences:
            p_values = [values[association][(sequence, cutoff)] for cutoff in cutoff_values]
            axis.plot(cutoff_values, p_values, marker=PVALUE_MARKER, color=SEQUENCE_COLORS[sequence], linewidth=PVALUE_LINE_WIDTH, label=sequence)

        axis.axhline(SIGNIFICANCE_THRESHOLD, color=REFERENCE_COLOR, linestyle=REFERENCE_LINE_STYLE, linewidth=PVALUE_REFERENCE_LINE_WIDTH)
        axis.set_yscale("log")
        axis.set_xlabel(CUTOFF_LABEL, fontsize=LABEL_FONT_SIZE)
        axis.set_title(association, fontsize=LABEL_FONT_SIZE)
        axis.set_xticks(cutoff_values)
        axis.tick_params(axis="both", labelsize=TICK_FONT_SIZE)
        axis.grid(True, axis="y", alpha=GRID_ALPHA)
        if column == 0:
            axis.set_ylabel(PVALUE_LABEL, fontsize=LABEL_FONT_SIZE)
        else:
            axis.tick_params(axis="y", labelleft=False)

    handles, labels = axes.flat[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc=LEGEND_LOCATION, ncol=PVALUE_LEGEND_COLUMNS, bbox_to_anchor=(0, PVALUE_LEGEND_HEIGHT / PVALUE_FIGURE_HEIGHT), frameon=False, fontsize=LABEL_FONT_SIZE)
    figure.subplots_adjust(left=LEFT_MARGIN, right=PVALUE_RIGHT_MARGIN, bottom=PVALUE_BOTTOM_MARGIN / PVALUE_FIGURE_HEIGHT, top=1 - PVALUE_TOP_MARGIN / PVALUE_FIGURE_HEIGHT, wspace=PVALUE_COLUMN_SPACING)
    figure.savefig(output_path, bbox_inches=SAVE_BOUNDING_BOX)
    plt.close(figure)


def plot_odds_ratios_vs_cutoff(odds_ratios, ci_lowers, ci_uppers, p_values, output_path, sequences):
    """
    Plots grouped cutoff comparisons using the style of plot_all_odds_ratios.py.

    The single row preserves the reference figure's physical panel height,
    outer margins, and legend position rather than its total three-row height.

    Arguments
        odds_ratios : dict
            Odds ratios keyed by association and then (sequence, cutoff).
        ci_lowers : dict
            Lower 95% confidence bounds with the same keys as odds_ratios.
        ci_uppers : dict
            Upper 95% confidence bounds with the same keys as odds_ratios.
        p_values : dict
            Fisher p-values with the same keys, used for significance stars.
        output_path : pathlib.Path
            Output PDF file path.
        sequences : list[str]
            Sequence names in x-axis order.

    Returns
        None
    """

    cutoff_values = [dataset[0] for dataset in DATASETS]
    sequence_positions = np.arange(len(sequences))
    figure, axes = plt.subplots(1, len(ASSOCIATIONS), figsize=(ODDS_FIGURE_WIDTH, ODDS_FIGURE_HEIGHT), squeeze=False, sharey=True)

    for column, association in enumerate(ASSOCIATIONS):
        axis = axes[0, column]
        for cutoff_index, cutoff in enumerate(cutoff_values):
            odds_values = [odds_ratios[association][(sequence, cutoff)] for sequence in sequences]
            lower_errors = [odds_values[index] - ci_lowers[association][(sequence, cutoff)] for index, sequence in enumerate(sequences)]
            upper_errors = [ci_uppers[association][(sequence, cutoff)] - odds_values[index] for index, sequence in enumerate(sequences)]
            cutoff_p_values = [p_values[association][(sequence, cutoff)] for sequence in sequences]
            bar_positions = sequence_positions + (cutoff_index - (len(cutoff_values) - 1) / 2) * ODDS_BAR_WIDTH
            axis.bar(bar_positions, odds_values, width=ODDS_BAR_WIDTH, color=CUTOFF_COLORS[cutoff], yerr=[lower_errors, upper_errors], capsize=ERROR_CAP_SIZE, label=f"{cutoff:g} Å", error_kw=ERROR_STYLE)

            for position, value, upper_error, p_value in zip(bar_positions, odds_values, upper_errors, cutoff_p_values):
                stars = get_significance_stars(p_value)
                if stars:
                    axis.text(position, value + upper_error + STAR_OFFSET, stars, ha="center", va="bottom", fontsize=STAR_FONT_SIZE)

        axis.axhline(ODDS_REFERENCE_VALUE, color=REFERENCE_COLOR, linestyle=REFERENCE_LINE_STYLE, linewidth=ODDS_REFERENCE_LINE_WIDTH)
        axis.set_title(association, fontsize=LABEL_FONT_SIZE)
        axis.set_xticks(sequence_positions)
        axis.set_xticklabels(sequences, fontsize=TICK_FONT_SIZE)
        axis.tick_params(axis="both", labelsize=TICK_FONT_SIZE)
        axis.set_ylim(ODDS_Y_LIMITS)
        if column == 0:
            axis.set_ylabel(ODDS_LABEL, fontsize=LABEL_FONT_SIZE)

    handles, labels = axes.flat[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc=LEGEND_LOCATION, bbox_to_anchor=(0.06, ODDS_LEGEND_HEIGHT / ODDS_FIGURE_HEIGHT), ncol=ODDS_LEGEND_COLUMNS, frameon=False, fontsize=LABEL_FONT_SIZE)
    figure.subplots_adjust(left=LEFT_MARGIN, right=ODDS_RIGHT_MARGIN, bottom=ODDS_BOTTOM_MARGIN / ODDS_FIGURE_HEIGHT, top=1 - ODDS_TOP_MARGIN / ODDS_FIGURE_HEIGHT, wspace=ODDS_COLUMN_SPACING)
    figure.savefig(output_path, bbox_inches=SAVE_BOUNDING_BOX)
    plt.close(figure)


def main():
    """
    Reads command-line arguments and generates both cutoff comparison figures.

    Arguments
        None

    Returns
        None

    Output files
        pvalues_vs_cutoff.pdf
            Fisher p-values plotted against cutoff distance.
        odds_ratios_vs_cutoff.pdf
            Grouped odds ratios with 95% confidence intervals and significance stars.
    """

    parser = argparse.ArgumentParser(description="Plot scaled Fisher p-values and odds ratios for cutoff comparisons.")
    parser.add_argument("--input_path", required=True, help="Root containing Lmin4_Hstar0.37_original_params or replica_0.")
    parser.add_argument("--output_path", required=True, help="Directory for the output PDF files.")
    parser.add_argument("--effective_sample_sizes_file", required=True, help="Path to the tab-delimited effective sample-size summary.")
    parser.add_argument("--sequences", default=" ".join(SEQUENCES), help="Space-separated sequence names.")

    args = parser.parse_args()
    input_path = resolve_input_path(args.input_path)
    output_path = Path(args.output_path)
    output_path.mkdir(parents=True, exist_ok=True)
    sequences = args.sequences.split()

    effective_sample_sizes = read_effective_sample_sizes(args.effective_sample_sizes_file)
    odds_ratios, ci_lowers, ci_uppers, p_values = collect_odds_ratio_statistics(input_path, sequences, effective_sample_sizes)
    plot_pvalues_vs_cutoff(p_values, output_path / PVALUE_FILENAME, sequences)
    plot_odds_ratios_vs_cutoff(odds_ratios, ci_lowers, ci_uppers, p_values, output_path / ODDS_RATIO_FILENAME, sequences)


if __name__ == "__main__":
    # Shared fonts and labels.
    LABEL_FONT_SIZE = 20
    TICK_FONT_SIZE = 18
    STAR_FONT_SIZE = 8
    CUTOFF_LABEL = "Cutoff (Å)"
    PVALUE_LABEL = "p-value"
    ODDS_LABEL = "OR"
    LEGEND_LOCATION = "lower left"
    PVALUE_LEGEND_COLUMNS = 4
    ODDS_LEGEND_COLUMNS = 3

    # Statistical settings.
    CONFIDENCE_Z_SCORE = 1.96
    SIGNIFICANCE_THRESHOLD = 0.05
    TWO_STAR_THRESHOLD = 0.01
    THREE_STAR_THRESHOLD = 0.001

    # Panel dimensions, spacing, and styling.
    PVALUE_FIGURE_WIDTH = 13
    ODDS_FIGURE_WIDTH = 22
    LEFT_MARGIN = 0.06
    PVALUE_RIGHT_MARGIN = 0.99
    ODDS_RIGHT_MARGIN = 0.995
    PVALUE_COLUMN_SPACING = 0.30
    ODDS_COLUMN_SPACING = 0.06
    GRID_ALPHA = 0.25
    SAVE_BOUNDING_BOX = "tight"
    PVALUE_MARKER = "o"
    PVALUE_LINE_WIDTH = 1.5
    REFERENCE_COLOR = "black"
    REFERENCE_LINE_STYLE = "--"
    PVALUE_REFERENCE_LINE_WIDTH = 3
    ODDS_REFERENCE_LINE_WIDTH = 0.9
    ODDS_REFERENCE_VALUE = 1
    ODDS_Y_LIMITS = (0, 10)
    ERROR_CAP_SIZE = 2
    ERROR_STYLE = {
        "elinewidth": 0.8,
    }
    STAR_OFFSET = 0.12

    ASSOCIATIONS = [
        r"$v$-$n$ $\rightarrow$ $n$-$c$",
        r"$v$-$c$ $\rightarrow$ $n$-$c$",
        r"$v$-$m$ $\rightarrow$ $m$-$n$",
        r"$m$-$n$ $\rightarrow$ $n$-$c$",
    ]

    DATASETS = [
        (5.0, "Lmin4_Hstar0.37_original_params/cutoff_5A", {
            ASSOCIATIONS[0]: "8_2_to_2_16",
            ASSOCIATIONS[1]: "8_16_to_2_16",
            ASSOCIATIONS[2]: "8_12_to_12_2",
            ASSOCIATIONS[3]: "12_2_to_2_16",
        }),
        (5.5, "Lmin4_Hstar0.37_original_params/cutoff_5.5A_original_params", {
            ASSOCIATIONS[0]: "8_2_to_2_16",
            ASSOCIATIONS[1]: "8_16_to_2_16",
            ASSOCIATIONS[2]: "8_12_to_12_2",
            ASSOCIATIONS[3]: "12_2_to_2_16",
        }),
        (6.0, "Lmin4_Hstar0.37_original_params/cutoff_6A", {
            ASSOCIATIONS[0]: "8_2_to_2_16",
            ASSOCIATIONS[1]: "8_16_to_2_16",
            ASSOCIATIONS[2]: "8_12_to_12_2",
            ASSOCIATIONS[3]: "12_2_to_2_16",
        }),
    ]

    FIRST_DIRECTORY = DATASETS[0][1]
    SEQUENCES = ["F66", "M66", "V66", "L66", "A66", "Y66", "I66"]
    SEQUENCE_COLORS = {
        "F66": "gray",
        "M66": "deepskyblue",
        "V66": "tomato",
        "L66": "darkcyan",
        "A66": "orchid",
        "Y66": "limegreen",
        "I66": "darkviolet",
    }
    # Physical dimensions in inches from the three-row parameter p-value figure.
    PVALUE_REFERENCE_HEIGHT = 4.2 * 3
    PVALUE_PANEL_HEIGHT = PVALUE_REFERENCE_HEIGHT * (0.96 - 0.09) / (3 + 2 * 0.20)
    PVALUE_BOTTOM_MARGIN = PVALUE_REFERENCE_HEIGHT * 0.09
    PVALUE_TOP_MARGIN = PVALUE_REFERENCE_HEIGHT * (1 - 0.96)
    PVALUE_LEGEND_HEIGHT = PVALUE_REFERENCE_HEIGHT * -0.05
    PVALUE_FIGURE_HEIGHT = PVALUE_PANEL_HEIGHT + PVALUE_BOTTOM_MARGIN + PVALUE_TOP_MARGIN
    PVALUE_FILENAME = "pvalues_vs_cutoff.pdf"
    ODDS_RATIO_FILENAME = "odds_ratios_vs_cutoff.pdf"
    ODDS_BAR_WIDTH = 0.25
    CUTOFF_COLORS = {
        5.0: "#0072B2",
        5.5: "#E98E17",
        6.0: "#009607",
    }
    # Physical dimensions in inches from the 22 x 15 reference figure with three rows.
    ODDS_PANEL_HEIGHT = 15 * (0.95 - 0.12) / (3 + 2 * 0.24)
    ODDS_BOTTOM_MARGIN = 15 * 0.12
    ODDS_TOP_MARGIN = 15 * (1 - 0.95)
    ODDS_LEGEND_HEIGHT = 15 * 0.05
    ODDS_FIGURE_HEIGHT = ODDS_PANEL_HEIGHT + ODDS_BOTTOM_MARGIN + ODDS_TOP_MARGIN
    main()
