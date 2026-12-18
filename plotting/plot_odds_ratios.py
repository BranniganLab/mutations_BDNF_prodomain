import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
import matplotlib
matplotlib.use('Agg') 
from pathlib import Path
import argparse

"""
This script plots the odds ratios for all sequences and either all blob pairs or only 2 blob pairs.
"""

def read_OR_file(sequence): 
    """
    Reads the odds ratios from a file.

    Arguments
        sequence : str
            The sequence to read the odds ratios for

    Returns
        OR_data : pandas.DataFrame
            A DataFrame containing the odds ratios for the given sequence
    """

    OR_data = pd.read_csv(f"{input_path}/{sequence}_wrapped_centered_PIF_equil_del_odds_ratios_{association}.txt", sep=r'\s+', header=None)
    
    return OR_data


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


def calc_confidence_intervals(OR, a, b, c, d, n_independent_samples):
    """
    Computes the standard error of the log odds ratio and calculates the confidence interval for a 2x2 contingency table of counts (a, b, c, d)

    Arguments
        OR : float
            the odds ratio
        a : int
            number of positive counts in the first group
        b : int
            number of negative counts in the first group
        c : int
            number of positive counts in the second group
        d : int
            number of negative counts in the second group

    Returns
        ci_lower : float
            the lower bound of the 95% confidence interval
        ci_upper : float
            the upper bound of the 95% confidence interval
    """

    log_OR = np.log(OR)
    
    se_log_OR = np.sqrt(1/a + 1/b + 1/c + 1/d)

    n_frames = a + b + c + d

    se_log_OR_corrected = se_log_OR * np.sqrt(n_frames / n_independent_samples)

    z_score = 1.96 * se_log_OR_corrected

    ci_lower = np.exp(log_OR - z_score)
    ci_upper = np.exp(log_OR + z_score)

    return ci_lower, ci_upper

def scale_contingency_table(a, b, c, d, n_independent_samples):
    """
    Creates an adjusted table scaled counts (a, b, c, d) which sum to n_independent_samples

    Arguments
        a : int
            number of positive counts in the first group
        b : int
            number of negative counts in the first group
        c : int
            number of positive counts in the second group
        d : int
            number of negative counts in the second group

    Returns
        scaled_int : tuple of ints
            the integer-adjusted values of (a, b, c, d) that sum to n_independent_samples
    """

    counts = np.array([a, b, c, d], dtype=float)

    n_frames = counts.sum()

    scaled = counts * (n_independent_samples / n_frames)

    # Start with integer counts below the desired values
    scaled_int = np.floor(scaled).astype(int)

    # Number of observations still needed to reach n_independent_samples
    remainder = n_independent_samples - scaled_int.sum()

    # Give remaining observations to cells with largest fractional parts
    fractional = scaled - scaled_int
    order = np.argsort(fractional)[::-1]

    for i in order[:remainder]:
        scaled_int[i] += 1

    return scaled_int

def compute_fisher_exact(a, b, c, d, n_independent_samples):
    """
    Computes the Fisher's exact test for a 2x2 contingency table of counts (a, b, c, d)

    Arguments
        a : int
            number of positive counts in the first group
        b : int
            number of negative counts in the first group
        c : int
            number of positive counts in the second group
        d : int
            number of negative counts in the second group

    Returns
        odds_ratio : float
            the odds ratio
        p_value : float
            the p-value of the Fisher's exact test
    """

    # Corrected contingency table
    a_corrected, b_corrected, c_corrected, d_corrected = scale_contingency_table(a, b, c, d, n_independent_samples)

    # Fisher test using corrected values
    odds_ratio, p_value = stats.fisher_exact([[a_corrected, b_corrected], [c_corrected, d_corrected]])

    return odds_ratio, p_value

def association_to_blob_names(association):
    """
    Converts an association such as '8_12_to_12_2' to blob contact names such as 'v-m' and 'm-n'.

    Arguments
        association : str
            an association such as '8_12_to_12_2'

    Returns
        name_A : str
            a blob contact name such as 'v-m'
        name_B : str
            a blob contact name such as 'm-n'   
    """

    contact_A, contact_B = association.split("_to_")

    blob1_A, blob2_A = map(int, contact_A.split("_"))
    blob1_B, blob2_B = map(int, contact_B.split("_"))

    name_A = f"{blob_id_to_blob_name[blob1_A]}-{blob_id_to_blob_name[blob2_A]}"
    name_B = f"{blob_id_to_blob_name[blob1_B]}-{blob_id_to_blob_name[blob2_B]}"

    return name_A, name_B

def plot_OR(effective_sample_sizes):
    """
    Plots the odds ratios for all sequences of two blob pairs for a given association.

    Arguments
        None

    Returns
        None
    """

    odds_ratios = []
    ci_lowers = []
    ci_uppers = []
    p_values = []

    for sequence in sequences:
        data_df = read_OR_file(sequence)
        state_a = data_df.iloc[0, 1]
        state_b = data_df.iloc[0, 2]
        state_c = data_df.iloc[0, 3]
        state_d = data_df.iloc[0, 4]

        # Use Fisher exact test to determine whether the odds ratios are significant from 1
        n_independent_samples = effective_sample_sizes[sequence]
        fisher_OR, p = compute_fisher_exact(state_a, state_b, state_c, state_d, n_independent_samples)

        # Use Wald test for calculating the confidence intervals and plotting the error bars
        ci_lower, ci_upper = calc_confidence_intervals(fisher_OR, state_a, state_b, state_c, state_d, n_independent_samples)

        odds_ratios.append(fisher_OR)
        ci_lowers.append(ci_lower)
        ci_uppers.append(ci_upper)
        p_values.append(p)

    odds_ratios = np.array(odds_ratios)
    ci_lowers = np.array(ci_lowers)
    ci_uppers = np.array(ci_uppers)

    yerr = [odds_ratios - ci_lowers, ci_uppers - odds_ratios]

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.bar(sequences, odds_ratios, yerr=yerr, capsize=5, color='gray')

    plt.axhline(1.0, linestyle="--", color='black')

    for i, p in enumerate(p_values):

        if p < 0.001:
            star = "***"
        elif p < 0.01:
            star = "**"
        elif p < 0.05:
            star = "*"
        else:
            star = ""

        if star:
            plt.text(i,ci_uppers[i] + 0.0, star, ha="center", fontsize=16)

    contact_A, contact_B = association_to_blob_names(association)

    ylabel = fr"$\mathrm{{OR}}_{{{contact_A} \rightarrow {contact_B}}}$"

    ax.set_ylabel(ylabel, fontsize=20)
    ax.tick_params(axis='both', labelsize=18)

    plt.ylim(0,6.5)

    plt.tight_layout()

    plt.savefig(f"{output_path}/{association_name}_odds_ratios.pdf")
    plt.close()

if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Plot the odds ratios.")

    parser.add_argument("--association", required=True, help="Odds ratio association.")
    parser.add_argument("--input_path", required=True, help="Path to the input data.") 
    parser.add_argument("--output_path", required=True, help="Path to the output data.")
    parser.add_argument("--variant_blob_index", required=True, type=int)
    parser.add_argument("--mediator_blob_index", required=True, type=int)
    parser.add_argument("--N_blob_index", required=True, type=int)
    parser.add_argument("--C_blob_index", required=True, type=int)
    parser.add_argument("--effective_sample_sizes_file", required=True, help="Path to the tab-delimited effective sample-size summary.")
    parser.add_argument("--sequences", required=False, default="F66 M66 V66 L66 A66 Y66 I66", help="Sequence names.")

    args = parser.parse_args()

    association = args.association
    input_path = args.input_path
    output_path = args.output_path
    variant_blob_index = args.variant_blob_index
    mediator_blob_index = args.mediator_blob_index
    N_blob_index = args.N_blob_index
    C_blob_index = args.C_blob_index
    sequences = args.sequences.split()
    effective_sample_sizes = read_effective_sample_sizes(args.effective_sample_sizes_file)

    blob_id_to_blob_name = {
        args.variant_blob_index: "v",
        args.mediator_blob_index: "m",
        args.N_blob_index: "n",
        args.C_blob_index: "c",
    }

    association_name = "_".join(
        blob_id_to_blob_name[int(blob_id)]
        if blob_id != "to" else "to"
        for blob_id in args.association.split("_")
    )

    plot_OR(effective_sample_sizes)
