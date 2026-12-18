import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import argparse
from pathlib import Path

"""
This script plots the average end-to-end distance.
"""


def read_data(sequence):
    """
    Reads a file containing the end-to-end distance data for a given sequence.

    Arguments
        sequence : str
            The sequence name.

    Returns
        data : pandas.DataFrame
            A DataFrame containing the data.
    """

    data = pd.read_csv(f'{input_path}/ree_{sequence}_wrapped_centered_PIF_equil_del.txt', sep=r'\s', header=None, names=['data'], engine='python')

    return data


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


def do_stats(data, n_independent_samples):
    """
    Computes the standard error of the mean for the given data.

    Arguments
        data : pandas.DataFrame
            A DataFrame containing the data.

    Returns
        sem : float
            The standard error of the mean.
    """

    data_values = data['data'].to_numpy()
    standard_deviation = np.std(data_values, ddof=1)
    sem = standard_deviation / np.sqrt(n_independent_samples)

    return float(sem)


def average_data(data):
    """
    Computes the average of the given data.

    Arguments
        data : pandas.DataFrame
            A DataFrame containing the data.

    Returns
        float
            The average end-to-end distance.
    """

    return data['data'].mean()


def plot_avg_ree():
    """
    Plots average end-to-end distance as a bar chart.

    Arguments
    Returns
        None
    """

    figure, axis = plt.subplots(figsize=(8, 6))

    for sequence in sequences:
        ree_data = read_data(sequence)
        average_ree = average_data(ree_data)
        n_independent_samples = effective_sample_sizes[sequence]
        standard_error = do_stats(ree_data, n_independent_samples)

        axis.bar(sequence, average_ree, color='gray')
        axis.errorbar(sequence, average_ree, yerr=standard_error, capsize=3, elinewidth=1, color='black')
        print(sequence, round(average_ree, 1), round(standard_error, 2))

    axis.set_ylabel(r'$\langle R_{ee} \rangle$ (Å)', fontsize=20)
    axis.set_ylim(30, 42)
    axis.tick_params(axis='both', labelsize=18)

    plt.tight_layout()
    plt.savefig(f"{output_path}/avg_ree.pdf")
    plt.close()


if __name__ == '__main__':

    parser = argparse.ArgumentParser(description="Plot the average end-to-end distance by sequence.")

    parser.add_argument("--input_path", required=True, help="Path to the input data.")
    parser.add_argument("--output_path", required=True, help="Path to the output data.")
    parser.add_argument("--effective_sample_sizes_file", required=True, help="Path to the tab-delimited effective sample-size summary.")
    parser.add_argument("--sequences", required=False, default="F66 M66 V66 L66 A66 Y66 I66", help="Sequence names.")
    args = parser.parse_args()

    input_path = args.input_path
    output_path = args.output_path
    sequences = args.sequences.split()
    effective_sample_sizes = read_effective_sample_sizes(args.effective_sample_sizes_file)

    plot_avg_ree()


