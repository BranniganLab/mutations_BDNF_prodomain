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


def do_stats(data):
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

        axis.bar(sequence, average_ree, color='gray')
        axis.errorbar(sequence, average_ree, yerr=do_stats(ree_data), capsize=3, elinewidth=1, color='black')
        print(sequence, round(average_ree, 1), round(do_stats(ree_data), 2))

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
    parser.add_argument("--n_independent_samples", required=False, default=1088, help="Number of samples (1088).")
    parser.add_argument("--sequences", required=False, default="F66 M66 V66 L66 A66 Y66 I66", help="Sequence names.")
    args = parser.parse_args()

    input_path = args.input_path
    output_path = args.output_path
    n_independent_samples = int(args.n_independent_samples)
    sequences = args.sequences.split()

    plot_avg_ree()


