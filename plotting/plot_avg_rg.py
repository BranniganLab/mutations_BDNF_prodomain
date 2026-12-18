import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np
import argparse
from pathlib import Path

"""
This script plots average radius of gyration and compares trajectory processing
using production-frame deletion percentages from the fixed 20 Å PIF cutoff.
"""

def read_data(sequence):
    """
    Reads a file containing the radius of gyration data for a given sequence.
    
    Arguments
        sequence : str
            The sequence name.

    Returns
        data : pandas.DataFrame
            A DataFrame containing the data.
    """

    data = pd.read_csv(f'{input_path}/rg_{sequence}_wrapped_centered_PIF_equil_del.txt', sep=r'\s', header=None, names=['data'], engine='python')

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
    Compute the standard error of the mean (SEM) for the given data.
    
    Arguments
        data : pandas.DataFrame
            A DataFrame containing the data.
        n_independent_samples : int
            Number of independent samples.

    Returns
        sem : float
            The standard error of the mean.
    """

    data = data['data'].to_numpy()
    std = np.std(data, ddof=1)
    sem = std / np.sqrt(n_independent_samples)

    return float(sem)

def average_data(data):
    """
    Computes the average of the given data.

    Arguments  
        data : pandas.DataFrame
            Contains the data

    Returns
        data['data'].mean() : float
            The average data.
    """
    
    return data['data'].mean()

def plot_avg_rg(effective_sample_sizes):
    """
    Plots the radius of gyration data as a bar chart.

    Arguments
        effective_sample_sizes : dict
            Mapping of sequence names to integer effective sample sizes.

    Returns
        None
    """

    fig, ax = plt.subplots(figsize=(8, 6))

    for sequence in sequences:
        rg_data = read_data(sequence)
        avg_rg = average_data(rg_data)
        n_independent_samples = effective_sample_sizes[sequence]
        standard_error = do_stats(rg_data, n_independent_samples)

        ax.bar(sequence, avg_rg, color='gray')
        ax.errorbar(sequence, avg_rg, yerr=standard_error, capsize=3, elinewidth=1, color='black')
        print(sequence, round(avg_rg, 1), round(standard_error, 2))
    
    ax.set_ylabel(r'$\langle R_{g} \rangle$ (Å)', fontsize=20)

    ax.set_ylim(17.7, 19.4)
    ax.tick_params(axis='both', labelsize=18)

    plt.tight_layout()
    plt.savefig(f"{output_path}/avg_rg.pdf")
    plt.close()

def read_production_data(input_path, sequence):
    """
    Reads the original production Rg data processed with the 20 Å PIF cutoff.

    Arguments
        input_path : pathlib.Path
            Directory containing the original Rg files and deletion lists.
        sequence : str
            The sequence name.

    Returns
        data : pandas.DataFrame
            A DataFrame containing the data.
    """

    data_file = input_path / f'rg_{sequence}_{ORIGINAL_TRAJECTORY_EXTENSION}.txt'
    data = pd.read_csv(data_file, sep=r'\s', header=None, names=['data'], engine='python')

    return data

def do_stats_for_data(data, n_independent_samples):
    """
    Computes the standard error of the mean for the given data.

    Arguments
        data : pandas.DataFrame
            A DataFrame containing the data.
        n_independent_samples : int
            Number of independent samples.

    Returns
        sem : float
            The standard error of the mean.
    """

    data_values = data['data'].to_numpy()
    standard_deviation = np.std(data_values, ddof=1)
    sem = standard_deviation / np.sqrt(n_independent_samples)

    return float(sem)

def get_deleted_production_frames(input_path, sequence, production_start_frame):
    """
    Counts unique deleted production frames using original trajectory indices.

    Arguments
        input_path : pathlib.Path
            Directory containing the original Rg files and deletion lists.
        sequence : str
            Sequence name.
        production_start_frame : int
            First original trajectory frame included in production (inclusive).

    Returns
        int
            Number of deleted frames at or after the production start frame.
    """

    deletion_file = input_path / f"{sequence}_mindist_frames_to_delete.txt"
    with deletion_file.open() as frame_file:
        deleted_frames = np.array([int(line.strip()) for line in frame_file if line.strip()], dtype=int)
    deleted_production_frames = np.unique(deleted_frames[deleted_frames >= production_start_frame])

    return len(deleted_production_frames)


def read_comparison_data(input_path, sequence):
    """
    Reads Rg data from the trajectory with periodic-image removal before 8000.

    Arguments
        input_path : pathlib.Path
            Directory containing the comparison Rg files.
        sequence : str
            Sequence name.

    Returns
        pandas.DataFrame
            Radius-of-gyration values in the data column.
    """

    data_file = input_path / f'rg_{sequence}_{COMPARISON_TRAJECTORY_EXTENSION}.txt'
    data = pd.read_csv(data_file, sep=r'\s+', header=None, names=['data'])

    return data


def plot_avg_rg_vs_deleted_frames(input_path, output_path, sequences, effective_sample_sizes, production_start_frame, comparison_input_path=None):
    """
    Plots mean Rg versus the percentage of production frames with PIF contacts.

    Counts retained frames from the Rg file and deleted production frames from
    the deletion list. The percentage is 100 * deleted / (retained + deleted)
    for the main analysis trajectory, and describes PIF contact prevalence.
    Mean Rg and SEM use the existing PIF- and equilibration-filtered Rg files.
    Optional comparison means and SEMs are overlaid as triangles at the same
    original deleted-frame percentages. Comparison frame counts do not alter
    the x coordinates. Table count columns retain the original processing
    counts; Rg_frames records the number used for each plotted mean.
    Only the 20 Å PIF cutoff is used.

    Arguments
        input_path : pathlib.Path
            Directory containing the original Rg files and deletion lists.
        output_path : pathlib.Path
            Directory for the figure and tabulated results.
        sequences : list[str]
            Sequence names to plot.
        effective_sample_sizes : dict
            Mapping of sequence names to integer effective sample sizes used
            for SEM.
        production_start_frame : int
            First original production frame, included in the counts.
        comparison_input_path : pathlib.Path or None
            Directory containing rg_<sequence>_wrapped_centered_PIF_before_8000_equil_del.txt.
            When omitted, only the original data are plotted.

    Returns
        None
    """

    figure, axis = plt.subplots(figsize=(8, 6))
    results = []
    for sequence in sequences:
        deleted_count = get_deleted_production_frames(input_path, sequence, production_start_frame)
        rg_data = read_production_data(input_path, sequence)
        retained_count = len(rg_data)
        production_count = retained_count + deleted_count
        deleted_percentage = 100 * deleted_count / production_count
        average_rg = average_data(rg_data)
        n_independent_samples = effective_sample_sizes[sequence]
        sem = do_stats_for_data(rg_data, n_independent_samples)
        results.append((sequence, PERIODIC_IMAGE_CUTOFF_ANGSTROMS, retained_count, deleted_count, production_count, deleted_percentage, average_rg, sem, ORIGINAL_TRAJECTORY_EXTENSION, retained_count))
        axis.errorbar(deleted_percentage, average_rg, yerr=sem, marker='o', markersize=10, capsize=5, elinewidth=1, color=SEQUENCE_COLORS[sequence], label=sequence)
        if comparison_input_path is not None:
            comparison_data = read_comparison_data(comparison_input_path, sequence)
            comparison_average_rg = average_data(comparison_data)
            comparison_sem = do_stats_for_data(comparison_data, n_independent_samples)
            results.append((sequence, PERIODIC_IMAGE_CUTOFF_ANGSTROMS, retained_count, deleted_count, production_count, deleted_percentage, comparison_average_rg, comparison_sem, COMPARISON_TRAJECTORY_EXTENSION, len(comparison_data)))
            axis.errorbar(deleted_percentage, comparison_average_rg, yerr=comparison_sem, marker='^', linestyle='none', markersize=10, capsize=5, elinewidth=1, color=SEQUENCE_COLORS[sequence])

    axis.set_xlabel('Production frames with\nperiodic-image contacts (%)', fontsize=20)
    axis.set_xticks(DELETED_PERCENT_TICKS)
    axis.set_xticklabels([f'{tick:.1f}' for tick in DELETED_PERCENT_TICKS])
    axis.set_ylabel(r'$\langle R_{g} \rangle$ (Å)', fontsize=20)
    axis.set_ylim(17.7, 19.4)
    axis.tick_params(axis='both', labelsize=18)
    sequence_legend = axis.legend(frameon=False, fontsize=15)
    if comparison_input_path is not None:
        axis.add_artist(sequence_legend)
        trajectory_handles = [Line2D([], [], color='black', marker='o', linestyle='none', markersize=10), Line2D([], [], color='black', marker='^', linestyle='none', markersize=10)]
        trajectory_labels = ['Removed', 'Retained']
        axis.legend(trajectory_handles, trajectory_labels, loc='lower right', frameon=False, fontsize=15)
    output_path.mkdir(parents=True, exist_ok=True)
    figure.tight_layout()
    figure_path = output_path / DELETED_FRAMES_FIGURE_FILENAME
    figure.savefig(figure_path)
    plt.close(figure)
    results_path = output_path / DELETED_FRAMES_TABLE_FILENAME
    results_table = pd.DataFrame(results, columns=DELETED_FRAMES_TABLE_COLUMNS)
    results_table.to_csv(results_path, sep='\t', index=False)


PERIODIC_IMAGE_CUTOFF_ANGSTROMS = 20
DELETED_PERCENT_TICKS = [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2]
PRODUCTION_START_FRAME = 8000
DELETED_FRAMES_FIGURE_FILENAME = 'avg_rg_vs_deleted_production_frames.pdf'
DELETED_FRAMES_TABLE_FILENAME = 'avg_rg_vs_deleted_production_frames.txt'
DELETED_FRAMES_TABLE_COLUMNS = ['Sequence', 'Cutoff_A', 'Retained_Rg_frames', 'Deleted_production_frames', 'Retained_plus_deleted_frames', 'Deleted_percent', 'Mean_Rg_A', 'SEM_A']
DELETED_FRAMES_TABLE_COLUMNS += ['Trajectory_extension', 'Rg_frames']
ORIGINAL_TRAJECTORY_EXTENSION = 'wrapped_centered_PIF_equil_del'
COMPARISON_TRAJECTORY_EXTENSION = 'wrapped_centered_PIF_before_8000_equil_del'
SEQUENCE_COLORS = {
    'F66': 'gray',
    'M66': 'deepskyblue',
    'V66': 'tomato',
    'L66': 'darkcyan',
    'A66': 'orchid',
    'Y66': 'limegreen',
    'I66': 'darkviolet',
}

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description="Plot the average radius of gyration.")

    parser.add_argument("--input_path", required=True, help="Directory containing the original Rg files and deletion lists.")
    parser.add_argument("--output_path", required=True, help="Path to the output data.")
    parser.add_argument("--comparison_input_path", type=Path, default=None, help="Directory of before-8000 PIF-removal Rg files to overlay as triangles.")
    parser.add_argument("--effective_sample_sizes_file", required=True, help="Path to the tab-delimited effective sample-size summary.")
    parser.add_argument("--sequences", required=False, default="F66 M66 V66 L66 A66 Y66 I66", help="Sequence names.")
    parser.add_argument("--production_start_frame", type=int, default=PRODUCTION_START_FRAME, help="First original production frame, inclusive (8000).")

    args = parser.parse_args()

    input_path = args.input_path
    output_path = args.output_path
    sequences = args.sequences.split()
    effective_sample_sizes = read_effective_sample_sizes(args.effective_sample_sizes_file)

    plot_avg_rg(effective_sample_sizes)
    plot_avg_rg_vs_deleted_frames(Path(input_path), Path(output_path), sequences, effective_sample_sizes, args.production_start_frame, args.comparison_input_path)

