import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from scipy import stats
from matplotlib.ticker import MultipleLocator
import argparse

"""
This script plots the radius of gyration vs a termini association (e.g. end-to-end distance and terminal blob contacts)
The data used for the Rg was generated from "calc_rg_of_protein.tcl"
The data used for the Ree was generated from "calc_ree_of_protein.tcl" which calculates the distance between the of the Oxygen and Nitrogen of the termini of the blob 
The data used for the terminal blob distances was generated from "calc_one_pair_blob_contact.tcl"
"""

def read_data(sequence, data_type):
    """
    Reads a data file that the user specifies ('rg' or 'ree' or 'single_pair_blob_contact_2_16').
    
    Arguments
        sequence : str
            The sequence name.
        data_type : str
            The type of data to read ('rg', 'ree', or 'single_pair_blob_contact_2_16').
    
    Returns
        data : pandas.DataFrame
            A DataFrame containing the data.
    """

    data = pd.read_csv(f'{input_path}/{data_type}_{sequence}_wrapped_centered_PIF_equil_del.txt', sep=r'\s', header=None, names=['data'], engine='python')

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


def average_data(data):
    """
    Computes the average of the given data.

    Arguments
        data : pandas.DataFrame
            Contains the data for each frame of the given blob.

    Returns
        float
            The average value for the given blob.
    """
    
    return data['data'].mean()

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


def bootstrap_pearson_ci(x, y, n_bootstrap, confidence, seed):
    """
    Calculate a bootstrap confidence interval for Pearson's correlation.

    Parameters
    ----------
    x, y : array-like
        Paired observations.
    n_bootstrap : int
        Number of bootstrap resamples.
    confidence : float
        Confidence level (default 95%).
    seed : int
        Random seed for reproducibility.

    Returns
    -------
    r : float
        Observed Pearson correlation coefficient.
    ci_lower, ci_upper : float
        Lower and upper confidence interval bounds.
    """

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    if len(x) != len(y) or len(x) < 3:
        raise ValueError("Pearson correlation requires at least three paired observations.")

    if np.std(x) == 0 or np.std(y) == 0:
        raise ValueError("Pearson correlation is undefined when either variable has no variation.")

    rng = np.random.default_rng(seed)

    r = stats.pearsonr(x, y).statistic

    bootstrap_r = []

    for bootstrap_index in range(n_bootstrap):

        indices = rng.choice(len(x), size=len(x), replace=True)

        x_boot = x[indices]
        y_boot = y[indices]

        # Skip resamples with no variation
        if np.std(x_boot) == 0 or np.std(y_boot) == 0:
            continue

        r_boot = stats.pearsonr(x_boot, y_boot).statistic

        bootstrap_r.append(r_boot)

    if not bootstrap_r:
        raise ValueError("All bootstrap resamples had zero variation; confidence interval is undefined.")

    alpha = 1 - confidence

    ci_lower, ci_upper = np.percentile(
        bootstrap_r,
        [100 * alpha / 2, 100 * (1 - alpha / 2)]
    )

    return r, ci_lower, ci_upper


def plot_rg_vs_ree(ax, correlation_results):
    """
    Plot average Rg versus average Ree.
        
    Arguments
        ax : matplotlib.axes._subplots.AxesSubplot
            The axes on which to plot the data.
    correlation_results : list
        List to which the correlation statistics are appended.
    
    Returns
        None
    """
    rg_values = []
    ree_values = []

    for sequence in sequences:
        rg = read_data(sequence, 'rg') 
        sem_rg = do_stats(rg, effective_sample_sizes[sequence])
        avg_rg = average_data(read_data(sequence, 'rg'))
        avg_ree = average_data(read_data(sequence, 'ree'))

        ax.scatter(avg_ree, avg_rg, s=50, color='black')
        ax.errorbar(avg_ree, avg_rg, yerr=sem_rg, capsize=3, elinewidth=1, color='black')
        ax.annotate(sequence, (avg_ree, avg_rg), textcoords="offset points", xytext=(15, 30), ha="right", fontsize=17)
        
        rg_values.append(avg_rg)
        ree_values.append(avg_ree)

    r, ci_lower, ci_upper = bootstrap_pearson_ci(ree_values, rg_values, N_BOOTSTRAP, CONFIDENCE_LEVEL, BOOTSTRAP_SEED)
    p = stats.pearsonr(ree_values, rg_values).pvalue
    correlation_results.append(("Rg_vs_Ree", len(sequences), r, ci_lower, ci_upper, p))

    ax.set_xlim(30, 38)
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.set_xlabel(r'$\langle R_{ee} \rangle$ (Å)', fontsize=20)

# def plot_rg_vs_n_c_contacts(ax):
#     """
#     Plot average Rg versus frequency of states with termini contacts.
        
#     Arguments
#         ax : matplotlib.axes._subplots.AxesSubplot
#             The axes on which to plot the data.

#     Returns
#         None
#     """
#     rg_values = []
#     termini_values = []

#     for sequence in sequences:
#         rg = read_data(sequence, 'rg')
#         sem_rg = do_stats(rg, effective_sample_sizes[sequence])
#         avg_rg = average_data(read_data(sequence, 'rg'))
#         contact_frequency = (average_data(read_data(sequence, 'single_pair_blob_contact_2_16'))) * 100
        
#         ax.scatter(contact_frequency, avg_rg, s=50, color='black')
#         ax.errorbar(contact_frequency, avg_rg, yerr=sem_rg, capsize=3, elinewidth=1, color='black')
#         ax.annotate(sequence, (contact_frequency, avg_rg), textcoords="offset points", xytext=(0, 28), ha="center", fontsize=17)

#         rg_values.append(avg_rg)
#         termini_values.append(contact_frequency)

#     r, p = stats.pearsonr(termini_values, rg_values)

#     ax.set_xlabel(r'$n$-$c$ contact frequency (%)',fontsize=20)
#     ax.set_xlim(26, 52)
#     ax.xaxis.set_major_locator(MultipleLocator(3))

def plot_ree_vs_n_c_contacts(ax, correlation_results):
    """
    Plot average Ree versus frequency of states that display termini contacts.
        
    Arguments
        ax : matplotlib.axes._subplots.AxesSubplot
            The axes on which to plot the data.
    correlation_results : list
        List to which the correlation statistics are appended.

    Returns
        None
    """
    ree_values = []
    termini_values = []

    for sequence in sequences:
        ree = read_data(sequence, 'ree')
        sem_ree = do_stats(ree, effective_sample_sizes[sequence])
        avg_ree = average_data(read_data(sequence, 'ree'))
        n_c_contact_frequency = (average_data(read_data(sequence, f'single_pair_blob_contact_{N_blob_index}_{C_blob_index}'))) * 100
        
        ax.scatter(n_c_contact_frequency, avg_ree, s=50, color='black')
        ax.errorbar(n_c_contact_frequency, avg_ree, yerr=sem_ree, capsize=3, elinewidth=1, color='black')
        ax.annotate(sequence, (n_c_contact_frequency, avg_ree), textcoords="offset points", xytext=(0, 28), ha="center", fontsize=17)
        ree_values.append(avg_ree)
        termini_values.append(n_c_contact_frequency)

    r, ci_lower, ci_upper = bootstrap_pearson_ci(termini_values, ree_values, N_BOOTSTRAP, CONFIDENCE_LEVEL, BOOTSTRAP_SEED + 1)
    p = stats.pearsonr(termini_values, ree_values).pvalue
    correlation_results.append(("Ree_vs_NC_contact_frequency", len(sequences), r, ci_lower, ci_upper, p))

    ax.set_xlabel(r'$n$-$c$ contact frequency (%)',fontsize=20)
    ax.set_xlim(26, 52)
    ax.xaxis.set_major_locator(MultipleLocator(3))

def plot_multipanel():
    """
    Generates a figure with:
        Top left:  Rg vs Ree
        Top right: Rg vs Termini-contact frequency
        Bottom right: Ree vs Termini-contact frequency
        
    Arguments
        None

    Returns
        None
    """
    fig, axes = plt.subplots(1,2,figsize=(15, 6))

    correlation_results = []

    # Left panel
    plot_rg_vs_ree(axes[0], correlation_results)

    # Right panel
    # plot_rg_vs_n_c_contacts(axes[0, 1])

    # Right panel
    plot_ree_vs_n_c_contacts(axes[1], correlation_results)

    axes[0].set_ylabel(r'$\langle R_{g} \rangle$ (Å)', fontsize=20)
    axes[0].set_ylim(17.7, 19.4)
    axes[0].tick_params(axis='both', labelsize=18)
    axes[0].yaxis.set_major_locator(MultipleLocator(0.2))

    # axes.tick_params(axis='both', labelsize=18)

    axes[1].set_ylabel(r'$\langle R_{ee} \rangle$ (Å)', fontsize=20)
    axes[1].set_ylim(30, 42)
    axes[1].tick_params(axis='both', labelsize=18)

    # axes[1, 1].axis('off')  # Hide the bottom right panel

    fig.subplots_adjust(wspace=0.17)
    plt.savefig(f"{output_path}/global_property_correlations.pdf",bbox_inches='tight')
    plt.close()

    results_file = f"{output_path}/{RESULTS_FILENAME}"
    with open(results_file, "w") as results:
        results.write("Correlation\tN_sequences\tPearson_r\tCI_lower\tCI_upper\tP_value\tConfidence\tBootstrap_resamples\n")
        for correlation in correlation_results:
            results.write(f"{correlation[0]}\t{correlation[1]}\t{correlation[2]:.6g}\t{correlation[3]:.6g}\t{correlation[4]:.6g}\t{correlation[5]:.6g}\t{CONFIDENCE_LEVEL}\t{N_BOOTSTRAP}\n")

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description="Plots rg vs ree, rg vs termini contact frequency and ree vs termini contact frequency.")

    parser.add_argument("--input_path", required=True, help="Path to the input data.") 
    parser.add_argument("--output_path", required=True, help="Path to the output data.")
    parser.add_argument("--effective_sample_sizes_file", required=True, help="Path to the tab-delimited effective sample-size summary.")
    parser.add_argument("--sequences", required=False, default="V66 M66 F66 A66 Y66 L66 I66", help="Sequence names.")
    parser.add_argument("--N_blob_index", required=False, default=2, help="Index of the N-terminal blob depending on blobulation settings.")
    parser.add_argument("--C_blob_index", required=False, default=16, help="Index of the C-terminal blob depending on blobulation settings.")
    parser.add_argument("--n_bootstrap", required=False, type=int, default=10000, help="Number of bootstrap resamples.")
    parser.add_argument("--seed", required=False, type=int, default=42, help="Random seed for reproducible bootstrap confidence intervals.")
    
    args = parser.parse_args()

    input_path = args.input_path
    output_path = args.output_path
    sequences = args.sequences.split()
    effective_sample_sizes = read_effective_sample_sizes(args.effective_sample_sizes_file)
    N_blob_index = int(args.N_blob_index)
    C_blob_index = int(args.C_blob_index)
    N_BOOTSTRAP = args.n_bootstrap
    BOOTSTRAP_SEED = args.seed

    N_BOOTSTRAP = 10000
    CONFIDENCE_LEVEL = 0.95
    BOOTSTRAP_SEED = 42 # random seed for reproducible bootstrap confidence intervals
    RESULTS_FILENAME = "global_property_correlation_statistics.txt"

    if N_BOOTSTRAP < 1:
        raise ValueError("n_bootstrap must be positive.")

    plot_multipanel()


