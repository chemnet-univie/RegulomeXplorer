"""SAM (Significance Analysis of Microarrays) algorithm for two-group comparisons.

Implements a variant of the SAM algorithm that handles a variable number of
measured values per gene per group. Zero values are treated as missing and
are ignored using numpy masked operations.
"""

import numpy as np
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t
from itertools import combinations

# A version of SAM algorithm that can handle a different number of values per gene in each group:
# Zero values are missing values and are ignored using numpy masks.

# -----------------------------
# 1. Estimate the fudge factor s0
# -----------------------------
def __estimate_s0_tusher(fc, s, n_bins=20):
    """Estimate SAM fudge factor s0 using the method of Tusher, Tibshirani & Chu (2001).

    Selects the s0 candidate that minimises the coefficient of variation of the
    SAM statistic across bins of genes stratified by their standard error.

    Args:
        fc: Array of fold changes, one per gene.
        s: Array of standard errors, one per gene.
        n_bins: Number of bins used to stratify genes by standard error.

    Returns:
        Estimated fudge factor s0 as a float.
    """

    # candidate s0 values
    s0_candidates = np.percentile(s, np.linspace(0, 100, 100))

    best_s0 = None
    best_cv = np.inf

    for s0 in s0_candidates:
        d = fc / (s + s0)
        # bin genes by s
        bins = np.percentile(s, np.linspace(0, 100, n_bins+1))
        cv_values = []

        for i in range(n_bins):
            idx = (s >= bins[i]) & (s < bins[i+1])
            if np.sum(idx) < 2:
                continue

            d_bin = d[idx]
            mean = np.mean(np.abs(d_bin))
            sd = np.std(np.abs(d_bin))
            if mean > 0:
                cv_values.append(sd / mean)

        if len(cv_values) == 0:
            continue

        cv = np.mean(cv_values)

        if cv < best_cv:
            best_cv = cv
            best_s0 = s0

    return best_s0

# Vectorized computation of fc and s across genes (zeros treated as missing)
def __compute_fc_s(i1, i2):
    """Compute fold changes, standard errors, and effective degrees of freedom for all genes.

    Zeros are interpreted as missing values and excluded from all calculations.
    Variances and means are computed per gene using only the non-zero entries.
    The standard error is derived from a Welch-like formulation.

    Args:
        i1: 2-D array of intensities for group 1, shape (n_genes, n_samples1).
            Zero entries are treated as missing.
        i2: 2-D array of intensities for group 2, shape (n_genes, n_samples2).
            Zero entries are treated as missing.

    Returns:
        A tuple (fc, s, eff_dof) where:
            fc: Array of fold changes (mean2 - mean1), one per gene.
            s: Array of standard errors, one per gene.
            eff_dof: Array of effective degrees of freedom per gene.

    Raises:
        ValueError: If i1 and i2 do not have the same number of genes (rows).
    """
    i1 = np.asarray(i1, dtype=float)
    i2 = np.asarray(i2, dtype=float)
    if i1.shape[0] != i2.shape[0]:
        raise ValueError("intensities1 and intensities2 must have same number of genes")

    # masks for measured (positive) values, missing values are zero.
    m1 = i1 > 0
    m2 = i2 > 0

    # counts per gene
    c1 = m1.sum(axis=1).astype(float)
    c2 = m2.sum(axis=1).astype(float)

    # sums and sums of squares
    sum1 = i1.sum(axis=1)
    sum2 = i2.sum(axis=1)
    sumsq1 = (i1 * i1).sum(axis=1)
    sumsq2 = (i2 * i2).sum(axis=1)

    # means
    mean1 = np.full(sum1.shape, np.nan)
    mean2 = np.full(sum2.shape, np.nan)
    mask1 = c1 > 0
    mask2 = c2 > 0
    mean1[mask1] = sum1[mask1] / c1[mask1]
    mean2[mask2] = sum2[mask2] / c2[mask2]

    # sample variances
    var1 = np.full(sum1.shape, np.nan)
    var2 = np.full(sum1.shape, np.nan)
    mask_var1 = c1 > 1
    mask_var2 = c2 > 1
    var1[mask_var1] = (sumsq1[mask_var1] - c1[mask_var1] * mean1[mask_var1] ** 2) / (c1[mask_var1] - 1)
    var2[mask_var2] = (sumsq2[mask_var2] - c2[mask_var2] * mean2[mask_var2] ** 2) / (c2[mask_var2] - 1)

    fc = mean2 - mean1
    s = np.sqrt((var1 / c1) + (var2 / c2))
    # effective dof per gene (Welch-like, but simple pooled approximation)
    eff_dof = c1 + c2 - 2

    return fc, s, eff_dof


def sam(intensities1, intensities2, fdr=0.05, s0=-1):
    """Run the SAM analysis for two groups, treating zeros as missing values.

    Computes the SAM statistic for each gene, builds a permutation null
    distribution over all possible label assignments, selects a delta
    threshold that controls FDR, and returns fold changes, p-values, and
    data needed to produce SAM diagnostic plots.

    Args:
        intensities1: Log-intensity array of shape (n_genes, n_samples1) for group 1.
            Zero entries are treated as missing.
        intensities2: Log-intensity array of shape (n_genes, n_samples2) for group 2.
            Zero entries are treated as missing.
        fdr: Target false discovery rate used to choose the delta threshold.
        s0: Fudge factor added to the standard error denominator. Pass -1 to
            estimate s0 automatically using the Tusher method.

    Returns:
        A dict with the following keys:
            fc: Array of fold changes (mean2 - mean1) per gene.
            p: Array of two-sided p-values per gene.
            fc_curve: Fold-change values for the significance threshold curve.
            p_curve: Corresponding p-values for the significance threshold curve.
            s0: The fudge factor used (estimated or supplied).
            delta: The SAM delta threshold chosen to meet the target FDR.
            d_exp_sorted: Sorted expected SAM statistics for the SAM plot.
            d_obs_sorted: Sorted observed SAM statistics for the SAM plot.
            sig_ids: Array of row indices of significantly changed genes.
            n_samples1: Number of samples in group 1.
            n_samples2: Number of samples in group 2.
    """
    intensities1 = np.asarray(intensities1)
    intensities2 = np.asarray(intensities2)
    n_genes = intensities1.shape[0]
    n_samples1 = intensities1.shape[1]
    n_samples2 = intensities2.shape[1]

    # -----------------------------
    # 2. Compute SAM statistic for two intensity arrays
    # -----------------------------
    # Initialize
    d = np.full(n_genes, np.nan)

    fc, s, eff_dof = __compute_fc_s(intensities1, intensities2)

    if s0 == -1:
        s0 = __estimate_s0_tusher(fc, s)

    d = fc / (s + s0)

    # -----------------------------
    # 3. Permutation null distribution
    # -----------------------------

    # prepare the permutated labels:
    all_perms = []

    n_total = n_samples1+n_samples2
    for idx in combinations(range(n_total), n_samples1):
        mask = np.zeros(n_total, dtype=bool)
        mask[list(idx)] = True
        all_perms.append(mask)

    all_perms = np.array(all_perms)

    # remove original labeling
    all_perms = all_perms[1:]

    # prepare the data
    all_data = np.concatenate([intensities1, intensities2], axis=1)
    d_perm = np.full((len(all_perms), n_genes), np.nan)


    for i, perm in enumerate(all_perms):
        # split columns according to permuted labels
        cols1 = np.where(perm == True)[0]
        cols2 = np.where(perm == False)[0]
        g1 = all_data[:, cols1]
        g2 = all_data[:, cols2]
        fc_p, s_p, _ = __compute_fc_s(g1, g2)
        # compute d for this permutation where valid
        valid_p = ~np.isnan(fc_p) & ~np.isnan(s_p)
        if np.any(valid_p):
            d_perm[i, valid_p] = fc_p[valid_p] / (s_p[valid_p] + s0)

    # -----------------------------
    # 4. FDR / delta selection
    # -----------------------------
    delta = __choose_delta(d, d_perm, fdr)
    sig_ids = np.where(np.abs(d) > delta)[0]

    # -----------------------------
    # 5. create SAM plotting data
    # -----------------------------
    d_exp_sorted, d_obs_sorted = sam_obs_vs_exp_plot_data(d, d_perm)
    p, fc_curve, p_curve = sam_volcano_plot_data(eff_dof, fc, s, s0, delta)

    return {
        "fc": fc,
        "p": p,
        "fc_curve": fc_curve,
        "p_curve": p_curve,
        "s0": s0,
        "delta": delta,
        "d_exp_sorted": d_exp_sorted,
        "d_obs_sorted": d_obs_sorted,
        "sig_ids": sig_ids,
        "n_samples1": n_samples1,
        "n_samples2": n_samples2
    }


def __calc_fdr(d, d_perm, delta):
    """Compute the observed count and estimated FDR at a given delta threshold.

    Args:
        d: Array of observed SAM statistics, one per gene.
        d_perm: 2-D array of permuted SAM statistics, shape (n_permutations, n_genes).
        delta: Threshold value; genes with |d| > delta are called significant.

    Returns:
        A tuple (observed, fdr) where:
            observed: Number of genes called significant in the observed data.
            fdr: Estimated false discovery rate at this delta.
    """
    observed = np.sum(np.abs(d) > delta)
    perm_counts = np.sum(np.abs(d_perm) > delta, axis=1)
    expected = np.nanmean(perm_counts)
    fdr = expected / observed if observed > 0 else 0
    return observed, fdr


def __choose_delta(d, d_perm, target_fdr=0.05, n_deltas=1000):
    """Select the smallest delta such that the estimated FDR does not exceed target_fdr.

    Scans a grid of delta values from 0 to the maximum observed |d| and returns
    the first value for which the FDR criterion is satisfied. Falls back to the
    largest delta if no value satisfies the criterion.

    Args:
        d: Array of observed SAM statistics, one per gene.
        d_perm: 2-D array of permuted SAM statistics, shape (n_permutations, n_genes).
        target_fdr: Maximum acceptable false discovery rate.
        n_deltas: Number of candidate delta values to evaluate.

    Returns:
        Selected delta threshold as a float.
    """
    max_d = np.nanmax(np.abs(d))
    deltas = np.linspace(0, max_d, n_deltas)
    for delta in deltas:
        _, fdr = __calc_fdr(d, d_perm, delta)
        if fdr <= target_fdr:
            return delta
    return deltas[-1]


def sam_obs_vs_exp_plot_data(d_obs, d_perm):
    """Prepare sorted observed and expected SAM statistics for a SAM diagnostic plot.

    The expected statistic for each gene is taken as the mean of its SAM
    statistic across all permutations. Both arrays are sorted before returning
    so they can be plotted directly against each other.

    Args:
        d_obs: Array of observed SAM statistics, one per gene.
        d_perm: 2-D array of permuted SAM statistics, shape (n_permutations, n_genes).

    Returns:
        A tuple (d_exp_sorted, d_obs_sorted) of sorted arrays suitable for
        plotting expected vs. observed SAM statistics.
    """
    # expected statistic = mean over permutations
    d_exp = np.nanmean(d_perm, axis=0)
    mask = np.isfinite(d_exp)
    d_obs_masked = d_obs[mask]
    d_exp_masked = d_exp[mask]
    # sort values
    d_obs_sorted = np.sort(d_obs_masked)
    d_exp_sorted = np.sort(d_exp_masked)
    return d_exp_sorted, d_obs_sorted


def sam_volcano_plot_data(eff_dof, fc, s, s0, delta):
    """Compute p-values and SAM significance threshold curve data for a volcano plot.

    Derives two-sided p-values from a t-distribution using the per-gene fold
    changes and standard errors. Also computes the SAM significance boundary
    curve using the median effective degrees of freedom across all genes.

    Args:
        eff_dof: Array of effective degrees of freedom per gene.
        fc: Array of fold changes per gene.
        s: Array of standard errors per gene.
        s0: SAM fudge factor.
        delta: SAM delta threshold used to define the significance curve.

    Returns:
        A tuple (p, fc_curve, p_curve) where:
            p: Array of two-sided p-values per gene.
            fc_curve: Fold-change values along the significance boundary curve.
            p_curve: Corresponding p-values along the significance boundary curve.
    """

    # Compute t-statistics and two-sided p-values
    t_stat = fc / s
    p = 2 * (1 - t.cdf(np.abs(t_stat), eff_dof))
    # for the significance curve we use the median dof of the dataset.
    # for a fully imputed dataset this will be just the standard: dof = n1 + n2 - 2
    median_dof = np.median(eff_dof)
    fc_curve, p_curve = _sam_significance_threshold_curve(s, s0, delta, median_dof)

    return p, fc_curve, p_curve


def _sam_significance_threshold_curve(s, s0, delta, dof):
    """Generate the SAM significance boundary curve for a volcano plot.

    Samples the range of observed standard errors, computes the fold change
    boundary implied by the SAM delta threshold, and converts that boundary
    to p-values via the Student t-distribution.

    Args:
        s: Array of observed standard errors used to determine the plotting range.
        s0: SAM fudge factor.
        delta: SAM delta threshold.
        dof: Degrees of freedom used for the t-distribution curve.

    Returns:
        A tuple (fc_vals, p_vals) where:
            fc_vals: Fold-change values along the significance boundary.
            p_vals: Corresponding p-values along the significance boundary.
    """
    # Create the significance boundary curve
    # For plotting, use s_array range to define plotting range
    s_min = np.min(s)
    s_max = np.max(s)
    s_sample = np.linspace(s_min, s_max, 200)
    fc_vals = delta * (s_sample + s0)
    # Student's t-distribution curve:
    t_vals = fc_vals / s_sample
    # Corresponding p values as curve:
    p_vals = 2*(1 - t.cdf(t_vals, dof))
    return fc_vals, p_vals


def sam_plot(d_exp_sorted, d_obs_sorted, delta=None):
    """Create a SAM diagnostic plot of observed vs. expected SAM statistics.

    Plots each gene's observed SAM statistic against its expected statistic
    (mean over permutations). An identity line marks perfect agreement, and
    optional dashed lines mark the ±delta significance boundaries.

    Args:
        d_exp_sorted: Sorted array of expected SAM statistics.
        d_obs_sorted: Sorted array of observed SAM statistics.
        delta: Optional SAM delta threshold; when provided, dashed boundary
            lines are drawn at expected ± delta.
    """
    plt.figure(figsize=(6,6))

    plt.scatter(d_exp_sorted, d_obs_sorted, s=10)
    plt.plot(d_exp_sorted, d_exp_sorted, linewidth=2)

    if delta is not None:
        plt.plot(d_exp_sorted, d_exp_sorted + delta, linestyle="--")
        plt.plot(d_exp_sorted, d_exp_sorted - delta, linestyle="--")

    plt.xlabel("Expected d")
    plt.ylabel("Observed d")
    plt.title("SAM Plot")

    plt.show()


def sam_volcano_plot(fc, p, fc_curve, p_curve, sig_indices=None):
    """Create a volcano plot with the SAM significance boundary curve.

    Plots -log10(p) against fold change for all genes. Genes listed in
    sig_indices are highlighted in red with a larger marker. The SAM
    significance boundary is drawn as a red curve on both sides of the
    fold-change axis.

    Args:
        fc: Array of fold change values per gene.
        p: Array of two-sided p-values per gene.
        fc_curve: Fold-change values for the right-hand significance boundary.
        p_curve: Corresponding p-values for the significance boundary.
        sig_indices: Optional array of integer indices identifying significant
            genes; these are coloured red and enlarged in the scatter plot.
    """

    y = -np.log10(p)
    y_curve = -np.log10(p_curve)

    plt.figure(figsize=(6,6))
    # color significant genes if indices provided (indices are relative to fc/s arrays)
    if sig_indices is not None and len(sig_indices) > 0:
        colors = np.array(['#1f77b4'] * len(fc))
        colors[np.asarray(sig_indices)] = '#d62728'
        sizes = np.full(len(fc), 10)
        sizes[np.asarray(sig_indices)] = 30
        plt.scatter(fc, y, c=colors, s=sizes, alpha=0.8)
    else:
        plt.scatter(fc, y, s=10, alpha=0.7)

    plt.plot(fc_curve, y_curve, color='red', linewidth=2, label='Significance curve')
    plt.plot(-fc_curve, y_curve, color='red', linewidth=2)

    plt.xlabel("log2 Fold Change")
    plt.ylabel("-log10(p-value)")
    plt.title("Volcano Plot")
    plt.grid(True)
    plt.show()


def do_sam(values1, values2,
           min_samples = 3,
           target_fdr = 0.05,
           s0 = -1,
           do_log_transform = True):
    """Run a complete SAM analysis with pre-filtering, optional log transform, and index remapping.

    Filters out genes that do not have at least min_samples non-zero measurements
    in each group, optionally log2-transforms non-zero intensities, runs the core
    SAM algorithm, and then remaps the results back to the original gene index space.

    This implementation closely follows the R/Bioconductor SAM approach but can
    handle missing values without imputation, typically yielding slightly fewer
    significant proteins than Bioconductor SAM.

    Args:
        values1: 2-D array of intensities for group 1, shape (n_genes, n_samples1).
            Zero entries are treated as missing.
        values2: 2-D array of intensities for group 2, shape (n_genes, n_samples2).
            Zero entries are treated as missing.
        min_samples: Minimum number of non-zero values required per group for a
            gene to be included in the analysis.
        target_fdr: Target false discovery rate passed to the SAM algorithm.
        s0: Fudge factor; pass -1 to estimate automatically.
        do_log_transform: When True, non-zero entries are log2-transformed before
            the SAM analysis is performed.

    Returns:
        A dict equivalent to the output of sam(), with fc, p, and sig_ids remapped
        to the full original gene index space (NaN for filtered-out genes).
    """

    # initially remove all rows which don't have enough samples per group:
    # Count non-zero values along axis=1 (rows)
    num_proteins = values1.shape[0]
    nonzero_counts1 = np.count_nonzero(values1, axis=1)
    nonzero_counts2 = np.count_nonzero(values2, axis=1)
    valid_rows = np.where((nonzero_counts1 >= min_samples) & (nonzero_counts2 >= min_samples))[0]
    valid_vals1 = values1[valid_rows]
    valid_vals2 = values2[valid_rows]

    if do_log_transform:
        # convert to log2 intensities; apply only to non-zero (non-missing) values
        nz1 = valid_vals1 > 0
        nz2 = valid_vals2 > 0
        valid_vals1[nz1] = np.log2(valid_vals1[nz1])
        valid_vals2[nz2] = np.log2(valid_vals2[nz2])

    result = sam(valid_vals1, valid_vals2, fdr = target_fdr, s0 = s0)

    # re-map sam results to original intensity arrays with all rows:
    fc_values = np.full(num_proteins, np.nan)
    fc_values[valid_rows] = result['fc']
    p_values = np.full(num_proteins, np.nan)
    p_values[valid_rows] = result['p']
    sam_sig_rows = result["sig_ids"]
    sig_rows = valid_rows[sam_sig_rows]

    # write values back into result dict wich will be passed on:
    result['fc'] = fc_values
    result['p'] = p_values
    result['sig_ids'] = sig_rows

    return result

# -----------------------------
# 6. Usage example
# -----------------------------
if __name__ == "__main__":
    np.random.seed(42)
    genes = 500
    samples1 = 5
    samples2 = 5

    # simulate data with zeros as missing
    intensities1 = np.random.normal(loc=10000, scale=200, size=(genes, samples1))
    intensities2 = np.random.normal(loc=10000, scale=200, size=(genes, samples2))

    # randomly introduce zeros
    mask1 = np.random.rand(genes, samples1) < 0.01
    mask2 = np.random.rand(genes, samples2) < 0.05
    intensities1[mask1] = 0
    intensities2[mask2] = 0

    intensities2[10, :] = intensities2[10, :] + 1000
    # intensities2[50:450, :] = 0
    #intensities2[12, :] = intensities2[12, :] + 20
    fdr = 0.05
    result = do_sam(intensities1, intensities2, min_samples=3, target_fdr=fdr)

    fc = result["fc"]
    p = result["p"]
    fc_curve = result["fc_curve"]
    p_curve = result["p_curve"]
    s0 = result["s0"]
    delta = result['delta']
    sig_genes = result['sig_genes']
    d_exp_sorted = result['d_exp_sorted']
    d_obs_sorted = result['d_obs_sorted']


    print(f"Estimated s0: {s0:.3f}")
    print(f"Chosen delta for target FDR {fdr}: {delta:.3f}")
    print(f"Number of significant genes: {len(sig_genes)}")

    sam_plot(d_exp_sorted, d_obs_sorted, delta)
    sam_volcano_plot(fc, p, fc_curve, p_curve, sig_indices=sig_genes)
