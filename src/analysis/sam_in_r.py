"""SAM (Significance Analysis of Microarrays) wrappers that delegate to R packages.

This module provides a SAM implementation that call R via rpy2 using the Bioconductor ``siggenes``
package. It exposes a compatible interface to the pure-Python SAM in
``analysis.sam``.
"""
import threading

import numpy as np
import rpy2.robjects as ro
from rpy2.robjects import numpy2ri
from rpy2.robjects.conversion import localconverter
from rpy2.robjects import default_converter

from analysis.sam import sam_volcano_plot_data

_R_CALL_LOCK = threading.Lock()


def _compute_fc_s(i1, i2):
    """Compute per-gene fold-change, standard error, and effective degrees of freedom.

    Mirrors the ``__compute_fc_s`` helper in ``src/analysis/sam.py`` exactly.
    Zeros in the input arrays are treated as missing observations and are
    excluded from means and variances.

    Args:
        i1: 2-D array of shape (n_genes, n_samples) for group 1. Zeros are
            treated as missing values.
        i2: 2-D array of shape (n_genes, n_samples) for group 2. Zeros are
            treated as missing values.

    Returns:
        A tuple (fc, s, eff_dof) where each element is a 1-D array of length
        n_genes. fc is the mean difference (group2 minus group1), s is the
        pooled standard error, and eff_dof is the effective degrees of freedom.

    Raises:
        ValueError: If i1 and i2 do not have the same number of genes (rows).
    """
    i1 = np.asarray(i1, dtype=float)
    i2 = np.asarray(i2, dtype=float)
    if i1.shape[0] != i2.shape[0]:
        raise ValueError("intensities1 and intensities2 must have same number of genes")

    m1 = i1 > 0
    m2 = i2 > 0

    c1 = m1.sum(axis=1).astype(float)
    c2 = m2.sum(axis=1).astype(float)

    sum1 = i1.sum(axis=1)
    sum2 = i2.sum(axis=1)
    sumsq1 = (i1 * i1).sum(axis=1)
    sumsq2 = (i2 * i2).sum(axis=1)

    mean1 = np.full(sum1.shape, np.nan)
    mean2 = np.full(sum2.shape, np.nan)
    mask1 = c1 > 0
    mask2 = c2 > 0
    mean1[mask1] = sum1[mask1] / c1[mask1]
    mean2[mask2] = sum2[mask2] / c2[mask2]

    var1 = np.full(sum1.shape, np.nan)
    var2 = np.full(sum1.shape, np.nan)
    mask_var1 = c1 > 1
    mask_var2 = c2 > 1
    var1[mask_var1] = (sumsq1[mask_var1] - c1[mask_var1] * mean1[mask_var1] ** 2) / (c1[mask_var1] - 1)
    var2[mask_var2] = (sumsq2[mask_var2] - c2[mask_var2] * mean2[mask_var2] ** 2) / (c2[mask_var2] - 1)

    fc = mean2 - mean1
    s = np.sqrt((var1 / c1) + (var2 / c2))
    eff_dof = c1 + c2 - 2
    return fc, s, eff_dof


def _ensure_rpy2_conversion_context():
    """Ensure rpy2 conversion rules exist in the current thread or context.

    Dash callbacks run in worker threads where rpy2 contextvars are not
    automatically propagated from the main thread. This function installs a
    default converter that includes numpy2ri if none is active.
    """
    try:
        ro.conversion.get_conversion()
    except Exception:
        ro.conversion.set_conversion(default_converter + numpy2ri.converter)


def _run_siggenes(
    data_matrix,
    labels,
    fdr=0.05,
    s0=0.1,
    nperms=200,
):
    """Run the Bioconductor ``siggenes`` SAM on a log2 expression matrix.

    Performs a two-class unpaired SAM analysis. The function is thread-safe
    via a module-level lock.

    Args:
        data_matrix: 2-D array of shape (n_genes, n_samples) containing log2
            expression values. NaN encodes missing observations.
        labels: 1-D array of ints where 0 denotes group 1 (control) and 1
            denotes group 2 (treatment).
        fdr: Target FDR for choosing delta via ``findDelta``.
        s0: Fudge factor passed as the ``s0`` argument to ``d.stat`` inside
            ``sam``.
        nperms: Number of permutations (the ``B`` argument of ``sam``).

    Returns:
        A dict with keys:
            sig_ids: 0-based integer array of significant gene indices.
            fc: 1-D float array of length n_genes with log2 fold-changes
                (group2 minus group1).
            delta: The chosen delta threshold.
    """
    n_genes, n_samples = data_matrix.shape
    assert len(labels) == n_samples

    with _R_CALL_LOCK:
        _ensure_rpy2_conversion_context()
        with localconverter(default_converter + numpy2ri.converter):
            ro.globalenv["py_x"]      = data_matrix
            ro.globalenv["py_cl"]     = labels.astype(float)
            ro.globalenv["py_fdr"]    = float(fdr)
            ro.globalenv["py_s0"]     = float(s0)
            ro.globalenv["py_nperms"] = int(nperms)

            ro.r("""
            library(siggenes)

            # siggenes: cl uses 0 (group1/control) and 1 (group2/treatment)
            cl_vec <- as.integer(py_cl)

            # Run SAM; s0 is passed through ... to d.stat as the fudge factor
            capture.output(
                sam_out <- sam(py_x, cl_vec, B = py_nperms, rand = 42L,
                               s0 = py_s0),
                file = NULL
            )

            # Find delta for target FDR
            delta_result <- tryCatch(
                findDelta(sam_out, fdr = py_fdr),
                error = function(e) NULL
            )

            if (is.null(delta_result)) {
                r_delta <- max(abs(sam_out@d))
            } else if (is.matrix(delta_result)) {
                # columns: [delta, n_sig_genes, fdr]
                # pick first row where FDR <= target; fall back to min-FDR row
                ok <- which(delta_result[, 3] <= py_fdr)
                if (length(ok) > 0) {
                    r_delta <- delta_result[ok[1], 1]
                } else {
                    r_delta <- delta_result[which.min(delta_result[, 3]), 1]
                }
            } else {
                r_delta <- delta_result[1]
            }

            # Significant gene row indices (1-based)
            sam_sum   <- summary(sam_out, r_delta)
            r_sig_ids <- as.integer(sam_sum@row.sig.genes)

            # Fold-changes for all genes (group2 - group1 in log2 space)
            r_fc <- as.numeric(sam_out@fold)
            """)

            r_sig_ids_r = ro.r["r_sig_ids"]
            r_fc_r      = ro.r["r_fc"]
            r_delta_r   = ro.r["r_delta"]

            sig_ids_1based = np.array(r_sig_ids_r, dtype=int)
            fc_all         = np.array(r_fc_r, dtype=float)
            delta          = float(r_delta_r[0])

    # convert to 0-based indices
    sig_ids = sig_ids_1based - 1

    return {
        "sig_ids": sig_ids,
        "fc":      fc_all,
        "delta":   delta,
    }


def sam_siggenes(intensities1, intensities2, min_samples=3,
                 target_fdr=0.05, s0=0.1,
                 nperms=200,
                 do_log_transform=True):
    """Run SAM via Bioconductor's ``siggenes`` package.

    Matches the interface of ``sam_r`` and ``do_sam``. Rows with fewer than
    ``min_samples`` non-zero values in either group are excluded. The plotted
    volcano threshold is calibrated from the minimum SAM statistic observed
    among the significant genes rather than the raw ``siggenes`` delta, because
    the two statistics may differ due to internal imputation differences.

    Args:
        intensities1: 2-D array of shape (n_genes, n_samples) for group 1.
            Zeros and NaNs are treated as missing observations.
        intensities2: 2-D array of shape (n_genes, n_samples) for group 2.
            Zeros and NaNs are treated as missing observations.
        min_samples: Minimum number of non-zero observations required per
            group for a gene row to be included.
        target_fdr: FDR threshold passed to ``findDelta``.
        s0: Fudge factor passed to ``d.stat``. Defaults to 0.1.
        nperms: Number of permutations (``B`` argument in ``sam``).
        do_log_transform: If True, apply log2 to all non-zero values before
            passing data to R.

    Returns:
        A dict with keys:
            sig_ids: 0-based integer array of significant gene indices in the
                full gene space.
            fc: 1-D float array of length n_genes with log2 fold-changes; NaN
                for genes that were filtered out.
            p: 1-D float array of length n_genes with per-gene p-values; NaN
                for filtered genes.
            fc_curve: Float array of fold-change values for the volcano
                significance boundary curve.
            p_curve: Float array of p-values for the volcano significance
                boundary curve (paired with fc_curve).
            delta: The delta threshold chosen by ``siggenes``.
            d_threshold: The calibrated SAM-statistic threshold used for
                volcano curve generation.
    """
    v1 = np.nan_to_num(np.asarray(intensities1, dtype=float), nan=0.0)
    v2 = np.nan_to_num(np.asarray(intensities2, dtype=float), nan=0.0)
    n_genes = v1.shape[0]

    nz1 = np.count_nonzero(v1, axis=1)
    nz2 = np.count_nonzero(v2, axis=1)
    valid_rows = np.where((nz1 >= min_samples) & (nz2 >= min_samples))[0]

    fc_full = np.full(n_genes, np.nan)

    if len(valid_rows) == 0:
        return {
            "sig_ids":    np.array([], dtype=int),
            "fc":         fc_full,
            "p":          np.full(n_genes, np.nan),
            "fc_curve":   np.array([], dtype=float),
            "p_curve":    np.array([], dtype=float),
            "delta":      np.nan,
            "d_threshold": np.nan,
        }

    v1v = v1[valid_rows].copy()
    v2v = v2[valid_rows].copy()

    if do_log_transform:
        nz = v1v > 0
        v1v[nz] = np.log2(v1v[nz])
        nz = v2v > 0
        v2v[nz] = np.log2(v2v[nz])

    fc_local, s_local, eff_dof_local = _compute_fc_s(v1v, v2v)

    # replace zeros (missing) with NaN for R
    v1v[v1v == 0] = np.nan
    v2v[v2v == 0] = np.nan

    data_matrix = np.concatenate([v1v, v2v], axis=1)
    n1, n2 = v1v.shape[1], v2v.shape[1]
    # siggenes uses 0/1 labels (vs samr's 1/2)
    labels = np.array([0] * n1 + [1] * n2, dtype=float)

    result = _run_siggenes(
        data_matrix,
        labels,
        fdr=target_fdr,
        s0=s0,
        nperms=nperms,
    )

    delta = result["delta"]

    # siggenes delta is not on exactly the same scale as our downstream
    # volcano plotting statistic (fc/(s+s0)) when preprocessing/statistics differ
    # (e.g. siggenes mean-imputes missing values). Calibrate the plotted
    # threshold from the observed significant set in this plotting scale.
    d_local = np.abs(fc_local / (s_local + s0))
    local_sig = result["sig_ids"]
    sig_mask = np.zeros(len(d_local), dtype=bool)
    sig_mask[local_sig[local_sig < len(d_local)]] = True
    valid_d = sig_mask & np.isfinite(d_local) & (d_local > 0)
    if np.any(valid_d):
        d_threshold = float(np.min(d_local[valid_d]))
    else:
        d_threshold = float(delta)

    p_local, fc_curve, p_curve = sam_volcano_plot_data(
        eff_dof_local, fc_local, s_local, s0, d_threshold
    )

    valid_sig = valid_rows[local_sig[local_sig < len(valid_rows)]]
    fc_full[valid_rows] = fc_local
    p_full = np.full(n_genes, np.nan)
    p_full[valid_rows] = p_local

    return {
        "sig_ids":     valid_sig,
        "fc":          fc_full,
        "p":           p_full,
        "fc_curve":    fc_curve,
        "p_curve":     p_curve,
        "delta":       delta,
        "d_threshold": d_threshold,
    }
