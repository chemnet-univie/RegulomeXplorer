"""Differential expression analysis using the limma R package via rpy2.

This module provides functions to run limma eBayes on paired groups of
intensity matrices, handling log transformation, missing-value filtering,
and optional blocking for technical replicates. Results are returned as
NumPy arrays compatible with the rest of the analysis pipeline.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import threading
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri
from rpy2.robjects.conversion import localconverter
from rpy2.robjects import default_converter


_R_CALL_LOCK = threading.Lock()


def _ensure_rpy2_conversion_context() -> None:
	"""Ensure rpy2 conversion rules exist in the current context/thread.

	Dash callbacks may run in worker threads where rpy2 contextvars do not
	automatically carry over from the main thread.
	"""
	try:
		ro.conversion.get_conversion()
	except Exception:
		ro.conversion.set_conversion(default_converter + pandas2ri.converter)


def _build_block_labels_for_two_groups(
	n_samples_group1: int,
	n_samples_group2: int,
	replicate_order_per_group: list[str] | None,
) -> list[str] | None:
	"""Build limma block labels for technical replicates inside biological replicates.

	Args:
		n_samples_group1: Number of samples in group 1 (control).
		n_samples_group2: Number of samples in group 2 (treatment).
		replicate_order_per_group: Labels following the 'bio:tech' format (e.g.
			['1:1', '1:2', '2:1', '2:2']) for one group. Pass None to skip
			blocking.

	Returns:
		A flat list of block labels for all samples (group1 + group2), or None
		if replicate_order_per_group is None.

	Raises:
		ValueError: If replicate_order_per_group is shorter than the sample
			count of either group, or if any label does not follow the
			'bio:tech' format.
	"""
	if replicate_order_per_group is None:
		return None

	if len(replicate_order_per_group) < n_samples_group1 or len(replicate_order_per_group) < n_samples_group2:
		raise ValueError(
			"replicate_order_per_group length must match sample count in each group. "
			f"Got len={len(replicate_order_per_group)}, n1={n_samples_group1}, n2={n_samples_group2}."
		)

	def _bio_id(label: str) -> str:
		"""Extract the biological replicate ID from a 'bio:tech' label.

		Args:
			label: Replicate label in 'bio:tech' format (e.g. '1:2').

		Returns:
			The biological replicate part of the label as a string.

		Raises:
			ValueError: If the label does not contain a colon separator.
		"""
		parts = str(label).split(":")
		if len(parts) < 2:
			raise ValueError(
				"replicate_order_per_group labels must follow 'bio:tech' format, "
				f"for example '1:1'. Invalid label: {label}"
			)
		return parts[0].strip()

	bio_ids = [_bio_id(x) for x in replicate_order_per_group]
	blocks_group1 = [f"control_bio_{bio}" for bio in bio_ids][:n_samples_group1]
	blocks_group2 = [f"treatment_bio_{bio}" for bio in bio_ids][:n_samples_group2]
	return blocks_group1 + blocks_group2


def _run_limma_r(expr_df: pd.DataFrame, groups: list[str], fdr: float = 0.05, block_labels: list[str] | None = None) -> pd.DataFrame:
	"""Run limma in R via rpy2 on a log2 expression matrix.

	Args:
		expr_df: DataFrame with rows as genes and columns as samples, values
			on log2 scale.
		groups: Group labels whose length matches the number of columns in
			expr_df. Exactly two distinct group values are required.
		fdr: Adjusted p-value threshold used during result filtering in Python.
		block_labels: Optional block labels for limma duplicateCorrelation.
			Length must match len(groups).

	Returns:
		DataFrame indexed by gene row index with columns including logFC,
		P.Value, adj.P.Val and other columns produced by limma topTable.

	Raises:
		ValueError: If sample count and group labels are mismatched, if the
			number of distinct groups is not exactly two, or if block_labels
			length is inconsistent with the number of samples.
		RuntimeError: If the limma R call returns an unexpected result type.
	"""

	if expr_df.shape[1] != len(groups):
		raise ValueError(
			f"Number of samples ({expr_df.shape[1]}) does not match number of group labels ({len(groups)})."
		)

	# Keep deterministic factor ordering so coef=2 is treatment-control.
	group_levels = sorted(set(groups))
	if len(group_levels) != 2:
		raise ValueError(f"Exactly two groups are required, got {group_levels}.")
	if block_labels is not None and len(block_labels) != len(groups):
		raise ValueError(
			f"block_labels length ({len(block_labels)}) must match number of samples ({len(groups)})."
		)

	# Embedded R is not thread-safe; serialize calls across callback threads.
	with _R_CALL_LOCK:
		_ensure_rpy2_conversion_context()
		with localconverter(default_converter + pandas2ri.converter):
			ro.globalenv["expr"] = expr_df
			ro.globalenv["group"] = ro.FactorVector(groups, levels=ro.StrVector(group_levels))
			ro.globalenv["target_fdr"] = ro.FloatVector([fdr])[0]
			if block_labels is not None:
				ro.globalenv["block"] = ro.FactorVector(block_labels)

			ro.r(
				"""
				if (!requireNamespace("limma", quietly = TRUE)) {
					stop("Bioconductor package 'limma' is not installed in this R environment.")
				}

				expr <- as.matrix(expr)
				design <- model.matrix(~ group)

				if (exists("block")) {
					dupcor <- tryCatch(
						limma::duplicateCorrelation(expr, design, block = block),
						error = function(e) NULL
					)
					if (is.null(dupcor) || is.na(dupcor$consensus)) {
						fit <- limma::lmFit(expr, design)
					} else {
						fit <- limma::lmFit(expr, design, block = block, correlation = dupcor$consensus)
					}
				} else {
					fit <- limma::lmFit(expr, design)
				}

				fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
				results <- limma::topTable(fit, coef = 2, number = Inf, adjust.method = "BH")
				"""
			)

			res_df = ro.conversion.rpy2py(ro.r["results"])

	# topTable returns only modeled rows. Preserve row indices for later remapping.
	if not isinstance(res_df, pd.DataFrame):
		raise RuntimeError("Unexpected limma result type; expected a pandas DataFrame.")

	return res_df


def limma_ebayes_r(
	intensities1,
	intensities2,
	min_samples_needed: int = 5,
	min_samples_other_needed: int = 2,
	FDR: float = 0.05,
	replicate_order_per_group: list[str] | None = None,
):
	"""Run limma eBayes differential expression via R on two intensity groups.

	Input arrays are expected on log2 scale. Zero values are treated as
	missing (NaN). Rows are filtered to those with sufficient non-missing
	observations in each group before passing to limma.

	Args:
		intensities1: 2D array of shape (genes, samples) for group 1
			(control), on log2 scale. Zeros are interpreted as missing.
		intensities2: 2D array of shape (genes, samples) for group 2
			(treatment), on log2 scale. Zeros are interpreted as missing.
		min_samples_needed: Minimum number of observed (non-zero) values
			required in the primary group for a row to be included.
		min_samples_other_needed: Minimum number of observed values required
			in the other group for a row to be included.
		FDR: BH-adjusted p-value threshold for calling significant genes.
		replicate_order_per_group: Optional list of 'bio:tech' labels (e.g.
			['1:1', '1:2']) specifying the biological replicate structure
			within each group, used to build limma block labels.

	Returns:
		A dict with keys:
			fc: 1D array of log2 fold changes (length = n_genes; NaN for
				filtered rows).
			p: 1D array of raw p-values (NaN for filtered rows).
			adj_p: 1D array of BH-adjusted p-values (NaN for filtered rows).
			sig_ids: 1D integer array of row indices where adj_p < FDR.

	Raises:
		ValueError: If intensities1 or intensities2 are not 2D, or if they
			have different numbers of rows.
	"""
	g1 = np.asarray(intensities1, dtype=float)
	g2 = np.asarray(intensities2, dtype=float)

	if g1.ndim != 2 or g2.ndim != 2:
		raise ValueError("intensities1 and intensities2 must be 2D arrays (genes x samples).")
	if g1.shape[0] != g2.shape[0]:
		raise ValueError("intensities1 and intensities2 must have the same number of rows (genes).")

	n_genes = g1.shape[0]

	# zeros -> NaN to align with existing analysis modules
	g1_nan = np.where(g1 == 0, np.nan, g1)
	g2_nan = np.where(g2 == 0, np.nan, g2)

	# Filter rows that have enough observed samples in each group
	count1 = np.sum(~np.isnan(g1_nan), axis=1)
	count2 = np.sum(~np.isnan(g2_nan), axis=1)
	valid_rows = np.where(((count1 >= min_samples_needed) & (count2 >= min_samples_other_needed)) \
					   | ((count2 >= min_samples_needed) & (count1 >= min_samples_other_needed)))[0]

	fc_full = np.full(n_genes, np.nan)
	p_full = np.full(n_genes, np.nan)
	p_adj_full = np.full(n_genes, np.nan)

	if len(valid_rows) == 0:
		return {
			"fc": fc_full,
			"p": p_full,
			"adj_p": p_adj_full,
			"sig_ids": np.array([], dtype=np.int64),
		}

	g1_valid = g1_nan[valid_rows]
	g2_valid = g2_nan[valid_rows]
	expr = np.concatenate([g1_valid, g2_valid], axis=1)
	expr_df = pd.DataFrame(expr)

	groups = ["control"] * g1.shape[1] + ["treatment"] * g2.shape[1]
	block_labels = _build_block_labels_for_two_groups(
		n_samples_group1=g1.shape[1],
		n_samples_group2=g2.shape[1],
		replicate_order_per_group=replicate_order_per_group,
	)
	res_df = _run_limma_r(expr_df=expr_df, groups=groups, fdr=FDR, block_labels=block_labels)

	# row names from topTable carry original row ids from expr_df
	try:
		row_ids = res_df.index.astype(int).to_numpy()
	except Exception:
		# fallback to positional indices if conversion fails
		row_ids = np.arange(len(res_df), dtype=int)

	fc_full[valid_rows[row_ids]] = res_df["logFC"].to_numpy(dtype=float)
	p_full[valid_rows[row_ids]] = res_df["P.Value"].to_numpy(dtype=float)
	p_adj_full[valid_rows[row_ids]] = res_df["adj.P.Val"].to_numpy(dtype=float)

	sig_ids = np.where(p_adj_full < FDR)[0]

	return {
		"fc": fc_full,
		"p": p_full,
		"adj_p": p_adj_full,
		"sig_ids": sig_ids,
	}


def do_limma_r(
	values1,
	values2,
	min_samples_needed: int = 5,
	min_samples_other_needed: int = 2,
	FDR: float = 0.05,
	do_log_transform: bool = True,
	replicate_order_per_group: list[str] | None = None,
):
	"""Convenience wrapper for limma_ebayes_r matching the style of do_sam.

	Optionally applies log2(x + 1) transformation before calling
	limma_ebayes_r. All other arguments are passed through unchanged.

	Args:
		values1: 2D array of shape (genes, samples) for group 1 (control),
			in linear scale by default.
		values2: 2D array of shape (genes, samples) for group 2 (treatment),
			in linear scale by default.
		min_samples_needed: Minimum number of non-zero values required in the
			primary group for a row to be included in the analysis.
		min_samples_other_needed: Minimum number of non-zero values required
			in the other group for a row to be included.
		FDR: BH-adjusted p-value threshold for significance.
		do_log_transform: If True, apply log2(values + 1) before running
			limma. Set to False if input is already on log2 scale.
		replicate_order_per_group: Optional 'bio:tech' labels describing the
			biological replicate structure within each group.

	Returns:
		A dict with keys fc, p, adj_p, and sig_ids as returned by
		limma_ebayes_r.
	"""
	v1 = np.asarray(values1, dtype=float)
	v2 = np.asarray(values2, dtype=float)

	if do_log_transform:
		v1 = np.log2(v1 + 1)
		v2 = np.log2(v2 + 1)

	return limma_ebayes_r(
		v1,
		v2,
		min_samples_needed=min_samples_needed,
		min_samples_other_needed=min_samples_other_needed,
		FDR=FDR,
		replicate_order_per_group=replicate_order_per_group,
	)


if __name__ == "__main__":
	# lightweight testcase similar to limma.py
	np.random.seed(42)

	genes = 1000
	g1 = np.random.normal(0, 1, (genes, 4))
	g2 = np.random.normal(0, 1, (genes, 4))
	g2[:80] += 2.5

	g1[g1 < -1.7] = 0
	g2[g2 < -1.7] = 0
	fdr = 0.05

	res = limma_ebayes_r(g1, g2, min_samples_needed=2, FDR=fdr)
	sig = res["sig_ids"]
	print(f"Significant genes (FDR<0.05): {len(sig)}")

	# basic volcano plot
	plt.figure(figsize=(8,6))
	plt.scatter(res["fc"], -np.log10(res["adj_p"]), color='gray', alpha=0.5, label='non-significant')

	# highlight significant genes
	plt.scatter(res["fc"][sig], -np.log10(res["adj_p"][sig]), color='red', alpha=0.8, label='significant')

	# optional: add fold-change cutoff lines
	#plt.axvline(fc_cutoff, color='blue', linestyle='--', linewidth=1)
	#plt.axvline(-fc_cutoff, color='blue', linestyle='--', linewidth=1)

	# optional: add FDR significance line
	# For p-value: p = FDR threshold; -log10(p)
	plt.axhline(-np.log10(fdr), color='green', linestyle='--', linewidth=1)

	plt.xlabel("log2 Fold Change")
	plt.ylabel("-log10 p-value")
	plt.title("Volcano Plot (limma)")
	plt.legend()
	plt.tight_layout()
	plt.show()
