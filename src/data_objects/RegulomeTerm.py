"""Defines the RegulomeTerm data class representing a single functional enrichment term."""

import statistics
import math
import numpy as np

class RegulomeTerm:
    """Represents a single term from a functional enrichment analysis (e.g. DAVID).

    Stores the term metadata, associated significant proteins and genes, and
    fold-change statistics for cytoplasmic (CYT) and nuclear extraction (NE) fractions.
    """

    def __init__(self, category, code, name):
        """Initialises a RegulomeTerm with identity fields and empty data containers.

        Args:
            category: The category or database source of the term (e.g. GOTERM_BP).
            code: The unique identifier code for the term.
            name: The human-readable name of the term.
        """
        # public members:
        self.category = category
        self.code = code
        self.name = name
        self.sig_row_ids = []
        self.sig_proteins = []
        self.sig_genes = []
        self.cyt_sig_fc_values = []
        self.ne_sig_fc_values = []
        self.cyt_avg_fc = 0.0
        self.ne_avg_fc = 0.0
        self.cyt_sum_fc = 0.0
        self.ne_sum_fc = 0.0
        # private members:
        self.__sig_cyt_proteins = []
        self.__sig_ne_proteins = []
        self.__combined_sig_proteins_set = set()


    def set_sig_cyt_proteins(self, new_value):
        """Sets the list of significant cytoplasmic proteins for this term.

        Updates the combined set of unique significant proteins across both fractions.

        Args:
            new_value: List of significant cytoplasmic protein identifiers.
        """
        self.__sig_cyt_proteins = new_value
        # update/set the list of unique significant proteins without duplicates:
        # set(list_a) | set(list_b) does a "set union" operation giving back a set of all unique entries in both lists.
        self.__combined_sig_proteins_set = set(self.__sig_cyt_proteins) | set(self.__sig_ne_proteins)

    def set_sig_ne_proteins(self, new_value):
        """Sets the list of significant nuclear extraction proteins for this term.

        Updates the combined set of unique significant proteins across both fractions.

        Args:
            new_value: List of significant nuclear extraction protein identifiers.
        """
        self.__sig_ne_proteins = new_value
        # update/set the list of unique significant proteins without duplicates:
        self.__combined_sig_proteins_set = set(self.__sig_cyt_proteins) | set(self.__sig_ne_proteins)


    def set_term_data(self, proteome_proteins, proteome_genes, proteome_cyt_fc_values, proteome_ne_fc_values):
        """Populates term data by extracting rows matching significant proteins from proteome lists.

        Identifies the indices of significant proteins within the full proteome list, then
        uses those indices to extract corresponding genes and fold-change values. Computes
        sum and mean fold-change for both CYT and NE fractions.

        Args:
            proteome_proteins: Ordered list of all protein identifiers in the proteome.
            proteome_genes: Ordered list of gene names corresponding to proteome_proteins.
            proteome_cyt_fc_values: Ordered list of cytoplasmic fold-change values.
            proteome_ne_fc_values: Ordered list of nuclear extraction fold-change values.
        """
        # get indices of all significant proteins:
        self.sig_row_ids = [i for i, prot_name in enumerate(proteome_proteins) if prot_name in self.__combined_sig_proteins_set]

        # get an index-ordered list of all significant proteins:
        self.sig_proteins = [proteome_proteins[i] for i in self.sig_row_ids]
        # get an index-ordered list of all genes corresponding to the proteins:
        self.sig_genes = [proteome_genes[i] for i in self.sig_row_ids]
        # CYT calculations:
        # extract CYT fold-change values by index:
        self.cyt_sig_fc_values = [proteome_cyt_fc_values[i] for i in self.sig_row_ids]
        # calc CYT mean fold-change:
        self.cyt_sum_fc, self.cyt_avg_fc = self._calc_fc_sum_and_mean(self.cyt_sig_fc_values)

        # NE calculations:
        # extract NE fold-change values by index:
        self.ne_sig_fc_values = [proteome_ne_fc_values[i] for i in self.sig_row_ids]
        # calc NE mean fold-change:
        self.ne_sum_fc, self.ne_avg_fc = self._calc_fc_sum_and_mean(self.ne_sig_fc_values)

    def _calc_fc_sum_and_mean(self, sig_fc_values: list):
        """Calculates the sum and mean of fold-change values, ignoring NaN entries.

        Args:
            sig_fc_values: List of fold-change values, possibly containing NaN.

        Returns:
            A tuple of (sum, mean) computed over non-NaN values. Both are 0.0 if
            the filtered list is empty.
        """
        # calc mean fold-change:
        # 1. remove nan entries:
        nan_filtered_list = [x for x in sig_fc_values if not math.isnan(x)]
        sum = 0.0
        avg = 0.0
        # 2. calc sum and mean fold-change:
        if len(nan_filtered_list) > 0:
            sum = np.sum(nan_filtered_list)
            avg = statistics.mean(nan_filtered_list)

        return sum, avg


