"""Data object for comparing control and treatment LFQ data across a fraction.

Encapsulates the per-fraction LFQ matrices for two experimental groups and
exposes methods to run statistical analysis (limma) and retrieve the resulting
significant proteins.
"""

import numpy as np
from numpy.typing import NDArray

from analysis import limma_in_r, sam_in_r


class CompareData():
    """Holds control and treatment LFQ data for one fraction and computes differential proteins.

    Attributes:
        control_lfq: 2-D array of LFQ intensities for the control group.
        control_lfq_order: Replicate labels for the control group in "bio:techn" syntax.
        treatment_lfq: 2-D array of LFQ intensities for the treatment group.
        treatment_lfq_order: Replicate labels for the treatment group in "bio:techn" syntax.
        fc_values: Fold-change values computed after statistical testing.
        p_values: Adjusted p-values computed after statistical testing.
        sig_ids: Array of row indices that were called significant.
        sig_flags: Boolean mask over all proteins; True where the protein is significant.
        sig_proteines: List of significant protein identifiers.
        fc_curve: Optional fold-change curve output from the statistical method.
        p_curve: Optional p-value curve output from the statistical method.
    """

    def __init__(self, fraction_name: str, control_lfq, treatment_lfq):
        """Initialises the comparison object with raw LFQ data for both groups.

        Args:
            fraction_name: Name label of the cellular fraction being analysed.
            control_lfq: Dict containing 'repeats_data' (LFQ matrix) and
                'repeats_order' (list of replicate labels) for the control group.
            treatment_lfq: Dict containing 'repeats_data' (LFQ matrix) and
                'repeats_order' (list of replicate labels) for the treatment group.
        """
        self.control_lfq: NDArray[np.float64] = np.array(control_lfq['repeats_data'])
        self.control_lfq_order: list[str] = control_lfq['repeats_order']
        self.treatment_lfq: NDArray[np.float64] = np.array(treatment_lfq['repeats_data'])
        self.treatment_lfq_order: list[str] = treatment_lfq['repeats_order']
        self.fc_values: NDArray[np.float64]
        self.p_values: NDArray[np.float64]
        self.sig_ids = NDArray[np.int64]
        self.sig_flags: NDArray[np.bool] = np.zeros(self.control_lfq.shape[0], dtype=bool)
        self.sig_proteines: list[str]
        self.fc_curve: NDArray[np.float64] = None
        self.p_curve: NDArray[np.float64] = None

    def calc_significant_proteines(self, proteome_proteins):
        """Runs limma-based differential analysis and stores significant protein results.

        Uses limma (executed in R) to test for differential abundance between the
        control and treatment LFQ matrices.  Significance is called at FDR 0.05.
        Results are written to the instance attributes fc_values, p_values,
        sig_ids, sig_flags, and sig_proteines.

        Args:
            proteome_proteins: Sequence of protein identifiers aligned row-wise
                with the LFQ matrices, used to map significant row indices back
                to protein names.
        """
        # get the significant proteines for given fraction
        FDR = 0.05
        min_samples=5
        min_samples_other=2

        has_techn_replicates = self.__check_for_techn_replicates(self.control_lfq_order)
        # if has_techn_replicates:
        #     min_samples *= 2

        # do_log_transform=True
        # result = sam_in_r.sam_siggenes(self.control_lfq, self.treatment_lfq,
        #                                min_samples=min_samples,
        #                                target_fdr=FDR,
        #                                s0=0.1,
        #                                nperms=250,
        #                                do_log_transform=do_log_transform)
        # self.fc_curve = result["fc_curve"]
        # self.p_curve = result["p_curve"]

        result = limma_in_r.do_limma_r(
           self.control_lfq,
           self.treatment_lfq,
           min_samples_needed=min_samples,
           min_samples_other_needed=min_samples_other,
           FDR=FDR,
           replicate_order_per_group=self.control_lfq_order,
        )

        self.fc_values = result['fc']
        self.p_values = result['p']

        self.sig_ids = result["sig_ids"]
        self.sig_flags[self.sig_ids] = True

        self.sig_proteines = [proteome_proteins[i] for i in self.sig_ids]

    def __check_for_techn_replicates(self, order):
        """Checks whether the replicate order list contains technical replicates.

        Each entry in order follows the "bio:techn" syntax.  A technical
        replicate number greater than 1 indicates that technical replicates
        are present.

        Args:
            order: List of replicate labels in "bio:techn" format.

        Returns:
            True if at least one entry has a technical replicate number
            greater than 1, False otherwise.
        """
        has_techn_replicates = False
        for entry in order:
            # extract the technical replicate number from the syntax "bio:techn".
            # if more than 1, we have technical replicates present
            tech_rep = int(entry.split(':')[1])
            if tech_rep > 1:
                has_techn_replicates = True
                print("This dataset has technical replicates!")
                break
        return has_techn_replicates

    def __avg_techn_replicates(self, data_dict):
        """Averages technical replicates within each biological replicate.

        When technical replicates are detected, columns belonging to the same
        biological replicate are collapsed by computing the mean of positive
        (non-zero) values only. If no technical replicates are present the
        raw data array is returned unchanged. This is needed for significance 
        algorithms that can' take techn. replicates into account (e.g. SAM) 

        Args:
            data_dict: Dict with 'repeats_order' (list of "bio:techn" labels)
                and 'repeats_data' (2-D LFQ matrix whose columns match the
                order list).

        Returns:
            2-D array where each column corresponds to one biological
            replicate.  Technical replicates have been averaged, using only
            positive values in the mean calculation.
        """
        order = data_dict['repeats_order']
        data = np.array(data_dict['repeats_data'])

        print(f'The order of replicates is (bio:techn): {order}')
        # check for special case: technical replicates present?
        has_techn_replicates = self.__check_for_techn_replicates(order)

        if has_techn_replicates:
            techn_rep_indices_dict = {}
            for i, entry in enumerate(order):
                rep_numbers = entry.split(':')
                bio_rep = rep_numbers[0]
                # store the data array indices (originally the columns of the df)
                # in a dict with the biological rep number as key
                if bio_rep not in techn_rep_indices_dict:
                    techn_rep_indices_dict[bio_rep] = [i]
                else:
                    techn_rep_indices_dict[bio_rep].append(i)
            # now extract the data:
            avg_columns = []
            for bio_rep_number, techn_rep_indices in techn_rep_indices_dict.items():
                # get a sub-array with the columns of the technical replicates for the biological replicate
                sub_data = data[:, techn_rep_indices]
                # Compute masks and sums for the average
                positive_mask = sub_data > 0
                count_positive = positive_mask.sum(axis=1)
                sum_positive = (sub_data * positive_mask).sum(axis=1) # multiplying the mask elementwise here might not be needed, as the values typically are 0 where masked away.
                # Compute mean only over positive values
                with np.errstate(divide='ignore', invalid='ignore'):
                    avg = np.divide(sum_positive, count_positive, out=np.zeros_like(sum_positive, dtype=float), where=count_positive > 0).astype(int)
                    avg_columns.append(avg)

            avg_data = np.column_stack(avg_columns)
            return avg_data

        else:
            return data
