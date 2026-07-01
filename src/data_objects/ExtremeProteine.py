"""Data object representing a protein with extreme quantitative behavior between conditions."""

import statistics
import numpy as np

class ExtremeProteine():
    """Represents a protein that shows extreme up- or down-regulation between control and treatment.

    Stores raw LFQ values for both conditions and computes log2-transformed averages,
    excluding zero values from the mean calculation.
    """

    def __init__(self, row_id: int, uniprot_id: str, gene_id: str, location, increase: bool, control_lfqs, treatment_lfqs, num_values):
        """Initializes an ExtremeProteine instance and computes log2 LFQ averages.

        Args:
            row_id: Integer identifier for the row in the source data.
            uniprot_id: UniProt accession identifier for the protein.
            gene_id: Gene name or identifier associated with the protein.
            location: Cellular or subcellular location annotation for the protein.
            increase: True if the protein is increased in treatment relative to control,
                False if decreased.
            control_lfqs: Sequence of LFQ intensity values from the control condition.
            treatment_lfqs: Sequence of LFQ intensity values from the treatment condition.
            num_values: Number of valid quantification values used for this protein.
        """
        self.row_id: int = row_id
        self.uniprot_id: str = uniprot_id
        self.gene_id: str = gene_id
        self.location = location
        self.increase: bool = increase
        self.control_lfqs = control_lfqs
        self.treatment_lfqs = treatment_lfqs
        self.num_values = num_values
        # Remove zero values and calculate log2 mean, set None if all are zero
        control_nonzero = [x for x in control_lfqs if x > 0]
        treatment_nonzero = [x for x in treatment_lfqs if x > 0]

        self.control_lfq_avg = (
            round(statistics.mean(np.log2(control_nonzero)), 3) if control_nonzero else None
        )
        self.treatment_lfq_avg = (
            round(statistics.mean(np.log2(treatment_nonzero)), 3) if treatment_nonzero else None
        )
