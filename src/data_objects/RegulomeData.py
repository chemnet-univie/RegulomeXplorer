"""Container for regulome analysis data combining cytoplasmic and nuclear extraction fractions."""

import numpy as np

from data_objects.RegulomeTerm import RegulomeTerm
from data_objects.CompareData import CompareData


class RegulomeData():
    """Holds proteomics comparison data for two fractions and derived regulome results.

    Combines cytoplasmic (cyt) and nuclear extraction (ne) fraction data for a single
    dataset, computes significant proteins across both fractions, and builds regulome
    term collections from DAVID enrichment results.
    """

    def __init__(self, dataset_name, proteome_proteins, proteome_genes, control_name, control_cyt_lfq, control_ne_lfq, treatment_name, treatment_cyt_lfq, treatment_ne_lfq):
        """Initializes RegulomeData with proteome reference lists and LFQ intensities for both fractions.

        Args:
            dataset_name: Name identifier for this dataset.
            proteome_proteins: List of protein IDs representing the full proteome reference.
            proteome_genes: List of gene IDs corresponding to proteome_proteins.
            control_name: Label for the control condition.
            control_cyt_lfq: LFQ intensity values for the control cytoplasmic fraction.
            control_ne_lfq: LFQ intensity values for the control nuclear extraction fraction.
            treatment_name: Label for the treatment condition.
            treatment_cyt_lfq: LFQ intensity values for the treatment cytoplasmic fraction.
            treatment_ne_lfq: LFQ intensity values for the treatment nuclear extraction fraction.
        """
        # define member variables:
        self.name: str = dataset_name
        self.proteome_proteins: list[str] = proteome_proteins
        self.proteome_genes: list[str] = proteome_genes
        self.control_name = control_name
        self.treatment_name = treatment_name
        self.cyt: CompareData = CompareData('cyt', control_cyt_lfq, treatment_cyt_lfq)
        self.ne: CompareData = CompareData('ne', control_ne_lfq, treatment_ne_lfq)
        # A list of all significant proteins in both fractions (cyt+ne)
        self.sig_proteines = {}
        # A dict which holds the list of terms (value) for each category (key)
        self.regulomes_datasets: dict[str, dict[str, RegulomeTerm]] = {}

    def calc_significant_proteines(self):
        """Calculates significant proteins across both fractions and merges them into a combined dict.

        Delegates significance calculation to each fraction's CompareData object, then builds
        a unified dict of significant proteins from cyt and ne, avoiding duplicates. Each entry
        stores fold-change values for both fractions along with protein and gene identifiers.
        The result is stored in self.sig_proteines.
        """
        self.cyt.calc_significant_proteines(self.proteome_proteins)
        self.ne.calc_significant_proteines(self.proteome_proteins)
        print(f'control original shape: {self.cyt.control_lfq.shape}')
        print(f'treatment original shape: {self.ne.control_lfq.shape}')

        print(f'cyt usable fc rows: {np.sum(~np.isnan(self.cyt.fc_values))}')
        print(f'cyt significant fc rows: {len(self.cyt.sig_ids)}')

        print(f'ne usable fc rows: {np.sum(~np.isnan(self.ne.fc_values))}')
        print(f'ne significant fc rows: {len(self.ne.sig_ids)}')

        sig_proteines = {}
        for prot, i in zip(self.cyt.sig_proteines, self.cyt.sig_ids):
            if prot not in sig_proteines:
                sig_proteines[prot] = {'fc_cyt': self.cyt.fc_values[i], 'fc_ne': self.ne.fc_values[i], 'prot_id': self.proteome_proteins[i], 'gene_id': self.proteome_genes[i]}
        for prot, i in zip(self.ne.sig_proteines, self.ne.sig_ids):
            if prot not in sig_proteines:
                sig_proteines[prot] = {'fc_cyt': self.cyt.fc_values[i], 'fc_ne': self.ne.fc_values[i], 'prot_id': self.proteome_proteins[i], 'gene_id': self.proteome_genes[i]}

        self.sig_proteines = sig_proteines


    def create_regulome_terms(self, categories, enriched_terms_cyt, enriched_terms_ne):
        """Creates all terms as RegulomeTerm objects for the given categories.

        Iterates over each category (e.g. BP, CC, MF, KEGG), constructs RegulomeTerm
        objects from the DAVID enrichment results for the cyt and ne fractions, merges
        overlapping terms, and attaches fold-change data to each term. Results are stored
        in self.regulomes_datasets.

        Args:
            categories: Dict whose keys are category names (e.g. BP, CC, MF, KEGG) to process.
            enriched_terms_cyt: Response from DAVID's term enrichment analysis for the cyt
                fraction, or a combined query result. Maps category names to lists of term dicts.
            enriched_terms_ne: Response from DAVID's term enrichment analysis for the ne
                fraction, or None when a combined query was used for enriched_terms_cyt.
        """
        regulomes_datasets = {}
        for category in categories:
            terms: dict[str, RegulomeTerm] = {}
            term_count_cyt = 0
            term_count_ne = 0

            if enriched_terms_cyt and category in enriched_terms_cyt:
                cat_terms_cyt = enriched_terms_cyt[category]
                term_count_cyt = len(cat_terms_cyt)
                # add all terms of this category for cyt:
                # always create a new term object here:
                for term_dict in cat_terms_cyt:
                    new_term = RegulomeTerm(category, term_dict['code'], term_dict['name'])
                    new_term.set_sig_cyt_proteins(term_dict['proteins'])
                    terms[new_term.code] = new_term

            if enriched_terms_ne and category in enriched_terms_ne:
                cat_terms_ne = enriched_terms_ne[category]
                term_count_ne = len(cat_terms_ne)
                # add all terms of this category for ne:
                # check if a term object already exists and add the ne proteins there.
                # if not, create a new term object
                for term_dict in cat_terms_ne:
                    if term_dict['code'] not in terms:
                        new_term = RegulomeTerm(category, term_dict['code'], term_dict['name'])
                        new_term.set_sig_ne_proteins(term_dict['proteins'])
                        terms[new_term.code] = new_term
                    else:
                        stored_term = terms[term_dict['code']]
                        stored_term.set_sig_ne_proteins(term_dict['proteins'])

            print(f'Category {category}:')
            print(f'{str(term_count_cyt)} enriched terms found in CYT')
            print(f'{str(term_count_ne)} enriched terms found in NE')
            print(f'{len(terms)} enriched terms in total')
            print('--------')

            for term in terms.values():
                term.set_term_data(self.proteome_proteins, self.proteome_genes, self.cyt.fc_values, self.ne.fc_values)

            regulomes_datasets[category] = terms
        self.regulomes_datasets =  regulomes_datasets
