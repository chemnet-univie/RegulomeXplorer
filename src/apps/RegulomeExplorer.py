"""Provides the RegulomeExplorer class and helper utilities for loading,
processing, and visualising regulome datasets from the database or flat files.
"""

import numpy as np
import plotly.graph_objects as go
from flask_caching import Cache

import os
import pickle
import shutil
from typing import Tuple
import math

from data_objects.ExtremeProteine import ExtremeProteine
from data_objects.RegulomeData import RegulomeData
from data_objects.RegulomeTerm import RegulomeTerm
from david_db.DavidConnector import DavidConnector
from io_utils.MetaloFileReader import MetaloFileReader
from metalo_db.DatabaseManager import DatabaseManager
import ui.plots.volcano_plot as volcano_plot

CAT_DISPL_DICT = {  'GOTERM_BP_DIRECT': 'Biological Processes',
                    'GOTERM_CC_DIRECT': 'Cellular Compartments',
                    'GOTERM_MF_DIRECT': 'Molecular Functions',
                    'KEGG_PATHWAY': 'KEGG Pathways'}

CAT_DISPL_DICT2 = {'GOTERM_BP_DIRECT': 'BP',
                   'GOTERM_CC_DIRECT': 'CC',
                   'GOTERM_MF_DIRECT': 'MF',
                   'KEGG_PATHWAY': 'KEGG'}

OUTPUT_FOLDER = "output"

class RegulomeExplorer():
    """Orchestrates regulome data retrieval, processing, and figure creation.

    Manages a filesystem-backed Flask cache so that expensive database queries
    and DAVID enrichment calls are executed only once per unique
    (scheme, measurement) combination during the lifetime of the server process.
    """

    def __init__(
        self,
        server,
        cache_dir=os.path.join('cache-directory', 'regulome-data-cache'),
        david_cache_dir=os.path.join('cache-directory', 'david-cache')
    ):
        """Initialises the explorer, sets up output and cache directories.

        Args:
            server: Flask server instance used to configure the cache.
            cache_dir: Directory path for the regulome data filesystem cache.
            david_cache_dir: Directory path for the DAVID query result cache.
        """
        os.makedirs(OUTPUT_FOLDER, exist_ok=True)
        self.cache_dir = cache_dir
        self.david_cache_dir = david_cache_dir
        self._reset_cache_directory(self.cache_dir)
        self._reset_cache_directory(self.david_cache_dir)
        self.cache = Cache(server, config={
            'CACHE_TYPE': 'filesystem', #'CACHE_TYPE': 'redis',
            'CACHE_DIR': self.cache_dir,

            # should be equal to maximum number of users on the app at a single time
            # higher numbers will store more data in the filesystem / redis cache
            'CACHE_THRESHOLD': 25
        })
        pass

    @staticmethod
    def _reset_cache_directory(cache_dir):
        """Deletes and recreates a cache directory to remove stale entries.

        Args:
            cache_dir: Path to the cache directory to reset.
        """
        # Ensure no stale filesystem cache entries remain between app launches.
        if os.path.isdir(cache_dir):
            shutil.rmtree(cache_dir)
        os.makedirs(cache_dir, exist_ok=True)

    def get_regulome_data(self, scheme_id, measurement_id) -> RegulomeData:
        """Retrieves and caches a RegulomeData object for the given identifiers.

        Returns None immediately when either identifier is negative. Otherwise
        the result of the database query is serialised with pickle and stored in
        the filesystem cache so subsequent calls with the same arguments skip the
        database round-trip.

        Args:
            scheme_id: Primary key of the treatment scheme to load.
            measurement_id: Primary key of the measurement to load.

        Returns:
            Populated RegulomeData instance, or None if either ID is negative.
        """
        if scheme_id < 0 or measurement_id < 0:
            return None

        @self.cache.memoize()
        def query_and_serialize_data(scheme_id, measurement_id):
            # expensive or user/session-unique data processing step goes here
            dataset: RegulomeData = self.__load_dataset_from_db(scheme_id, measurement_id)
            datastring = pickle.dumps(dataset)
            return datastring

        return pickle.loads(query_and_serialize_data(scheme_id, measurement_id))

    def create_volcanos_fig(self, dataset, query_cyt: str = None, query_ne: str = None):
        """Delegates volcano plot creation to the volcano_plot module.

        Args:
            dataset: RegulomeData instance containing the processed measurements.
            query_cyt: Optional search string used to highlight proteins in the
                CYT volcano plot.
            query_ne: Optional search string used to highlight proteins in the
                NE volcano plot.

        Returns:
            Plotly Figure object containing the volcano plots.
        """
        return volcano_plot.plot_regulome_volcanos(dataset, query_cyt, query_ne)

    def create_proteines_fig(self, dataset: RegulomeData, term: RegulomeTerm = None):
        """Creates a scatter plot of significant proteins in CYT/NE fold-change space.

        Proteins belonging to the selected regulome term are rendered as a
        separate, distinctly coloured trace. When no term is provided all
        proteins are plotted in a single trace.

        Args:
            dataset: RegulomeData instance with significant protein data.
            term: Optional RegulomeTerm whose member proteins are highlighted.

        Returns:
            Plotly Figure object, or None if dataset is None.
        """
        if dataset is None:
            return None

        title = 'Significant proteines'
        term_proteins = set(term.sig_proteins) if term is not None else set()
        title += f' ({term.code})' if term is not None else '(Select term)'
        term_trace_name = f'{term.code[:3]}{term.code[3:].lstrip("0")}' if term is not None else ''
        # Split proteins into two groups
        in_term = []
        out_term = []
        for prot_id, fc_dict in dataset.sig_proteines.items():
            fc_cyt = fc_dict['fc_cyt']
            fc_cyt = 0 if math.isnan(fc_cyt) else fc_cyt
            fc_ne = fc_dict['fc_ne']
            fc_ne = 0 if math.isnan(fc_ne) else fc_ne
            gene_id = fc_dict['gene_id']
            entry = {
                'prot': prot_id,
                'fc_cyt': fc_cyt,
                'fc_ne': fc_ne,
                'gene': gene_id
            }
            if prot_id in term_proteins:
                in_term.append(entry)
            else:
                out_term.append(entry)

        # Prepare data for scatter plots
        traces = []
        out_term_cyt = [e['fc_cyt'] for e in out_term]
        out_term_ne = [e['fc_ne'] for e in out_term]
        out_term_labels = [f"{e['prot']} (Gene: {e['gene']})" for e in out_term]

        trace_out_term = go.Scatter(
            x=out_term_cyt,
            y=out_term_ne,
            mode='markers',
            marker=dict(size=5, color='#1f77b4'),
            name='proteins',
            hovertext=out_term_labels,
            legendgroup='out_term'
        )
        traces.append(trace_out_term)

        if term is not None:
            in_term_cyt = [e['fc_cyt'] for e in in_term]
            in_term_ne = [e['fc_ne'] for e in in_term]
            in_term_labels = [f"{e['prot']} (Gene: {e['gene']})" for e in in_term]

            trace_in_term = go.Scatter(
                x=in_term_cyt,
                y=in_term_ne,
                mode='markers',
                marker=dict(size=6, color='#ff7f0e'),
                name=term_trace_name,
                hovertext=in_term_labels,
                legendgroup='in_term'
            )
            traces.append(trace_in_term)

        fig = go.Figure(traces)
        fig.update_xaxes(   title_text="CYT log2 fold change",
                            title_font=dict(size=18),
                            tickfont=dict(size=16),
                            zeroline=True,
                            zerolinecolor='black',
                            zerolinewidth=2)
        fig.update_yaxes(   title_text="NE log2 fold change",
                            title_font=dict(size=18),
                            tickfont=dict(size=16),
                            showticklabels=True,
                            zeroline=True,
                            zerolinecolor='black',
                            zerolinewidth=2)
        fig.update_layout(
            title='', # title,
            font=dict(family='Open Sans, sans-serif', size=16),
            showlegend=True,
            margin=dict(l=40, r=10, t=50, b=20),
            legend=dict(
                x=0.99,
                y=0.99,
                xanchor='right',
                yanchor='top'
            )
        )
        return fig

    def create_regulome_figure(self, category: str, terms: list[RegulomeTerm], regulome_mode, min_count=1, max_count=None):
        """Creates a bubble scatter plot of regulome terms in CYT/NE fold-change space.

        Each bubble represents one GO/KEGG term. Bubble size and colour both
        encode the number of significant proteins associated with that term.
        Terms outside the optional count range are omitted.

        Args:
            category: DAVID category key (e.g. 'GOTERM_BP_DIRECT').
            terms: List of RegulomeTerm objects to plot.
            regulome_mode: Aggregation mode; 'sum' uses summed fold changes,
                any other value uses averaged fold changes.
            min_count: Minimum number of significant proteins a term must have
                to be included. Defaults to 1.
            max_count: Maximum number of significant proteins allowed. Terms
                above this threshold are excluded. None means no upper limit.

        Returns:
            Plotly Figure object with the regulome bubble chart.
        """
        category_displayname = CAT_DISPL_DICT[category]
        cyt = []
        ne = []
        prot_numbers = []
        marker_labels = []
        term_names =[]
        term_codes = []
        for term in terms:

            num_sig_proteins = len(term.sig_proteins)
            # Filter by range if provided
            if min_count is not None and num_sig_proteins < min_count:
                continue
            if max_count is not None and num_sig_proteins > max_count:
                continue

            if regulome_mode == 'sum':
                cyt_val = term.cyt_sum_fc
                ne_val = term.ne_sum_fc
            else:
                cyt_val = term.cyt_avg_fc
                ne_val = term.ne_avg_fc

            cyt.append(cyt_val)
            ne.append(ne_val)
            prot_numbers.append(num_sig_proteins)
            marker_labels.append(f'{term.code[:3]}<br>{term.code[3:].lstrip("0")}')
            term_names.append(term.name)
            term_codes.append(term.code)
        cyt = np.array(cyt)
        ne = np.array(ne)
        prot_numbers = np.array(prot_numbers)
        marker_labels = np.array(marker_labels)
        term_names = np.array(term_names)
        term_codes = np.array(term_codes)

        marker_scale_factor = 1.0
        marker_sizes = prot_numbers*marker_scale_factor
        # remove markers where the size of the marker in the plot will be too small:
        plot_marker_labels = [l if np.sqrt(s/0.05)>22  # show label when marker-bubble is large enough
                              #and np.sqrt(x*x +y*y)>10 # don't show labels close to origin of regulome
                              else ''
                              for x, y, l,s in zip(cyt, ne, marker_labels, marker_sizes)]

        # define a custom scale if needed:
        # custom_colorscale = make_equidistant_colorscale(["#ebcf2e", "#b4bf3a", "#88ab38", "#5e9432", "#3b7d31", "#225f2f", "#244422" , "#252916"], reverse=True)

        # ensure colorbar upper limit is at least 170
        max_size_val = int(np.max(prot_numbers)) if prot_numbers.size > 0 else 0
        cmax_val = max(max_size_val, 0) # 170 for regulome fig.

        trace = go.Scatter(
            x=cyt, y=ne,
            mode='markers+text',
            marker=dict(
                size=marker_sizes,
                sizemode='area',
                sizeref=0.05,
                color=prot_numbers,
                colorscale='Viridis', #custom_colorscale,
                cmin=0,
                cmax=cmax_val,
                # showscale=False, # use this to hide the colorbar
                colorbar=dict(  title=dict(text='Protein<br>Count',
                                font=dict(size=16)),
                                tickfont=dict(size=16)
                ),
            ),
            name=category,
            text=plot_marker_labels,
            customdata=term_codes,
            textfont=dict(  family="sans serif",
                            size=11,
                            color="White"),
            hovertext=[f'{c}, {n}, ({str(s)})' for c, n, s in zip(term_codes, term_names, prot_numbers)]
        )
        fig = go.Figure(trace)
        # Set larger axis title and tick fonts and a figure-wide font
        fig.update_xaxes(
            # range=[-80,60], # fix ranges if needed
            title_text="CYT log2 fold change",
            title_font=dict(size=18),
            tickfont=dict(size=16),
            zeroline=True,
            zerolinecolor='black',
            zerolinewidth=2
        )
        fig.update_yaxes(
            # range=[-210,110], # fix ranges if needed
            title_text="NE log2 fold change",
            title_font=dict(size=18),
            tickfont=dict(size=16),
            showticklabels=True,
            zeroline=True,
            zerolinecolor='black',
            zerolinewidth=2
        )
        fig.update_layout(
            title='', #f'{category_displayname}', # switched off title as it is redundant with the tab name
            margin=dict(l=40, r=50, t=50, b=30),
            showlegend=False,
            font=dict(family='Open Sans, sans-serif', size=20)
        )

        return fig

    def get_treatment_schemes(self):
        """Fetches all treatment schemes from the database and formats them for a UI dropdown.

        Returns:
            List of dicts with 'label' and 'value' keys suitable for a Dash
            dropdown component.
        """
        print("Getting all schemes from database.")
        db_manager = DatabaseManager()
        schemes = db_manager.get_all_treatmentschemes()
        schemes_ui_list = [{'label': f'Date: {scheme.date}, Cell: {scheme.cell}', 'value': scheme.id} for scheme in schemes]
        db_manager.close_db_session()
        return schemes_ui_list

    def get_measurements_for_scheme(self, scheme_id=None):
        """Fetches treatment measurements for a given scheme, excluding controls.

        Args:
            scheme_id: Primary key of the treatment scheme.

        Returns:
            List of dicts with 'label' and 'value' keys for each treatment
            measurement, suitable for a Dash dropdown component.
        """
        print("Getting all measurements for a scheme from database.")
        db_manager = DatabaseManager()
        measurements = db_manager.get_measurements_by_treatmentscheme(scheme_id)
        measurements_ui_list = []
        for m in measurements:
            value = m.id
            label = 'Treatment: '

            if m.compound is None:
                # ignore control measurements - only add treatments
                # label += 'None'
                continue
            else:
                label += m.compound.code
                if m.compound.abbreviation is not None:
                    label += ', ' + m.compound.abbreviation

            measurements_ui_list.append({'label': label, 'value': value})

        db_manager.close_db_session()
        return measurements_ui_list

    def __load_dataset_from_db(self, scheme_id=None, measurement_id=None) -> RegulomeData:
        """Loads a RegulomeData object from the database and runs processing.

        Selects the first available treatment measurement when measurement_id
        is not provided or not found. Falls back to a second control measurement
        if no treatment measurements exist.

        Args:
            scheme_id: Primary key of the treatment scheme to load. Uses the
                first available scheme when None.
            measurement_id: Primary key of the desired measurement. The first
                treatment measurement is used when None or not found.

        Returns:
            Processed RegulomeData instance.
        """
        print("Reading dataset from database.")
        db_manager = DatabaseManager()
        # metals = manager.get_all_metals()
        # # select a metal (later in UI)
        # metal = [m for m in metals if m.abreviation == 'Au'][0]
        # # select a compound (later in UI)
        # compound = manager.get_compounds_by_metal(metal)[0]
        # # select a measurement (later in UI)
        # measurement = manager.get_measurements_by_compound(compound)[0]
        # scheme = measurement.treatmentScheme
        if scheme_id:
            scheme = db_manager.get_treatmentscheme(scheme_id)
        else:
            scheme = db_manager.get_all_treatmentschemes()[0]
        measurements = db_manager.get_measurements_by_treatmentscheme(scheme.id)

        controls = [m for m in measurements if m.compound == None]
        control = controls[0]
        treatment = None

        if measurement_id is not None:
            treatment = next((m for m in measurements if m.id == measurement_id), None)
        if treatment is None:
            treatments = [m for m in measurements if m.compound_id != None]
            if len(treatments) > 0:
                treatment = treatments[0]
            else:
                treatment = controls[1]

        treatment_name = treatment.compound.code if treatment.compound is not None else "Unknown"
        dataset_name = f'{scheme.date}_{scheme.cell}_Con_vs_{treatment_name}'

        protein_list = scheme.protein_list
        proteome_proteins = [x['main_protein_id'] for x in protein_list]
        proteome_genes =    [x['main_gene_id'] for x in protein_list]

        db_manager.close_db_session()
        dataset = RegulomeData(dataset_name,
                            proteome_proteins,
                            proteome_genes,
                            'con',
                            control.cyt_lfq_intensity,
                            control.ne_lfq_intensity,
                            treatment_name,
                            treatment.cyt_lfq_intensity,
                            treatment.ne_lfq_intensity)

        self.process_dataset(dataset)
        return dataset


    def load_dataset_from_file(self, filepath) -> RegulomeData:
        """Loads and processes a RegulomeData object from a flat file.

        The file is parsed with MetaloFileReader. The control condition
        (identified by the name 'con') is automatically moved to the first
        position in the treatment list before the dataset is constructed.

        Args:
            filepath: Path to the input data file.

        Returns:
            Processed RegulomeData instance built from the file contents.
        """
        reader = MetaloFileReader(filepath)
        proteine_list = reader.get_protein_data()
        values_dict = reader.get_measured_values()

        # get first cell line (should typ. be only one anyway):
        cell_line = list(values_dict.keys())[0]
        print(f'Cell line: {cell_line}')
        measurements = values_dict[cell_line]
        treatment_names = list(measurements.keys())

        # make sure the control ("con") comes first in the list of treatment names:
        i = [t.lower() for t in treatment_names].index("con")
        if i > 0:
            treatment_names.insert(0, treatment_names.pop(i))

        print(f'Comparing {treatment_names[0]} with {treatment_names[1]}.')

        dataset_name = f'{reader.filename[:-4]}_{cell_line}_{treatment_names[0]}_vs_{treatment_names[1]}'
        con = measurements[treatment_names[0]]
        trt = measurements[treatment_names[1]]
        con_cyt_lfq = self.__preprocess_measurement_data(con['CYT']['LFQ intensity'])
        con_ne_lfq = self.__preprocess_measurement_data(con['NE']['LFQ intensity'])
        trt_cyt_lfq = self.__preprocess_measurement_data(trt['CYT']['LFQ intensity'])
        trt_ne_lfq = self.__preprocess_measurement_data(trt['NE']['LFQ intensity'])

        proteome_proteins = [x['main_protein_id'] for x in proteine_list]
        proteome_genes =    [x['main_gene_id'] for x in proteine_list]
        dataset = RegulomeData(dataset_name,
                            proteome_proteins,
                            proteome_genes,
                            treatment_names[0],
                            con_cyt_lfq,
                            con_ne_lfq,
                            treatment_names[1],
                            trt_cyt_lfq,
                            trt_ne_lfq)

        self.process_dataset(dataset)
        return dataset




    @staticmethod
    def _save_sig_protein_ids(sig_proteines: dict, filepath: str):
        """Writes significant protein IDs to a plain-text file, one per line.

        Args:
            sig_proteines: Dict (or iterable) whose keys are protein ID strings.
            filepath: Destination file path.
        """
        with open(filepath, 'w') as f:
            f.write('\n'.join(sig_proteines))
        print(f"Saved {len(sig_proteines)} significant protein IDs → {filepath}")

    def process_dataset(self, dataset: RegulomeData):
        """Calculates significant proteins, queries DAVID, and builds regulome terms.

        Significant protein IDs for each fraction are also written to text files
        in the output folder. DAVID query errors are caught and logged without
        re-raising so the rest of the application can continue.

        Args:
            dataset: RegulomeData instance to process in place.
        """
        print("Processing dataset.")
        print("Calculating significant proteins.")
        dataset.calc_significant_proteines()

        self._save_sig_protein_ids(dataset.cyt.sig_proteines,
                                   os.path.join(OUTPUT_FOLDER, f'{dataset.name}_sig_proteins_CYT.txt'))
        self._save_sig_protein_ids(dataset.ne.sig_proteines,
                                   os.path.join(OUTPUT_FOLDER, f'{dataset.name}_sig_proteins_NE.txt'))

        try:
            print("Querying David DB.")
            david_cache_filename = os.path.join(self.david_cache_dir, f'{dataset.name}_david_cache.pkl')
            categories_combined = self.query_David_db(
                dataset.cyt.sig_proteines,
                dataset.ne.sig_proteines,
                david_cache_filename,
            )
            print("Creating regulome terms.")
            # Use one DAVID response for the combined CYT+NE significant proteins list.
            # Passing None as the second argument skips the former cross-fraction term merge step.
            dataset.create_regulome_terms(CAT_DISPL_DICT.keys(), categories_combined, None)
            #if __debug__:
                #print_terms_to_tsv(dataset, 'GOTERM_BP_DIRECT')
                #print_terms_to_tsv(dataset, 'GOTERM_CC_DIRECT')

        except Exception:
            print("Error in Querying David DB.")


    def query_David_db(self, sig_proteines_cyt, sig_proteines_ne, david_cache_filename):
        """Queries the DAVID database for enrichment data, using a pickle cache.

        The union of CYT and NE significant proteins is submitted as a single
        list. If a cache file already exists it is loaded directly to avoid
        redundant network calls.

        Args:
            sig_proteines_cyt: Iterable of significant protein IDs from the CYT
                fraction.
            sig_proteines_ne: Iterable of significant protein IDs from the NE
                fraction.
            david_cache_filename: Path to the pickle cache file. Created on first
                call and read on subsequent calls.

        Returns:
            DAVID GO/KEGG term report for the combined protein list, or None if
            no significant proteins were found.
        """
        categories_combined = None
        if not os.path.exists(david_cache_filename):
            print('Connecting to David DB.')
            connector = DavidConnector()
            combined_sig_proteins = sorted(set(sig_proteines_cyt) | set(sig_proteines_ne))

            if len(combined_sig_proteins) > 0:
                print(f'Getting CYT/NE combined report for {len(combined_sig_proteins)} unique proteins.')
                categories_combined = connector.getGOTermReport(combined_sig_proteins)
                print('Done.')
            else:
                print('No significant proteins found in CYT/NE combined list.')

            print('Saving reports to cache file.')
            with open(david_cache_filename, "wb") as f:
                pickle.dump(categories_combined, f)
        else:
            print('Loading cached David DB reports.')
            with open(david_cache_filename, "rb") as f:
                categories_combined = pickle.load(f)

        return categories_combined

    def create_extremes_list(self, location: str, proteome_proteins, proteome_genes, control_lfq_array, treatment_lfq_array, min_num_values: int) -> list[ExtremeProteine]:
        """Identifies proteins that are completely absent in one condition.

        A protein is considered an extreme if all LFQ values are zero in one
        condition while the other condition has at least min_num_values non-zero
        measurements.

        Args:
            location: Fraction label, e.g. 'CYT' or 'NE'.
            proteome_proteins: List of UniProt protein IDs corresponding to each
                row of the LFQ arrays.
            proteome_genes: List of gene IDs corresponding to each row of the
                LFQ arrays.
            control_lfq_array: 2-D array-like of LFQ intensity values for the
                control condition (rows = proteins, columns = replicates).
            treatment_lfq_array: 2-D array-like of LFQ intensity values for the
                treatment condition.
            min_num_values: Minimum number of non-zero values required in the
                present condition for a protein to qualify as an extreme.

        Returns:
            List of ExtremeProteine objects representing the detected extremes.
        """
        extremes: list[ExtremeProteine] = []
        for idx, (con_lfqs, trt_lfqs) in enumerate(zip(control_lfq_array, treatment_lfq_array)):
            if sum(con_lfqs) == 0:
                # Count elements above zero in trt_lfqs
                num_trt_values = len([x for x in trt_lfqs if x > 0])
                if num_trt_values >= min_num_values:
                    uniprot = proteome_proteins[idx]
                    gene = proteome_genes[idx]
                    extremes.append(ExtremeProteine(idx, uniprot, gene, location, True, con_lfqs, trt_lfqs, num_trt_values))
            elif sum(trt_lfqs) == 0:
                # Count elements above zero in con_lfqs
                num_con_values = len([x for x in con_lfqs if x > 0])
                if num_con_values >= min_num_values:
                    uniprot = proteome_proteins[idx]
                    gene = proteome_genes[idx]
                    extremes.append(ExtremeProteine(idx, uniprot, gene, location, False, con_lfqs, trt_lfqs, num_con_values))
        return extremes

    def find_extremes(self, dataset: RegulomeData, min_num_values: int = 3) -> Tuple[list[ExtremeProteine], list[ExtremeProteine]]:
        """Finds extreme proteins (all-zero in one condition) for both fractions.

        Args:
            dataset: RegulomeData instance providing proteome and LFQ data.
            min_num_values: Minimum non-zero values required in the present
                condition. Defaults to 3.

        Returns:
            A tuple of (extremes_cyt, extremes_ne) where each element is a list
            of ExtremeProteine objects for the respective fraction.
        """
        extremes_cyt: list[ExtremeProteine] = self.create_extremes_list('CYT', dataset.proteome_proteins, dataset.proteome_genes, dataset.cyt.control_lfq, dataset.cyt.treatment_lfq, min_num_values)
        extremes_ne: list[ExtremeProteine] = self.create_extremes_list('NE', dataset.proteome_proteins, dataset.proteome_genes, dataset.ne.control_lfq, dataset.ne.treatment_lfq, min_num_values)
        return extremes_cyt, extremes_ne

    def convert_lfq_log2(self, lfq_values):
        """Converts LFQ intensity values to log2 scale, masking zeros as NaN.

        If all values are zero or NaN after transformation, returns [0] to
        indicate a missing measurement.

        Args:
            lfq_values: Array-like of raw LFQ intensity values.

        Returns:
            Array of log2-transformed values, or [0] when all inputs are zero.
        """
        # Remove zero values and calculate log2 mean, set None if all are zero
        vals = np.array(lfq_values)
        vals_masked = np.where(vals > 0, vals, np.nan)
        vals_log2 = np.log2(vals_masked)
        if np.all(np.isnan(vals_log2)):
            return [0]
        return vals_log2


    def calc_log2_mean(self, vals):
        """
        Function to mask zeros, take log2, and compute mean (ignoring nan) along axis=1.
        Returns a rounded list or 0 for all-nan rows.
        """
        vals = np.array(vals)
        vals_masked = np.where(vals > 0, vals, np.nan)
        vals_log2 = np.log2(vals_masked)
        result = []
        for row in vals_log2:
            if np.all(np.isnan(row)):
                result.append(0)
            else:
                result.append(round(np.nanmean(row), 3))
        return np.array(result)

    def create_proteome_table_data(self, dataset: RegulomeData):
        """Builds row data for the proteome overview table.

        Computes log2 mean intensities and delta values for each protein in both
        fractions and assembles them into a list of dicts ready for a Dash
        DataTable.

        Args:
            dataset: RegulomeData instance with proteome and LFQ data.

        Returns:
            List of dicts, one per protein, containing UniProt ID, gene ID,
            significance flags, log2 mean control and treatment intensities, and
            their difference for each fraction.
        """
        cyt_con_avg = self.calc_log2_mean(dataset.cyt.control_lfq)
        cyt_trt_avg = self.calc_log2_mean(dataset.cyt.treatment_lfq)
        ne_con_avg = self.calc_log2_mean(dataset.ne.control_lfq)
        ne_trt_avg = self.calc_log2_mean(dataset.ne.treatment_lfq)

        cyt_delta = np.round(cyt_trt_avg - cyt_con_avg, 3)
        ne_delta = np.round(ne_trt_avg - ne_con_avg, 3)

        table_rows = []
        for i, (prot, gene, csig, ccon, ctrt, cdel, nsig, ncon, ntrt, ndel) in enumerate(zip(
                dataset.proteome_proteins, dataset.proteome_genes,
                dataset.cyt.sig_flags, cyt_con_avg, cyt_trt_avg, cyt_delta,
                dataset.ne.sig_flags,ne_con_avg, ne_trt_avg, ne_delta)):
            table_rows.append({
                "id": i, # the unique row id - needed to map back when selecting a row
                "UniProtId": prot,
                "GeneId": gene,
                "CytSig": "yes" if csig else "no",
                "CytCon": ccon,
                "CytTrt": ctrt,
                "CytDelta": cdel,
                "NeSig": "yes" if nsig else "no",
                "NeCon": ncon,
                "NeTrt": ntrt,
                "NeDelta": ndel,
            })
        return table_rows


    def create_extremes_table_data(self, dataset: RegulomeData):
        """Builds row data for the extremes table from both CYT and NE fractions.

        Args:
            dataset: RegulomeData instance used to detect extreme proteins.

        Returns:
            List of dicts, one per extreme protein, containing its row ID,
            UniProt ID, gene ID, fraction location, direction arrow, average
            control and treatment LFQ values, and the non-zero value count.
        """
        # generate data for the extremes table:
        extremes_cyt, extremes_ne = self.find_extremes(dataset)
        extremes_table_data = []
        for i, ext in enumerate(extremes_cyt + extremes_ne):
            extremes_table_data.append({
                        "id": ext.row_id, # the unique row id - needed to map back when selecting a row
                        "UniProtId": ext.uniprot_id,
                        "GeneId": ext.gene_id,
                        "Loc": ext.location,
                        "Dir": '↑' if ext.increase else '↓',
                        "Con": ext.control_lfq_avg,
                        "Trt": ext.treatment_lfq_avg,
                        "ValCnt": ext.num_values,
                    })

        return extremes_table_data


    def create_lfq_compare_figure(self, dataset: RegulomeData, prot_id: str = "") -> go.Figure:
        """Creates a box plot comparing LFQ intensities across conditions for a protein.

        When prot_id is provided, four box traces are added (control/treatment
        for each fraction). When prot_id is empty an empty figure with the
        dataset title is returned.

        Args:
            dataset: RegulomeData instance providing LFQ data and condition names.
            prot_id: UniProt ID of the protein to display. Empty string returns
                an empty figure.

        Returns:
            Plotly Figure object with box plots for the selected protein.
        """
        fig = go.Figure()
        title_text = f"{dataset.control_name} vs {dataset.treatment_name}"

        if prot_id:
            # get row index of proteine:
            i = dataset.proteome_proteins.index(prot_id)
            # get data:
            cyt_con_vals = self.convert_lfq_log2(dataset.cyt.control_lfq[i])
            cyt_trt_vals = self.convert_lfq_log2(dataset.cyt.treatment_lfq[i])
            ne_con_vals = self.convert_lfq_log2(dataset.ne.control_lfq[i])
            ne_trt_vals = self.convert_lfq_log2(dataset.ne.treatment_lfq[i])

            # Add box data to plot
            fig.add_trace(self.create_box_for_plot(f"{dataset.control_name} CYT", cyt_con_vals, "green"))
            fig.add_trace(self.create_box_for_plot(f"{dataset.treatment_name} CYT", cyt_trt_vals, "darkgreen"))
            fig.add_trace(self.create_box_for_plot(f"{dataset.control_name} NE", ne_con_vals, "blue"))
            fig.add_trace(self.create_box_for_plot(f"{dataset.treatment_name} NE", ne_trt_vals, "darkblue"))

            title_text += f" for {prot_id}"

        # Layout
        fig.update_layout(
            title={"text": title_text,
                   "x": 0.5,              # position in the middle (0 = left, 1 = right)
                    "xanchor": "center"},
            yaxis_title="log2 lfq intensity",
            xaxis_title="Condition",
            showlegend=False
        )
        return fig


    def create_box_for_plot(self, label: str, values: list, color: str):
        """Creates a single Plotly Box trace with individual data points displayed.

        Args:
            label: Display name of the trace used as the x-axis category.
            values: List of numeric values to plot.
            color: Marker colour string accepted by Plotly (e.g. 'green', '#ff0000').

        Returns:
            A go.Box trace ready to be added to a Plotly Figure.
        """
        return go.Box(
            y=values,
            x=[label] * len(values),
            marker_color=color,
            name=label,
            boxpoints="all",    # show all points
            jitter=0.3,         # spread them a little for visibility
            pointpos=-1.8       # position of scatter points relative to box
        )


# --- Helper functions ---

def print_terms_to_tsv(dataset: RegulomeData, category: str = 'GOTERM_BP_DIRECT'):
        """Writes all regulome terms and their member proteins to a TSV file.

        The output file is saved in the OUTPUT_FOLDER directory using the dataset
        name and category as part of the filename.

        Args:
            dataset: RegulomeData instance containing the regulome term data.
            category: DAVID category key to export. Defaults to
                'GOTERM_BP_DIRECT'.
        """
        # print-out all terms with their cyt and ne coordinate values:
        import csv
        terms = dataset.regulomes_datasets[category]
        out_path = os.path.join(OUTPUT_FOLDER, f"{dataset.name}_{category}_regulome_terms.tsv")
        with open(out_path, "w", newline="") as tsvfile:
            writer = csv.writer(tsvfile, delimiter="\t")

            # Write header
            writer.writerow(['type', 'cyt_sum', 'ne_sum', 'cyt_avg', 'ne_avg', 'num. proteins', 'code', 'name'])

            # Write rows
            for term in terms.values():
                num_sig_proteins = len(term.sig_proteins)
                row = ['Term', term.cyt_sum_fc, term.ne_sum_fc, term.cyt_avg_fc, term.ne_avg_fc, num_sig_proteins, term.code, term.name]
                writer.writerow(row)
                for prot, gene, cyt_fc, ne_fc in zip(term.sig_proteins, term.sig_genes, term.cyt_sig_fc_values, term.ne_sig_fc_values):
                    row = ['Prot', prot, gene, cyt_fc, ne_fc]
                    writer.writerow(row)


def make_equidistant_colorscale(colors, reverse: bool = False):
    """Return a Plotly colorscale with colors placed at equidistant positions from 0 to 1.

    Args:
        colors: list of color strings (hex or named).
        reverse: if True, the color order will be reversed before positions are assigned.

    Returns:
        A list of [position, color] pairs suitable for Plotly `colorscale`.
    """
    if not colors:
        return None
    cols = list(colors)
    if reverse:
        cols.reverse()
    n = len(cols)
    if n == 1:
        return [[0.0, cols[0]], [1.0, cols[0]]]
    return [[i / (n - 1), c] for i, c in enumerate(cols)]
