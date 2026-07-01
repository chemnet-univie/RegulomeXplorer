"""Reader module for LFQ proteomics data files produced by MaxQuant.

Provides the MetaloFileReader class, which parses tab-separated proteinGroups
output files, removes contaminants, and organises measurement values and
protein metadata into structured Python dictionaries for downstream analysis.
"""

import pandas as pd
import os
import re
from datetime import datetime

class MetaloFileReader():
    """Reads and parses an LFQ proteomics result file.

    Loads a MaxQuant proteinGroups tab-separated file, strips contaminant
    entries, and exposes helpers to retrieve per-replicate measurement
    columns and protein-level metadata.
    """

    def __init__(self, filepath):
        """Initialises the reader and loads the data file.

        Reads the tab-separated file at filepath, extracts the measurement
        date from the filename, and removes contaminant rows.

        Args:
            filepath: Absolute or relative path to the proteinGroups .txt file.
                The first six characters of the filename must encode the date
                in YYMMDD format.
        """
        self.filepath = filepath
        self.filename = os.path.basename(filepath)
        # get the date from the filename:
        self.meas_date = datetime.strptime(self.filename[:6], "%y%m%d")
        # Load the data from the specified file
        df = pd.read_csv(filepath, sep='\t', header=0)

        self._df = self.__remove_contaminants(df)

    def __remove_contaminants(self, df):
        """Removes rows flagged as contaminants, reverse hits, or site-only IDs.

        Args:
            df: Raw DataFrame loaded from the proteinGroups file.

        Returns:
            Filtered DataFrame with contaminant rows removed and the row
            index reset.
        """
        print(f"Orig num of rows: {df.shape[0]}")
        # filter out potentially wrong rows - marked by '+' symbols
        df_fil = df[df['Only identified by site'] != '+']
        df_fil = df_fil[df_fil['Reverse'] != '+']
        df_fil = df_fil[df_fil['Potential contaminant'] != '+']
        # redo the numeration of rows after row-removal:
        df_fil = df_fil.reset_index(drop=True)
        print(f"filtered num of rows: {df_fil.shape[0]}")
        return df_fil

    def get_measured_values(self):
        """Extracts per-replicate measurement columns and organises them by condition.

        Scans the DataFrame columns for known base measurement names
        (e.g. "LFQ intensity", "Peptides") and parses the column-name
        suffixes to identify the cell line, subcellular location, treatment,
        and biological/technical replicate number.  The raw per-replicate
        values are then collected and stored under a nested dictionary keyed
        by cell_name -> treatment -> location -> base_column_name.

        Returns:
            Nested dictionary with the structure:
                {
                  cell_name: {
                    treatment: {
                      location: {
                        base_col_name: {
                          'repeats_order': [...],
                          'repeats_data': [[...], ...]
                        },
                        'Repeats order': [...]
                      }
                    }
                  }
                }
        """
        df = self._df
        # List of base column names to extract for different treatments
        base_columns = [
            "Peptides",
            "Razor + unique peptides",
            "Unique peptides",
            "Identification type",
            "Intensity",
            "LFQ intensity",
            "Sequence coverage",
            "MS/MS count"
        ]

        # 1. Find all column names for all replicates that match the base column names:
        # The column name (e.g. "LFQ intensity 1st_SW480_CYT_con_1")
        # Examples that need to be covered:
        # LFQ intensity 1st_SW480_CYT_con_1
        # LFQ intensity 1st_SW480_CYT_con1
        # LFQ intensity 1st_SW480_CYT_con01
        # starts with the base column name (e.g. "LFQ intensity ")
        # and then has a suffix with the parameters
        # Definitions:
        # cell_name ...e.g. "1st_SW480"
        # digit     ...1-6 (the number of the repeated measurements)
        # location  ...CYT, NE (cytoplasma, nuclear extraction)
        # treatment ...con, drugA, drugB

        cells = {}
        for col in df.columns:
            for base in base_columns:
                search_str = base + ' '
                if search_str in col:

                    # Remove the base column name (and the 1 space following) and extract the suffix after it:
                    suffix = col.replace(search_str, '').strip()

                    # Special case for Sequence coverage:
                    if base == "Sequence coverage":
                        # remove optional unit [%] for Sequence coverage:
                        suffix = suffix.replace(' [%]', '')

                    # parse the suffix from end to beginning:
                    # find last digit at the end of the suffix (possibly separated by an underscore, and possibly followed by an unintentional space):
                    match = re.search(r'_?(\d)$', suffix)
                    if match:

                        suffix = suffix[:match.regs[0][0]]
                        digit = match.group(1)

                        # check for technical replicates:
                        # The pattern here is: "_R_T" with
                        # R..replicate number and
                        # T..technical replicate number (typ. 1 or 2)
                        # -> Check again for a digit at the end:
                        # if present, the previous digit was the technical replicate number
                        # and the current number is the biological replicate.
                        # (check also for an unintentional space after the underscore :-))
                        techn_rep_num = 1
                        match = re.search(r'_\s?(\d)$', suffix)
                        if match:
                            suffix = suffix[:match.regs[0][0]]
                            techn_rep_num = digit
                            digit = match.group(1)

                        # find treatment in suffix:
                        match = re.search(r'_([A-Za-z]+\d{0,3})$', suffix)
                        if match:
                            suffix = re.sub(r'_([A-Za-z]+\d{0,3})$', '', suffix)
                            treatment = match.group(1)

                            #find location in suffix:
                            match = re.search(r'_([A-Z]+)$', suffix)
                            if match:
                                cell_name = re.sub(r'_([A-Z]+)$', '', suffix)
                                location = match.group(1)

                                # add the cell name:
                                if cell_name not in cells:
                                    cells[cell_name] = {}

                                # add the treatment:
                                treatments = cells[cell_name]
                                if treatment not in treatments:
                                    treatments[treatment] = {}

                                # add the location:
                                locations = treatments[treatment]
                                if location not in locations:
                                    locations[location] = {}

                                # add the column:
                                columns = locations[location]
                                if base not in columns:
                                    columns[base] = {}

                                # get the list of df columns for this cell, treatment, location:
                                repeats = columns[base]
                                repeats[f"{digit}:{techn_rep_num}"] = col

        # 2. extract the data from all replicate-columns
        # and store them as array in a new column with just the base column name:
        # For this get all columns for each individual measurement
        # for each condition (cell_name, treatment, location, repeat number)
        for cell_name, treatments in cells.items():
            for treatment, locations in treatments.items():
                for location, columns in locations.items():
                    for base_col_name, repeats in columns.items():
                        repeats_order = list(repeats.keys())
                        repeats_columns = repeats.values()
                        # Create sub-dataframe from selected columns
                        sub_df = df[repeats_columns]
                        sub_df = self.__cleanup_column_data(base_col_name, sub_df)
                        repeats_data = sub_df.values.tolist()

                        # replace column names of repeats with their data:
                        # 1. store the biological and technical repeats order info
                        # 2. store the repeats_data: each list entry is now an array of all repeats (biological and technical if present)
                        columns[base_col_name] = {'repeats_order': repeats_order, 'repeats_data': repeats_data}

                    # fianlly add the repeats order also to the columns:
                    columns["Repeats order"] = repeats_order

        return cells

    def __cleanup_column_data(self, base_col_name, df):
        """Cleans up values in a sub-DataFrame for a specific measurement type.

        For "Identification type" columns, replaces NaN values with empty
        strings and shortens verbose labels to compact codes.

        Args:
            base_col_name: Name of the base measurement column being processed.
            df: Sub-DataFrame containing only the replicate columns for that
                measurement.

        Returns:
            Cleaned sub-DataFrame with values suitable for JSON serialisation.
        """
        if base_col_name == "Identification type":
            # Identification type fields can have nan-values, but these are not supported
            # in Sqlalchemy/Json. They are replaced with empty strings.
            # The other strings are also shortened.
            df = df.replace(float('nan'), '')
            df = df.replace('By MS/MS', 'MS2')
            df = df.replace('By matching', 'Match')
        return df

    def __safe_split(self, val):
        """Splits a delimited string value on semicolons, handling NaN safely.

        Args:
            val: Value to split; may be a string, float NaN, or None.

        Returns:
            List of substrings split on ';', or an empty list when val is
            NaN or None.
        """
        # to handle the case where the value is a nan
        if pd.isna(val) or val is None:
            return []
        return str(val).split(';')

    def get_protein_data(self):
        """Extracts and structures protein-level metadata from the dataset.

        Parses protein IDs (plain UniProt accessions or FASTA-header style),
        peptide counts, gene names, FASTA headers, and peptide IDs for every
        row in the filtered DataFrame.  Gene names missing from the dedicated
        column are recovered from GN= fields in the FASTA headers.

        Returns:
            List of dictionaries, one per protein group, each containing:
                - 'Protein IDs': list of UniProt accession strings.
                - 'main_protein_id': primary accession (first in the list).
                - 'alias_protein_ids': remaining accessions, if any.
                - 'main_gene_id': primary gene symbol or None.
                - 'Gene names': list of gene symbols.
                - 'Peptide counts (all)': list of integers.
                - 'Peptide counts (razor+unique)': list of integers.
                - 'Peptide counts (unique)': list of integers.
                - 'Fasta headers': list of header strings.
                - 'Peptide IDs': list of integer peptide identifiers.
                - 'Sequence length': sequence length value (type as in file).
        """
        df = self._df
        # Extract uniprot accession ids:
        # List of columns with protein values:
        wanted_columns = [
            "Protein IDs",
            "Peptide counts (all)",
            "Peptide counts (razor+unique)",
            "Peptide counts (unique)",
            "Gene names",
            "Fasta headers",
            "Sequence length",
            "Peptide IDs"
        ]

        extracted_columns = [col for col in wanted_columns if col in df.columns]

        sub_df = df[extracted_columns]
        df_rows = sub_df.to_dict(orient='records')

        for row in df_rows:
            # define the main protein id and alternative protein ids:
            ids = row['Protein IDs'].split(';')

            # check if the ids are given in fasta header style ("sp|uniprotId|geneId_HUMAN"):
            if len(ids) > 0 and ids[0].startswith("sp|"):
                # extract protein ids:
                ids = [id.split('|')[1] for id in ids if id.startswith("sp|")]

            row['Protein IDs'] = ids

            # currently take the first id as the main id:
            row['main_protein_id'] = ids[0]
            if len(ids) > 1:
                row['alias_protein_ids'] = ids[1:]
            else:
                row['alias_protein_ids'] = []

            row['Peptide counts (all)'] = [int(x) for x in row['Peptide counts (all)'].split(';')]
            row['Peptide counts (razor+unique)'] = [int(x) for x in row['Peptide counts (razor+unique)'].split(';')]
            row['Peptide counts (unique)'] = [int(x) for x in row['Peptide counts (unique)'].split(';')]
            row['Fasta headers'] = [s for s in self.__safe_split(row['Fasta headers']) if s]
            row['Peptide IDs'] = [int(x) for x in row['Peptide IDs'].split(';')]


        if "Gene names" in extracted_columns:
            for row in df_rows:
                row['Gene names'] = [s for s in self.__safe_split(row['Gene names']) if s]
        else:
            print('"Gene names" column not found in this dataset! \n Will try to read gene ids from Fasta headers.')

        for row in df_rows:
            # find main gene id to main uniprot id
            # and set it in the entry:
            self.__set_genes(row)

        return df_rows

    def __set_genes(self, row):
        """Determines the primary gene symbol for a protein row and stores it.

        Uses the 'Gene names' list when available; falls back to extracting
        GN= values from the FASTA header strings.  Sets 'main_gene_id' to the
        first resolved gene symbol, or None if none can be found.

        Args:
            row: Dictionary representing one protein group row.  Modified
                in place to add 'main_gene_id' and, when falling back to
                FASTA headers, to update 'Gene names'.
        """
        gene_names = row.get('Gene names', []) or []
        # Prefer first non-empty gene name, else fallback to GN= from fasta headers
        first_gene = next((g for g in gene_names if isinstance(g, str) and g.strip()), None)
        if not first_gene:
            headers = row.get('Fasta headers', []) or []
            genes = self.__extract_genes_from_headers(headers)
            row['Gene names'] = genes
            if len(genes) > 0:
                first_gene = genes[0]
        row['main_gene_id'] = first_gene


    def __extract_genes_from_headers(self, headers):
        """Extracts gene identifiers from FASTA header strings using the GN= field.

        Args:
            headers: List of FASTA header strings to search.

        Returns:
            List of gene identifier strings found via GN= patterns, in the
            order they appear across the headers.  Returns an empty list when
            headers is empty or no GN= fields are present.
        """
        if not headers:
            return []
        pattern = re.compile(r'\bGN=([A-Za-z0-9._-]+)')
        gene_ids = []
        for header in headers:
            match = pattern.search(header)
            if match:
                gene_id = match.group(1)
                gene_ids.append(gene_id)
        return gene_ids


if __name__ == "__main__":
    # Input parameters (could be given as command line args, or from a metafile)
    operator = "Test"
    machine = "Test"

    filepath = "./data/220802_SMM_Breastcancer_P17_T002.txt"
    #filepath = "./data/210910_SW480_Au-CN_protein groups.txt"
    
    reader = MetaloFileReader(filepath)
    proteine_dict = reader.get_protein_data()
    values_dict = reader.get_measured_values()
    pass
