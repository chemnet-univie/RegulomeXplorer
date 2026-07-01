"""Imports mass spectrometry dataset files into the Metalo database.

Reads protein and measurement data from MaxQuant-style output files using
MetaloFileReader, then persists TreatmentScheme and Measurement records to
the configured database via DatabaseManager.
"""

import os
from io_utils.MetaloFileReader import MetaloFileReader
from metalo_db.DatabaseManager import DatabaseManager
from metalo_db.db_models import TreatmentScheme, Measurement
import json

def import_dataset(database_name, filepath):
    """Reads a dataset file and imports all treatment and measurement data into the database.

    Parses protein group data and per-treatment LFQ intensity values from the
    file at the given path, creates a TreatmentScheme for each cell line found,
    and attaches a Measurement record for each treatment containing cytoplasmic
    (CYT) and nuclear extraction (NE) fraction data.

    Args:
        database_name: Name of the database to connect to.
        filepath: Path to the MaxQuant-style protein groups text file to import.
    """
    reader = MetaloFileReader(filepath)
    proteine_dict = reader.get_protein_data()
    values_dict = reader.get_measured_values()

    # if len(values_dict.items()) > 1:
    #     print("More than one cell line found! Stopping.")
    #     return

    db_manager = DatabaseManager(database_name)
    if db_manager.session == None:
        return

    try:
        for cell_name, treatment_names in values_dict.items():
            ts = TreatmentScheme()
            ts.date = reader.meas_date
            ts.operator = 'ThIe'
            ts.machine = 'Bruker'
            ts.cell = cell_name
            ts.protein_list = proteine_dict
            db_manager.session.add(ts)

            for treatment, data in treatment_names.items():
                mnt = Measurement(treatmentScheme = ts, date = ts.date)
                mnt.compound = db_manager.find_matching_compound(treatment)
                # with open('./test_prot_data.json', 'w') as f:
                #     json.dump(data, f)
                mnt.cyt_lfq_intensity = data['CYT']['LFQ intensity']
                mnt.cyt_additional_data = {}
                for key in ["Peptides",
                            "Razor + unique peptides",
                            "Unique peptides",
                            "Identification type",
                            "Intensity",
                            "Sequence coverage",
                            "MS/MS count"]:
                    if key in data['CYT']:
                        mnt.cyt_additional_data[key] = data['CYT'][key]
                    else:
                        print(f'Warning: column base name {key} was not found for {ts.cell} CYT')

                mnt.ne_lfq_intensity = data['NE']['LFQ intensity']
                mnt.ne_additional_data = {}
                for key in ["Peptides",
                            "Razor + unique peptides",
                            "Unique peptides",
                            "Identification type",
                            "Intensity",
                            "Sequence coverage",
                            "MS/MS count"]:
                    if key in data['NE']:
                        mnt.ne_additional_data[key] = data['NE'][key]
                    else:
                        print(f'Warning: column base name {key} was not found for {ts.cell} NE')

                db_manager.session.add(mnt)

        db_manager.session.commit()

    finally:
        db_manager.close_db_session()


def test_initialization(database_name):
    """Opens and immediately closes a database session to verify connectivity.

    Args:
        database_name: Name of the database to connect to.
    """
    db_manager = DatabaseManager(database_name)
    db_manager.close_db_session()


if __name__ == "__main__":
    database_name = os.environ.get('database_name', 'xplore_db_01')
    test_initialization(database_name)
    
    #filepath = "./data/220802_SMM_Breastcancer_P17_T002.txt"
    #filepath = "./data/210910_SW480_Au-CN_protein groups.txt"
    pass
