"""Database initialization module for the application.

Populates the database with predefined metal elements and metal-based
compounds used in biological research.
"""

import metalo_db.db_models as db_models

def init_metals(session: any):
    """
    Fill the Metals table with the metals present in the predefined components
    """
    metal_names = [
        ['Platinum', 'Pt'],
        ['Ruthenium', 'Ru'],
        ['Osmium', 'Os'],
        ['Rhodium', 'Rh'],
        ['Iridium', 'Ir'],
        ['Rhenium', 'Re'],
        ['Gold', 'Au'],
        ['Silver', 'Ag'],
        ['Tungsten', 'W'],
        ['Titanium', 'Ti'],
        ['Molybdenum', 'Mo'],
        ['Lanthanum', 'La'],
        ['Gallium', 'Ga'],
        ['Arsenic', 'As'],
        ['Boron', 'B']
    ]
    metals: list[db_models.Metal] = []
    for metal_name in metal_names:
        metal = db_models.Metal()
        metal.name = metal_name[0]
        metal.abreviation = metal_name[1]
        metals.append(metal)
        session.add(metal)
    return metals


def find_metal(metals: list[db_models.Metal], metal_name: str) -> db_models.Metal | None:
    """Searches a list of Metal objects for one matching the given name.

    Args:
        metals: List of Metal database model instances to search.
        metal_name: Full name of the metal to look up.

    Returns:
        The matching Metal instance, or None if no match is found.
    """
    for metal in metals:
        if metal.name == metal_name:
            return metal
    return None


def add_compound_image(c: db_models.Compound):
    """Adds an image to the compound."""
    try:
        filepath = f'data/compound_images/{c.code}.png'
        with open(filepath, 'rb') as f:  # Open in binary read mode
            image_data = f.read()

        image_name = c.code
        image = db_models.Image(name=image_name, type='png', data=image_data)
        c.image = image

    except FileNotFoundError:
        print(f"Error: Image file not found at '{filepath}'")
    pass


def init_compounds(session: any, metals: list[db_models.Metal]):
    """
    Fill the Compounds table with the predefined compounds:
    """
    
    #---- Au003 ----
    c = db_models.Compound()
    c.code = 'Au003'
    c.name = '[Au(C^N-Oxime)Cl2]'
    c.abbreviation = 'RBA29'
    add_compound_image(c)
    c.metal = find_metal(metals, 'Gold')
    c.sum_formula = 'C14H11N2O3Cl2Au'
    c.mw__g_mol_ = 523.1
    c.solubility__mM_ = 10
    c.solvent_type = 'DMSO'
    c.solvent_concentration__mg_mL_ = 5.2
    # 72h SW480
    c.ic50_value__μM_ = 31
    c.ic50_value_uncertainty__μM_ = 9
    c.ic50_cell_line = 'SW480'
    c.ic50_duration__h_ = 72
    # 24h SW480
    c.ic50_value__μM_ = 61
    c.ic50_value_uncertainty__μM_ = 1
    c.ic50_cell_line = 'SW480'
    c.ic50_duration__h_ = 24
    c.literature =  'https://doi.org/10.1016/j.xcrp.2024.102072'
    session.add(c)

    # ... add others 
    pass


def init_metalo_db(session):
    """Initializes the Metalo database by populating metals and compounds.

    Calls init_metals to insert all predefined metal records, then passes
    the resulting list to init_compounds to insert all compound records.

    Args:
        session: SQLAlchemy database session used for all insert operations.
    """
    metals = init_metals(session)
    init_compounds(session, metals)
