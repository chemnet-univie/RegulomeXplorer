# Connection using SqlAlchemy using ORM and data objects:
# If you want to create updated db_models.py from latest db scheme from the mysql database on the server:
# run this in terminal:
# sqlacodegen mysql+pymysql://user:password@server_url/db_name --outfile metalo_db/db_models.py

"""Manages database connections and queries for the RegulomeXplorer application.

Provides a high-level interface for opening SQLAlchemy sessions, initializing
the database with predefined entries, and querying ORM-mapped entities such as
metals, compounds, measurements, and treatment schemes.
"""

from sqlalchemy import create_engine, MetaData
from sqlalchemy.orm import sessionmaker, Session
from metalo_db.db_initialization import init_metalo_db
from metalo_db.db_models import Metal, Compound, Measurement, TreatmentScheme
from difflib import SequenceMatcher

class DatabaseManager():
    """Handles database session lifecycle and provides query helpers for db entities."""

    def __init__(self, database_name: str = "xplore_db_01"):
        """Initializes the DatabaseManager and opens a database session.

        Args:
            database_name: Name of the MySQL database to connect to.
        """
        self._db_name = database_name
        self.session = self.open_db_session()
        pass


    def open_db_session(self) -> Session:
        """Opens an SQLAlchemy session to the configured MySQL database.

        Reflects the database schema, prints table names in debug mode,
        initializes the database with predefined entries if it is empty,
        and prefetches all compounds into memory.

        Returns:
            An active SQLAlchemy Session object.
        """

        server = "your server url here"
        user = "your user here"
        passw = "your password here"
        
        engine = create_engine(f"mysql+pymysql://{user}:{passw}@{server}/"+self._db_name, echo=True) # echo=True enables logging
        metadata = MetaData()
        metadata.reflect(bind=engine)

        if __debug__:
            # Print all table names in the connected database
            print("Tables in the database:")
            for table_name in metadata.tables.keys():
                print(table_name)

        # create a session for ORM-based data manipulation
        Session = sessionmaker(bind=engine)
        session = Session()

        # if the db is fresh, all predefined data can be added with this function
        # check first that the db is fresh - it should not have the metals stored:
        num_stored_metals = session.query(Metal).count()
        if num_stored_metals == 0:
            print("Initializing database with predefined entries.")
            init_metalo_db(session)
            session.commit()
            print("Initialion finished.")
        else:
            print("Database is already initialized.")
        # prefetch compounds:
        self.compounds: list[Compound] = session.query(Compound).all()

        return session


    def close_db_session(self):
        """Closes the active database session and sets it to None."""
        if self.session is not None:
            self.session.close()
        self.session = None


    def get_all_metals(self) -> list[Metal]:
        """Retrieves all Metal entries from the database.

        Returns:
            List of all Metal objects stored in the database.
        """
        return self.session.query(Metal).all()


    def find_matching_compound(self, compound: str) -> Compound | None:
        """Finds the compound whose code name best matches the given string.

        Uses sequence similarity scoring to identify the closest match among
        all prefetched compounds. Requires a similarity score above 50% to
        return a result.

        Args:
            compound: Code string taken from column names of a TSV input file.

        Returns:
            The best-matching Compound object, or None if no match exceeded
            the 50% similarity threshold.
        """
        best_score = 0
        best_match = None
        for c in self.compounds:
            sim_score = SequenceMatcher(None, compound, c.code).ratio()
            if sim_score > 0.5 and sim_score > best_score:
                best_score = sim_score
                best_match = c
        if 0 < best_score < 0.9:
            print(f'Warning: Imperfect match: Matched {best_match.code} to measurement {compound}.')
        return best_match


    def get_compounds_by_metal(self, metal: Metal) -> list[Compound]:
        """Retrieves all Compound entries associated with the given Metal.

        Args:
            metal: Metal object used to filter compounds.

        Returns:
            List of Compound objects that belong to the specified metal.
        """
        return self.session.query(Compound).filter(Compound.metal_id == metal.id).all()


    def get_measurements_by_compound(self, compound: Compound) -> list[Measurement]:
        """Retrieves all Measurement entries associated with the given Compound.

        Args:
            compound: Compound object used to filter measurements.

        Returns:
            List of Measurement objects for the specified compound.
        """
        return self.session.query(Measurement).filter(Measurement.compound_id == compound.id).all()


    def get_measurements_by_treatmentscheme(self, treatmentscheme_id: int) -> list[Measurement]:
        """Retrieves all Measurement entries associated with a given TreatmentScheme ID.

        Args:
            treatmentscheme_id: Primary key of the TreatmentScheme to filter by.

        Returns:
            List of Measurement objects linked to the specified treatment scheme.
        """
        return self.session.query(Measurement).filter(Measurement.treatmentScheme_id == treatmentscheme_id).all()

    def get_measurements_from_csv(self, id: int):
        """Retrieves a single Measurement entry by its ID.

        Args:
            id: Primary key of the Measurement to retrieve.

        Returns:
            The matching Measurement object, or None if not found.
        """
        return self.session.query(Measurement).filter(Measurement.id == id).first()

    def get_all_treatmentschemes(self) -> list[TreatmentScheme]:
        """Retrieves all TreatmentScheme entries from the database.

        Returns:
            List of all TreatmentScheme objects stored in the database.
        """
        return self.session.query(TreatmentScheme).all()

    def get_treatmentscheme(self, id: int) -> TreatmentScheme | None:
        """Retrieves a TreatmentScheme entry by its ID.

        Args:
            id: Primary key of the TreatmentScheme to retrieve.

        Returns:
            The matching TreatmentScheme object, or None if not found.
        """
        return self.session.query(TreatmentScheme).filter(TreatmentScheme.id == id).first()

if __name__ == "__main__":
    manager = DatabaseManager()
    metals = manager.get_all_metals()
    # select a metal (later in UI)
    metal = [m for m in metals if m.abreviation == 'Au'][0]
    # select a compound (later in UI)
    compound = manager.get_compounds_by_metal(metal)[0]
    # select a measurement (later in UI)
    measurement = manager.get_measurements_by_compound(compound)[0]
    scheme_measurements = manager.get_measurements_by_treatmentscheme(measurement.treatmentScheme)

    control = [m for m in scheme_measurements if m.compound == None][0]
    treatment = [m for m in scheme_measurements if m.compound_id == compound.id][0]
    manager.close_db_session()
    pass
