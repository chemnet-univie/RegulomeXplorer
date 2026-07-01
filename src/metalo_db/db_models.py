"""SQLAlchemy ORM models for the Metalo database schema.

Defines the database table mappings for compounds, metals, images, measurements,
treatment schemes, and measurement comparisons used in the Metalo application.
"""

from typing import List, Optional

from sqlalchemy import DateTime, Float, ForeignKeyConstraint, Index, Integer, JSON, String
from sqlalchemy.dialects.mysql import MEDIUMBLOB, MEDIUMTEXT
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column, relationship
import datetime

class Base(DeclarativeBase):
    """Base class for all SQLAlchemy ORM models in the Metalo database."""
    pass


class Image(Base):
    """ORM model for the Image table, storing binary image data associated with compounds."""

    __tablename__ = 'Image'
    __table_args__ = (
        Index('id', 'id', unique=True),
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    name: Mapped[Optional[str]] = mapped_column(String(255))
    type: Mapped[Optional[str]] = mapped_column(String(25))
    data: Mapped[Optional[bytes]] = mapped_column(MEDIUMBLOB)

    Compound: Mapped[List['Compound']] = relationship('Compound', back_populates='image')


class Metal(Base):
    """ORM model for the Metal table, representing a chemical metal element."""

    __tablename__ = 'Metal'
    __table_args__ = (
        Index('abreviation', 'abreviation', unique=True),
        Index('id', 'id', unique=True),
        Index('name', 'name', unique=True)
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    name: Mapped[str] = mapped_column(String(50))
    abreviation: Mapped[str] = mapped_column(String(20))

    Compound: Mapped[List['Compound']] = relationship('Compound', back_populates='metal')


class TreatmentScheme(Base):
    """ORM model for the TreatmentScheme table.

    Describes an experimental setup covering measurements of Control, DrugA,
    and DrugB conditions, including metadata about the operator, machine, and
    cell line used.
    """

    __tablename__ = 'TreatmentScheme'
    __table_args__ = (
        Index('id', 'id', unique=True),
        {'comment': 'Measurement of Control, DrugA, DrugB'}
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    date: Mapped[datetime.datetime] = mapped_column(DateTime)
    operator: Mapped[str] = mapped_column(String(255))
    machine: Mapped[str] = mapped_column(String(255))
    cell: Mapped[str] = mapped_column(String(255))
    protein_list: Mapped[dict] = mapped_column('protein list', JSON)

    Measurement: Mapped[List['Measurement']] = relationship('Measurement', back_populates='treatmentScheme')
    MeasurementComparisson: Mapped[List['MeasurementComparisson']] = relationship('MeasurementComparisson', back_populates='treatmentScheme')


class Compound(Base):
    """ORM model for the Compound table, representing a chemical compound used in experiments.

    Stores physicochemical properties, IC50 data, solubility information, and
    references to associated metal and image records.
    """

    __tablename__ = 'Compound'
    __table_args__ = (
        ForeignKeyConstraint(['image_id'], ['Image.id'], name='Compound_ibfk_2'),
        ForeignKeyConstraint(['metal_id'], ['Metal.id'], name='Compound_ibfk_1'),
        Index('id', 'id', unique=True),
        Index('image_id', 'image_id'),
        Index('metal_id', 'metal_id'),
        Index('name', 'name', unique=True)
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    code: Mapped[str] = mapped_column(String(25))
    name: Mapped[Optional[str]] = mapped_column(String(512))
    abbreviation: Mapped[Optional[str]] = mapped_column(String(100))
    image_id: Mapped[Optional[int]] = mapped_column(Integer)
    metal_id: Mapped[Optional[int]] = mapped_column(Integer)
    sum_formula: Mapped[Optional[str]] = mapped_column('sum formula', String(255))
    mw__g_mol_: Mapped[Optional[float]] = mapped_column('mw [g/mol]', Float)
    solubility__mM_: Mapped[Optional[float]] = mapped_column('solubility [mM]', Float)
    solvent_type: Mapped[Optional[str]] = mapped_column('solvent type', String(50))
    solvent_concentration__mg_mL_: Mapped[Optional[float]] = mapped_column('solvent concentration [mg/mL]', Float)
    ic50_value__µM_: Mapped[Optional[float]] = mapped_column('ic50 value [µM]', Float)
    ic50_value_uncertainty__µM_: Mapped[Optional[float]] = mapped_column('ic50 value uncertainty [µM]', Float)
    ic50_cell_line: Mapped[Optional[str]] = mapped_column('ic50 cell line', String(255))
    ic50_duration__h_: Mapped[Optional[float]] = mapped_column('ic50 duration [h]', Float)
    literature: Mapped[Optional[str]] = mapped_column(MEDIUMTEXT)
    comment: Mapped[Optional[str]] = mapped_column(MEDIUMTEXT)

    image: Mapped[Optional['Image']] = relationship('Image', back_populates='Compound')
    metal: Mapped[Optional['Metal']] = relationship('Metal', back_populates='Compound')
    Measurement: Mapped[List['Measurement']] = relationship('Measurement', back_populates='compound')


class Measurement(Base):
    """ORM model for the Measurement table, storing proteomics and proliferation data.

    Links a compound and a treatment scheme to cytoplasmic and nuclear extraction
    LFQ intensity data, additional metadata, and proliferation measurements.
    """

    __tablename__ = 'Measurement'
    __table_args__ = (
        ForeignKeyConstraint(['compound_id'], ['Compound.id'], name='Measurement_ibfk_1'),
        ForeignKeyConstraint(['treatmentScheme_id'], ['TreatmentScheme.id'], name='Measurement_ibfk_2'),
        Index('compound_id', 'compound_id'),
        Index('id', 'id', unique=True),
        Index('treatmentScheme_id', 'treatmentScheme_id')
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    date: Mapped[datetime.datetime] = mapped_column(DateTime)
    treatmentScheme_id: Mapped[int] = mapped_column(Integer)
    compound_id: Mapped[Optional[int]] = mapped_column(Integer)
    cyt_lfq_intensity: Mapped[Optional[dict]] = mapped_column(JSON)
    cyt_additional_data: Mapped[Optional[dict]] = mapped_column(JSON)
    ne_lfq_intensity: Mapped[Optional[dict]] = mapped_column(JSON)
    ne_additional_data: Mapped[Optional[dict]] = mapped_column(JSON)
    proliferation_data: Mapped[Optional[dict]] = mapped_column(JSON)

    compound: Mapped[Optional['Compound']] = relationship('Compound', back_populates='Measurement')
    treatmentScheme: Mapped['TreatmentScheme'] = relationship('TreatmentScheme', back_populates='Measurement')
    MeasurementComparisson: Mapped[List['MeasurementComparisson']] = relationship('MeasurementComparisson', foreign_keys='[MeasurementComparisson.control_id]', back_populates='control')
    MeasurementComparisson_: Mapped[List['MeasurementComparisson']] = relationship('MeasurementComparisson', foreign_keys='[MeasurementComparisson.drug_id]', back_populates='drug')


class MeasurementComparisson(Base):
    """ORM model for the MeasurementComparisson table.

    Represents a pairwise comparison between a control measurement and a drug
    measurement within the same treatment scheme, storing the resulting
    comparison data as JSON.
    """

    __tablename__ = 'MeasurementComparisson'
    __table_args__ = (
        ForeignKeyConstraint(['control_id'], ['Measurement.id'], name='MeasurementComparisson_ibfk_1'),
        ForeignKeyConstraint(['drug_id'], ['Measurement.id'], name='MeasurementComparisson_ibfk_3'),
        ForeignKeyConstraint(['treatmentScheme_id'], ['TreatmentScheme.id'], name='MeasurementComparisson_ibfk_2'),
        Index('control_id', 'control_id'),
        Index('drug_id', 'drug_id'),
        Index('id', 'id', unique=True),
        Index('treatmentScheme_id', 'treatmentScheme_id')
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    treatmentScheme_id: Mapped[int] = mapped_column(Integer)
    control_id: Mapped[int] = mapped_column(Integer)
    drug_id: Mapped[int] = mapped_column(Integer)
    data: Mapped[dict] = mapped_column(JSON)

    control: Mapped['Measurement'] = relationship('Measurement', foreign_keys=[control_id], back_populates='MeasurementComparisson')
    drug: Mapped['Measurement'] = relationship('Measurement', foreign_keys=[drug_id], back_populates='MeasurementComparisson_')
    treatmentScheme: Mapped['TreatmentScheme'] = relationship('TreatmentScheme', back_populates='MeasurementComparisson')
