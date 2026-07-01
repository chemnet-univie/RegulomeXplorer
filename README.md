# RegulomeXplorer

A database and interactive web application for analysing drug candidates through mass spectrometry proteomics data.

## Overview

RegulomeXplorer enables the analysis and visualization of quantitative proteomics data with sub-cellular resolution. 
Raw MaxQuant output files are imported into a MySQL database, and the **RegulomeExplorer** Dash web app lets researchers explore how each compound reshapes the proteome across two subcellular fractions — cytoplasm (CYT) and nuclear extraction (NE) — relative to a vehicle control.

**Key capabilities:**

- Differential expression analysis via **limma** (R/Bioconductor) or **SAM**
- GO term and KEGG pathway enrichment through the **DAVID** Bioinformatics web service
- Interactive **regulome plots**: GO/KEGG terms positioned in CYT × NE fold-change space as bubble charts
- Volcano plots with protein-level search and highlight
- Proteome overview table with per-fraction significance flags and LFQ means
- "Extreme proteins" detection (completely absent in one condition)
- Per-protein LFQ intensity box plots for direct condition comparison
- Filesystem-backed caching so expensive database and DAVID queries run only once per session

---

## Architecture

```
src/
├── apps/
│   ├── regulome_dash_app.py      # App entry point (Dash + Gunicorn)
│   ├── RegulomeExplorer.py       # Core orchestrator: loading, processing, plotting
│   └── ui/
│       ├── layouts/              # Dash layouts (main + regulome tabs)
│       └── callbacks/            # Dash callbacks (main + regulome)
├── analysis/
│   ├── limma_in_r.py             # limma eBayes via rpy2
│   └── sam_in_r.py / sam.py      # SAM analysis
├── data_objects/
│   ├── RegulomeData.py           # Core data container (proteins, LFQ, significance)
│   ├── RegulomeTerm.py           # GO/KEGG term with aggregated fold-change values
│   ├── CompareData.py            # Per-fraction data + statistical results
│   └── ExtremeProteine.py        # Proteins absent in one condition
├── david_db/
│   └── DavidConnector.py         # SOAP client for DAVID Bioinformatics web service
├── metalo_db/
│   ├── db_models.py              # SQLAlchemy ORM (Metal, Compound, Measurement, …)
│   ├── DatabaseManager.py        # Session management + query helpers
│   └── db_initialization.py      # Seed compounds data
├── io_utils/
│   └── MetaloFileReader.py       # MaxQuant protein-groups file parser
└── metalo_db_data_import.py      # CLI script to import a dataset file into the DB
```

---

## Installation

RegulomeXplorer uses a fully pinned Conda environment that bundles Python 3.11, R 4.3, all Bioconductor packages (limma, siggenes, …), and all Python dependencies.

```bash
conda env create -f environment.yml
conda activate py311_regex
```

---

## Configuration

### Database

The app connects to a MySQL database. The connection string is configured in [src/metalo_db/DatabaseManager.py](src/metalo_db/DatabaseManager.py):

```python
engine = create_engine(
    "mysql+pymysql://<user>:<password>@<host>/<database_name>"
)
```

The database name can be set via the `database_name` environment variable:

```bash
export database_name=db_xy
```

On first connection to an empty database, seed data (metals and the curated compound library) is inserted automatically.

### DAVID API

Enrichment queries require a registered DAVID account. Create the config file at `src/david_db/david_config.cfg`:

```ini
[DAVID]
EMAIL = your.email@example.com
```

---

## Running the app

**Development** (auto-reloads, debug toolbar available):

```bash
cd /path/to/metalo
conda activate py311_metalo
python src/apps/regulome_dash_app.py
```

The app is served at `http://127.0.0.1:8055/RegulomeExplorer/`.

**Production** (Gunicorn behind Nginx):

```bash
gunicorn --workers 4 --bind 0.0.0.0:8055 \
    "apps.regulome_dash_app:server"
```

The Nginx location block must proxy `/RegulomeExplorer/` to the Gunicorn socket/port (the app's `requests_pathname_prefix` and `routes_pathname_prefix` are both set to `/RegulomeExplorer/`).

---

## Importing data

MaxQuant protein-groups files can be imported into the database with:

```bash
python src/metalo_db_data_import.py
```

Edit the `filepath` variable at the bottom of the script to point to your data file, or call `import_dataset` programmatically:

```python
from metalo_db_data_import import import_dataset
import_dataset("your_db_name", "./data/220802_SMM_Breastcancer_P17_T002.txt")
```

The importer:
1. Parses protein identifiers and per-treatment LFQ intensity columns from the MaxQuant output
2. Creates a `TreatmentScheme` record (date, cell line, operator, machine)
3. Attaches a `Measurement` for each treatment including CYT and NE LFQ intensity arrays
4. Automatically matches compound codes to existing `Compound` entries in the database

---

## Analysis pipeline

For each selected treatment-scheme / measurement pair the app:

1. Loads LFQ intensities for the control and treatment conditions from the database (or a flat file)
2. Runs **limma eBayes** (via R/rpy2) on both the CYT and NE fractions to compute log₂ fold changes, p-values, and BH-adjusted p-values
3. Identifies significantly changed proteins (FDR < 0.05 by default)
4. Submits the union of CYT + NE significant UniProt IDs to the **DAVID** web service to obtain GO term and KEGG pathway annotations
5. Builds `RegulomeTerm` objects that aggregate per-fraction fold-change values across all member proteins
6. Populates the regulome bubble charts, volcano plots, and data tables in the UI

Results are cached on disk so steps 1–5 run only once per unique (scheme, measurement) pair during the lifetime of the server process.

---

## Project structure (top level)

| Path | Description |
|---|---|
| `src/` | All application source code |
| `data/` | Input data files and compound images |
| `output/` | Generated significant protein lists and TSV exports |
| `cache-directory/` | Runtime filesystem cache (cleared on restart) |
| `environment.yml` | Pinned Conda environment |
| `LICENSE.txt` | License |
