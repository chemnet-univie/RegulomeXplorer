# DAVID Web-Service Demo Pipeline

This repository shows how to upload a protein list to the
[DAVID](https://david.ncifcrf.gov/) Web-Service, restrict the analysis to
GO Direct terms + KEGG pathways, and download the Functional Annotation Chart
plus helper files.

## Quick start

```bash
# 1. clone repo and enter it
# git clone … && cd …

# 2. create & activate a virtual environment (Python ≥ 3.8)
python -m venv venv
source venv/bin/activate

# 3. install dependencies
pip install -r draft/requirements.txt

# 4. adjust draft/ex_variables.env with your DAVID e-mail and protein file
# (a demo list is already provided)

# 5. run the pipeline
python draft/try_david.py
```

## Configuration (`draft/ex_variables.env`)
```
DAVID_EMAIL=you@example.org            # registered at DAVID website
PROTEIN_FILE=/absolute/path/to/proteins.txt  # one UniProt ID per line
DAVID_LIST_NAME=my_list                # label shown in DAVID UI
```

## Outputs
After a successful run you will see:

* `functional_annotation_chart.tsv`   — trimmed chart (with FDR column)
* `term_gene_lists/`   — one *.txt* per enriched term containing its proteins
* `gene_to_terms.tsv`   — reverse map: each protein → its terms

These files are **ignored** by Git (see `.gitignore`).

## Files of interest

| Path | Purpose |
|------|---------|
| `draft/david_pipeline.py` | main script |
| `draft/protein_list_demo.txt` | demo list (421 UniProt IDs) |
| `draft/requirements.txt` | `pandas`, `suds-py3`, `python-dotenv` |
