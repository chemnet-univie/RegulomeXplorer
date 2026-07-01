"""
Pipeline script that uploads a UniProt protein list to the DAVID Bioinformatics
Web Service, retrieves a Functional Annotation Chart, and writes the results to
disk.

Workflow:
    1. Read configuration (email, protein file path, list name) from
       david_config.cfg.
    2. Authenticate against the DAVID SOAP endpoint.
    3. Upload the protein identifiers as a gene list.
    4. Restrict enrichment categories to GO Direct terms and KEGG pathways.
    5. Fetch the Functional Annotation Chart and save it as a TSV file.
    6. Write per-term gene-list text files and a gene-to-terms reverse-mapping
       table.

Outputs:
    functional_annotation_chart.tsv: Enrichment results from DAVID.
    term_gene_lists/: Directory containing one text file per enriched term.
    gene_to_terms.tsv: Reverse mapping of each gene to its associated terms.
"""
from suds.client import Client  # type: ignore
from pathlib import Path
import os
import pandas as pd
import configparser

from DavidConnector import DavidConnector

config_path: str = "./src/david_db/david_config.cfg"
# Read configuration from cfg file
config = configparser.ConfigParser()
if not config.read(config_path):
    raise RuntimeError(f"Could not read config file: {config_path}")

EMAIL = config["DAVID"]["EMAIL"]
PROTEIN_FILE = config["DAVID"]["PROTEIN_FILE"]
DAVID_LIST_NAME = config["DAVID"]["LIST_NAME"]

if not EMAIL or not PROTEIN_FILE:
    raise RuntimeError("Set EMAIL and PROTEIN_FILE in david_config.cfg")

ID_TYPE = "UNIPROT_ACCESSION"   # Identifier type used at DAVID
LIST_TYPE = 0                   # 0 = Gene List

WSDL_URL = (
    "https://davidbioinformatics.nih.gov/webservice/services/"
    "DAVIDWebService?wsdl"
)
ENDPOINT = (
    "https://davidbioinformatics.nih.gov/webservice/services/"
    "DAVIDWebService.DAVIDWebServiceHttpSoap11Endpoint/"
)

# ---------------------------------------------------------------------------
# Connect, authenticate, upload
# ---------------------------------------------------------------------------
print("Connecting to DAVID …")
client = Client(WSDL_URL)
client.wsdl.services[0].setlocation(ENDPOINT)

print("Authenticating as", EMAIL)
client.service.authenticate(EMAIL)

df = pd.read_csv(PROTEIN_FILE, header=None, names=["id"]) # read the protein file
PROTEINS = df["id"].astype(str).dropna().unique().tolist() # get the list of proteins

input_ids = ",".join(PROTEINS) # addList() expects a comma-separated string
print(f"Uploading {len(PROTEINS)} proteins …")

status = client.service.addList(input_ids, ID_TYPE, DAVID_LIST_NAME, LIST_TYPE)
print("Server response:", status) #1.0 means success, 0.0 means failure, 0.8 means 80% match

# After authentication and upload, restrict categories and fetch Functional Annotation Chart
print("Setting categories to GO_DIRECT + KEGG_PATHWAY …")
category_str = "GOTERM_BP_DIRECT,GOTERM_CC_DIRECT,GOTERM_MF_DIRECT,KEGG_PATHWAY"
client.service.setCategories(category_str)

# ---------------------------------------------------------------------------
# Fetch Functional Annotation Chart
# ---------------------------------------------------------------------------
THRESHOLD = 0.05   # EASE/P-value cut-off
COUNT_CUT = 2      # Minimum gene count per term
print("Requesting Functional Annotation Chart …")
chart_report = client.service.getChartReport(THRESHOLD, COUNT_CUT)
print("Chart rows returned:", len(chart_report))

out_file = "functional_annotation_chart.tsv"
with open(out_file, "w", encoding="utf-8") as fh:
    # Header with the exact order requested by the user
    fh.write("Category\tTerm\tRT\tGenes\tCount\t%\tp.Value\tBenjamini\tFDR\n")
    for rec in chart_report:
        row = [
            rec.categoryName,                 # Category
            rec.termName,                     # Term
            str(rec.listTotals),              # RT (interpreted as List Total)
            rec.geneIds,                      # Genes (comma-separated)
            str(rec.listHits),                # Count
            str(rec.percent),                # %
            str(rec.ease),                    # p.Value
            str(rec.benjamini),               # Benjamini
            str(rec.afdr),                    # FDR
        ]
        fh.write("\t".join(row) + "\n")
print("Saved Functional Annotation Chart →", out_file)

# ---------------------------------------------------------------------------
# Produce helper outputs: 1) per-term gene list files, 2) a gene→terms table
# ---------------------------------------------------------------------------
term_dir = Path("term_gene_lists")
term_dir.mkdir(exist_ok=True)

gene_to_terms: dict[str, set[str]] = {}

for rec in chart_report:
    term_label = f"{rec.categoryName}_{rec.termName}".replace(" ", "_").replace("/", "-")
    genes = rec.geneIds.split(",")
    # Write one file per term containing its genes
    with open(term_dir / f"{term_label}.txt", "w", encoding="utf-8") as f_term:
        f_term.write("\n".join(genes))

    # Build gene➔terms reverse mapping (just in case we need protein function mapping)
    for g in genes:
        gene_to_terms.setdefault(g, set()).add(rec.termName)

# Write reverse mapping table
mapping_file = "gene_to_terms.tsv"
with open(mapping_file, "w", encoding="utf-8") as fh:
    fh.write("Gene\tTerms\n")
    for gene, terms in gene_to_terms.items():
        fh.write(f"{gene}\t{','.join(sorted(terms))}\n")
print("Generated per-term gene lists in", term_dir, "and mapping table →", mapping_file)
print("Finished")
