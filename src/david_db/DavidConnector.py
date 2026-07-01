"""Provides a connector class for interacting with the DAVID Bioinformatics Web Service.

Handles SSL certificate setup, authentication, gene list submission, and retrieval
of functional annotation chart data from the DAVID knowledgebase.
"""

import os, re, ssl, warnings
import configparser
import certifi
from suds.client import Client
import requests
import urllib3

class DavidConnector:
    """Connects to the DAVID Bioinformatics Web Service and retrieves GO/KEGG annotations.

    The DAVID server uses a certificate issued by "HydrantID Server CA O1" (IdenTrust).
    This intermediate CA is not included in the certifi bundle, so a combined CA bundle
    is built from certifi plus the intermediate cert stored alongside this file.
    """

    _THIS_DIR = os.path.dirname(os.path.abspath(__file__))
    _INTERMEDIATE_CA = os.path.join(_THIS_DIR, "hydrantid_intermediate_ca.pem")
    _CA_BUNDLE = os.path.join(_THIS_DIR, "david_ca_bundle.pem")

    # Build the combined CA bundle once at class definition time
    if not os.path.exists(_CA_BUNDLE):
        with open(_CA_BUNDLE, 'wb') as _f:
            with open(certifi.where(), 'rb') as _c:
                _f.write(_c.read())
            with open(_INTERMEDIATE_CA, 'rb') as _i:
                _f.write(_i.read())

    # Tell the ssl module and requests/urllib3 to use this bundle
    os.environ.setdefault('REQUESTS_CA_BUNDLE', _CA_BUNDLE)
    os.environ.setdefault('SSL_CERT_FILE', _CA_BUNDLE)

    # static variables for DAVID Web Service
    # WSDL_URL and ENDPOINT are used to connect to the DAVID Web Service
    # ID_TYPE is the type of identifier used in DAVID (e.g., UniProt accession)
    # LIST_TYPE is the type of list (0 = Gene List)
    # CATEGORY_STR is a comma-separated string of categories to be used in the analysis

    WSDL_URL = (
        "https://davidbioinformatics.nih.gov/webservice/services/"
        "DAVIDWebService?wsdl"
    )
    ENDPOINT = (
        "https://davidbioinformatics.nih.gov/webservice/services/"
        "DAVIDWebService.DAVIDWebServiceHttpSoap11Endpoint/"
    )
    ID_TYPE = "UNIPROT_ACCESSION"   # Identifier type used at DAVID
    LIST_TYPE = 0                   # 0 = Gene List
    CATEGORY_STR = "GOTERM_BP_DIRECT,GOTERM_CC_DIRECT,GOTERM_MF_DIRECT,KEGG_PATHWAY"

    def __init__(self,
                 threshold: float = 0.05,
                 count_cut: int = 2,
                 config_path: str = "./src/david_db/david_config.cfg"):
        """Opens a connection to the DAVID API and authenticates with the configured email.

        Reads the user email from a config file, initialises the SOAP client, and
        authenticates against the DAVID Web Service endpoint.

        Args:
            threshold: EASE/P-value cut-off for the Functional Annotation Chart.
            count_cut: Minimum number of genes required in a category to be included
                in the report.
            config_path: Path to the INI-style config file. Must contain a [DAVID]
                section with an EMAIL key used for API authentication.

        Raises:
            RuntimeError: If the config file cannot be read or the EMAIL key is missing.
        """
        # Read configuration from cfg file
        config = configparser.ConfigParser()
        if not config.read(config_path):
            raise RuntimeError(f"Could not read config file: {config_path}")
        # EMAIL is the email address used to authenticate with the DAVID Web Service
        try:
            self.email = config["DAVID"]["EMAIL"]
        except KeyError:
            raise RuntimeError(f"Set EMAIL in {config_path}")
        # THRESHOLD is the EASE/P-value cut-off for the Functional Annotation Chart
        self.threshold = threshold
        # COUNT_CUT is the minimum number of genes in a term to be included in the report
        self.count_cut = count_cut
        self.client = Client(self.WSDL_URL)
        self.client.wsdl.services[0].setlocation(self.ENDPOINT)
        self.client.service.authenticate(self.email)
        david_version = self.get_knowledgebase_version()
        print(f"DAVID knowledgebase version (info from website): {david_version}")

    @staticmethod
    def get_knowledgebase_version() -> str:
        """Scrapes the DAVID homepage for the current knowledgebase version string.

        Returns:
            The version string found on the DAVID homepage (e.g. "v2026_1"), or
            "unknown" if the version cannot be determined.
        """
        url = "https://davidbioinformatics.nih.gov/home.jsp"
        try:
            r = requests.get(url, verify=DavidConnector._CA_BUNDLE, timeout=10)
            r.raise_for_status()
            # The homepage lists multiple KB versions; the first one with a version
            # tag is the current release (e.g. 'DAVID Knowledgebase v2026_1').
            match = re.search(r'DAVID Knowledgebase (v[\w]+)', r.text)
            return match.group(1) if match else "unknown"
        except Exception as e:
            print(f"WARNING: Could not fetch DAVID knowledgebase version: {e}")
            return "unknown"

    def getGOTermReport(self, proteins: list[str]) -> dict[str, list[dict]]:
        """Uploads a protein list to DAVID and retrieves a functional annotation report.

        Submits the given UniProt accession list to DAVID, runs the functional
        annotation chart analysis across the configured categories, and parses the
        result into a structured dictionary.

        Args:
            proteins: List of UniProt accession strings to submit to DAVID.

        Returns:
            A dictionary mapping each DAVID category name (e.g. "GOTERM_BP_DIRECT",
            "KEGG_PATHWAY") to a list of term dictionaries. Each term dictionary
            contains:
                - "code": The term identifier (e.g. "GO:0005829" or "hsa03010").
                - "name": The human-readable term name (e.g. "cytosol" or "Ribosome").
                - "proteins": List of gene/protein ID strings associated with the term.

        Raises:
            ValueError: If the provided protein list is empty.
            RuntimeError: If DAVID's addList call returns a failure status.
        """
        if not proteins:
            raise ValueError("Protein list is empty.")
        input_ids = ",".join(proteins)
        status = self.client.service.addList(input_ids, self.ID_TYPE, 'protein_list', self.LIST_TYPE)
        if status == 0.0:
            raise RuntimeError("DAVID addList failed (0.0 returned)")

        self.client.service.setCategories(self.CATEGORY_STR)
        chart_report = self.client.service.getChartReport(self.threshold, self.count_cut)
        # Build category -> list of proteins mapping
        category_dict = {}
        for rec in chart_report:
            category = rec.categoryName
            if 'GOTERM' in category:
                split_token = '~' # e.g. 'GO:0005829~cytosol'
            else:
                # KEGG_PATHWAY
                split_token = ":" # e.g. 'hsa03010:Ribosome'
            term = rec.termName.split(split_token)
            term_code = term[0] if len(term) > 0 else ""
            term_name = term[1] if len(term) > 1 else ""
            protein_ids = rec.geneIds.split(", ") if rec.geneIds else []
            if category not in category_dict:
                category_dict[category] = []
            terms_list = category_dict[category]

            termdict = {}
            termdict['code'] = term_code
            termdict['name'] = term_name
            termdict['proteins'] = protein_ids
            terms_list.append(termdict)
        # Convert sets to lists
        return category_dict
