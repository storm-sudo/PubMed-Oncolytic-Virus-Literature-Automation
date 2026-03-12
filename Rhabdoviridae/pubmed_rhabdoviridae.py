import os
import time
import pandas as pd
from Bio import Entrez
import urllib.error

# Configure Entrez
Entrez.email = "shahebazsajidkazi@gmail.com"   # REQUIRED
Entrez.api_key = "2e466171cdb2f63cec7e2a6576ff829bdd09"  # optional but recommended

# Output directories
os.makedirs("PubMed_Rhabdoviridae", exist_ok=True)
log_file = open("PubMed_Rhabdoviridae/log.txt", "w", encoding="utf-8")

# Rhabdoviridae search terms (original names for Excel files)
search_terms = [
    "VSV Indiana strain",
    "VSV Indiana strain oncolytic",
    "VSV Indiana strain virotherapy",
    "VSV Indiana strain cancer therapy",
    "Vesicular stomatitis virus Indiana strain",
    "Vesicular stomatitis virus Indiana strain oncolytic",
    "Vesicular stomatitis virus Indiana strain virotherapy",
    "Vesicular stomatitis virus Indiana strain cancer therapy",
    "Maraba virus",
    "Maraba virus oncolytic",
    "Maraba virus virotherapy",
    "Maraba virus cancer therapy",
    "Maraba virus MG1",
    "Maraba MG1 oncolytic",
    "Maraba MG1 virotherapy",
    "Maraba MG1 cancer therapy",
    "Maraba MG1-MAGEA3",
    "Maraba MG1-MAGEA3 oncolytic",
    "Maraba MG1-MAGEA3 virotherapy",
    "Maraba MG1-MAGEA3 cancer therapy",
    "VSV-ΔM51",
    "VSV-ΔM51 oncolytic",
    "VSV-ΔM51 virotherapy",
    "VSV-ΔM51 cancer therapy",
    "VSV-IFNβ",
    "VSV-IFNβ oncolytic",
    "VSV-IFNβ virotherapy",
    "VSV-IFNβ cancer therapy",
    "VSV-hIFNβ-NIS",
    "VSV-hIFNβ-NIS oncolytic",
    "VSV-hIFNβ-NIS virotherapy",
    "VSV-hIFNβ-NIS cancer therapy",
    "VSV-p53wt",
    "VSV-p53wt oncolytic",
    "VSV-p53wt virotherapy",
    "VSV-p53wt cancer therapy",
    "VSV-FC2",
    "VSV-FC2 oncolytic",
    "VSV-FC2 virotherapy",
    "VSV-FC2 cancer therapy",
    "VSV-FAST",
    "VSV-FAST oncolytic",
    "VSV-FAST virotherapy",
    "VSV-FAST cancer therapy",
    "VSV-NDV chimera",
    "VSV-NDV chimera oncolytic",
    "VSV-NDV chimera virotherapy",
    "VSV-NDV chimera cancer therapy"
]

# Normalization function
def normalize_term(term: str) -> str:
    return (term.replace("Δ", "Delta")
                .replace("β", "beta")
                .replace("-", " ")
                .replace("/", " ")
                .strip())

def fetch_pubmed(term, retmax=10000):
    """Fetch PubMed records for a search term and return as DataFrame."""
    try:
        search_handle = Entrez.esearch(db="pubmed", term=term, retmax=retmax)
        search_results = Entrez.read(search_handle)
        pmids = search_results["IdList"]
        if not pmids:
            log_file.write(f"{term}: No results found\n")
            return pd.DataFrame()

        fetch_handle = Entrez.efetch(db="pubmed", id=",".join(pmids), rettype="xml")
        records = Entrez.read(fetch_handle)

        rows = []
        for article in records["PubmedArticle"]:
            medline = article["MedlineCitation"]
            pmid = str(medline["PMID"])
            art = medline["Article"]
            title = str(art.get("ArticleTitle", ""))
            abstract = " ".join([str(x) for x in art.get("Abstract", {}).get("AbstractText", [])])
            authors = "; ".join([f"{a.get('ForeName','')} {a.get('LastName','')}" for a in art.get("AuthorList", [])])
            affiliations = "; ".join([str(aff.get("Affiliation","")) for a in art.get("AuthorList", []) for aff in a.get("AffiliationInfo", [])])
            journal = str(art["Journal"]["Title"])
            year = str(art["Journal"]["JournalIssue"]["PubDate"].get("Year", ""))
            doi = ""
            for id in art.get("ELocationID", []):
                if id.attributes.get("EIdType") == "doi":
                    doi = str(id)
            keywords = "; ".join([str(k) for k in medline.get("KeywordList", [])])
            mesh = "; ".join([str(m["DescriptorName"]) for m in medline.get("MeshHeadingList", [])])
            pub_types = "; ".join([str(pt) for pt in art.get("PublicationTypeList", [])])

            rows.append([pmid, title, abstract, authors, affiliations, journal, year, doi, keywords, mesh, pub_types])

        df = pd.DataFrame(rows, columns=["PMID","Title","Abstract","Authors","Affiliations","Journal","Year","DOI","Keywords","MeSH","PublicationTypes"])
        log_file.write(f"{term}: Retrieved {len(df)} records\n")
        return df

    except urllib.error.HTTPError as e:
        log_file.write(f"{term}: HTTP error {e}\n")
        return pd.DataFrame()
    except Exception as e:
        log_file.write(f"{term}: Error {e}\n")
        return pd.DataFrame()

# Main loop
all_dfs = []
for original_term in search_terms:
    clean_term = normalize_term(original_term)
    print(f"Fetching: {original_term} (normalized: {clean_term})")
    df = fetch_pubmed(clean_term)
    if not df.empty:
        filename = os.path.join("PubMed_Rhabdoviridae", f"{original_term.replace(' ', '_')}.xlsx")
        df.to_excel(filename, index=False)   # Save as Excel
        all_dfs.append(df)
    time.sleep(1)  # polite delay

# Merge and deduplicate
if all_dfs:
    master_df = pd.concat(all_dfs).drop_duplicates(subset=["PMID"])
    master_df.to_excel("Master_Rhabdoviridae.xlsx", index=False)   # Save master as Excel
    log_file.write("Master_Rhabdoviridae.xlsx created successfully\n")
else:
    log_file.write("No data retrieved\n")

log_file.close()