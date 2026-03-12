import os
import time
import re
import pandas as pd
from Bio import Entrez
import urllib.error
import socket

# Configure Entrez
Entrez.email = "shahebazsajidkazi@gmail.com"   # REQUIRED
Entrez.api_key = "2e466171cdb2f63cec7e2a6576ff829bdd09"  # optional but recommended

# Add timeout so requests don't hang forever
socket.setdefaulttimeout(30)

# Output directories
os.makedirs("PubMed_Parvoviridae", exist_ok=True)
log_file = open("PubMed_Parvoviridae/log.txt", "w", encoding="utf-8")

# Full search term list
search_terms = [
    "H-1PV oncolytic","H-1PV virotherapy","H-1PV cancer therapy",
    "ParvOryx oncolytic","ParvOryx virotherapy","ParvOryx cancer therapy",
    "MVM oncolytic","MVM virotherapy","MVM cancer therapy",
    "LuIII parvovirus oncolytic","LuIII parvovirus virotherapy","LuIII parvovirus cancer therapy",
    "Feline panleukopenia virus oncolytic","Feline panleukopenia virus virotherapy","Feline panleukopenia virus cancer therapy",
    "FPV oncolytic","FPV virotherapy","FPV cancer therapy",
    "Canine parvovirus oncolytic","Canine parvovirus virotherapy","Canine parvovirus cancer therapy",
    "CPV oncolytic","CPV virotherapy","CPV cancer therapy",
    "Porcine parvovirus oncolytic","Porcine parvovirus virotherapy","Porcine parvovirus cancer therapy",
    "PPV oncolytic","PPV virotherapy","PPV cancer therapy",
    "Aleutian mink disease parvovirus oncolytic","Aleutian mink disease parvovirus virotherapy","Aleutian mink disease parvovirus cancer therapy",
    "AMDV oncolytic","AMDV virotherapy","AMDV cancer therapy",
    "H-1PV armed variants oncolytic","H-1PV armed variants virotherapy","H-1PV armed variants cancer therapy",
    "AAV pseudotyped oncolytic constructs oncolytic","AAV pseudotyped oncolytic constructs virotherapy","AAV pseudotyped oncolytic constructs cancer therapy"
]

def normalize_term(term: str) -> str:
    return (term.replace("Δ", "Delta")
                .replace("β", "beta")
                .replace("-", " ")
                .replace("/", " ")
                .strip())

def safe_filename(term: str) -> str:
    return re.sub(r'[\\/*?:"<>|]', "_", term)

def fetch_pubmed(term, batch_size=200):
    """Fetch PubMed records for a search term in batches and return as DataFrame."""
    try:
        search_handle = Entrez.esearch(db="pubmed", term=f'"{term}"', retmax=100000)
        search_results = Entrez.read(search_handle)
        pmids = search_results["IdList"]
        total = len(pmids)
        if not pmids:
            log_file.write(f"{term}: No results found\n")
            return pd.DataFrame()

        print(f"{term}: found {total} PMIDs")
        rows = []

        for start in range(0, total, batch_size):
            end = min(start + batch_size, total)
            batch_pmids = pmids[start:end]
            print(f"Fetching {term}: records {start+1}–{end}")

            fetch_handle = Entrez.efetch(db="pubmed", id=",".join(batch_pmids), rettype="xml")
            records = Entrez.read(fetch_handle)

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

            time.sleep(0.5)  # polite delay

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
        filename = os.path.join("PubMed_Parvoviridae", f"{safe_filename(original_term)}.xlsx")
        df.to_excel(filename, index=False)
        all_dfs.append(df)
    time.sleep(1)

# Merge and deduplicate
if all_dfs:
    master_df = pd.concat(all_dfs).drop_duplicates(subset=["PMID"])
    master_file = os.path.join("PubMed_Parvoviridae", "Master_Parvoviridae.xlsx")
    master_df.to_excel(master_file, index=False)
    log_file.write("Master_Parvoviridae.xlsx created successfully\n")
else:
    log_file.write("No data retrieved\n")

# Close the log file
log_file.close()

print("✅ Script completed. Individual Excel files are in PubMed_Parvoviridae, and Master_Parvoviridae.xlsx has been created.")