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
os.makedirs("PubMed_Herpesviridae", exist_ok=True)
log_file = open("PubMed_Herpesviridae/log.txt", "w", encoding="utf-8")

# Full search term list
search_terms = [
    "HSV-1","HSV-1 oncolytic","HSV-1 virotherapy","HSV-1 cancer therapy",
    "HSV-2","HSV-2 oncolytic","HSV-2 virotherapy","HSV-2 cancer therapy",
    "HF10","HF10 oncolytic","HF10 virotherapy","HF10 cancer therapy",
    "Bovine herpesvirus 4","Bovine herpesvirus 4 oncolytic","Bovine herpesvirus 4 virotherapy","Bovine herpesvirus 4 cancer therapy",
    "Herpesvirus saimiri","Herpesvirus saimiri oncolytic","Herpesvirus saimiri virotherapy","Herpesvirus saimiri cancer therapy",
    "Marek's disease virus","Mareks disease virus oncolytic","Mareks disease virus virotherapy","Mareks disease virus cancer therapy",
    "Felid herpesvirus 1","Felid herpesvirus 1 oncolytic","Felid herpesvirus 1 virotherapy","Felid herpesvirus 1 cancer therapy",
    "Canid alphaherpesvirus 1","Canid alphaherpesvirus 1 oncolytic","Canid alphaherpesvirus 1 virotherapy","Canid alphaherpesvirus 1 cancer therapy",
    "dlsptk HSV","dlsptk HSV oncolytic","dlsptk HSV virotherapy","dlsptk HSV cancer therapy",
    "HSV-1716","HSV-1716 oncolytic","HSV-1716 virotherapy","HSV-1716 cancer therapy",
    "Seprehvir","Seprehvir oncolytic","Seprehvir virotherapy","Seprehvir cancer therapy",
    "G207","G207 oncolytic","G207 virotherapy","G207 cancer therapy",
    "G47Δ","G47Δ oncolytic","G47Δ virotherapy","G47Δ cancer therapy",
    "Teserpaturev","Teserpaturev oncolytic","Teserpaturev virotherapy","Teserpaturev cancer therapy",
    "Delytact","Delytact oncolytic","Delytact virotherapy","Delytact cancer therapy",
    "NV1020","NV1020 oncolytic","NV1020 virotherapy","NV1020 cancer therapy",
    "R7020","R7020 oncolytic","R7020 virotherapy","R7020 cancer therapy",
    "T-VEC","T-VEC oncolytic","T-VEC virotherapy","T-VEC cancer therapy",
    "Imlygic","Imlygic oncolytic","Imlygic virotherapy","Imlygic cancer therapy",
    "M002","M002 oncolytic","M002 virotherapy","M002 cancer therapy",
    "M032","M032 oncolytic","M032 virotherapy","M032 cancer therapy",
    "rQNestin34.5","rQNestin34.5 oncolytic","rQNestin34.5 virotherapy","rQNestin34.5 cancer therapy",
    "C134","C134 oncolytic","C134 virotherapy","C134 cancer therapy",
    "RP1","RP1 oncolytic","RP1 virotherapy","RP1 cancer therapy",
    "RP2","RP2 oncolytic","RP2 virotherapy","RP2 cancer therapy",
    "RP3","RP3 oncolytic","RP3 virotherapy","RP3 cancer therapy",
    "ONCR-177","ONCR-177 oncolytic","ONCR-177 virotherapy","ONCR-177 cancer therapy",
    "OH2","OH2 oncolytic","OH2 virotherapy","OH2 cancer therapy",
    "BS001","BS001 oncolytic","BS001 virotherapy","BS001 cancer therapy",
    "T3011","T3011 oncolytic","T3011 virotherapy","T3011 cancer therapy",
    "CAN-2409","CAN-2409 oncolytic","CAN-2409 virotherapy","CAN-2409 cancer therapy",
    "G47Δ-mIL12","G47Δ-mIL12 oncolytic","G47Δ-mIL12 virotherapy","G47Δ-mIL12 cancer therapy"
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
        filename = os.path.join("PubMed_Herpesviridae", f"{safe_filename(original_term)}.xlsx")
        df.to_excel(filename, index=False)
        all_dfs.append(df)
    time.sleep(1)

# Merge and deduplicate
if all_dfs:
    master_df = pd.concat(all_dfs).drop_duplicates(subset=["PMID"])
    master_file = os.path.join("PubMed_Herpesviridae", "Master_Herpesviridae.xlsx")
    master_df.to_excel(master_file, index=False)
    log_file.write("Master_Herpesviridae.xlsx created successfully\n")
else:
    log_file.write("No data retrieved\n")

# Close the log file
log_file.close()

print("✅ Script completed. Individual Excel files are in PubMed_Herpesviridae, and Master_Herpesviridae.xlsx has been created.")