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
os.makedirs("PubMed_Adenoviridae", exist_ok=True)
log_file = open("PubMed_Adenoviridae/log.txt", "w", encoding="utf-8")

# Adenoviridae search terms (full list)
search_terms = [
    "Human adenovirus type 2","Human adenovirus type 2 oncolytic","Human adenovirus type 2 virotherapy","Human adenovirus type 2 cancer therapy",
    "Human adenovirus type 5","Human adenovirus type 5 oncolytic","Human adenovirus type 5 virotherapy","Human adenovirus type 5 cancer therapy",
    "Canine adenovirus 1","Canine adenovirus 1 oncolytic","Canine adenovirus 1 virotherapy","Canine adenovirus 1 cancer therapy",
    "Canine adenovirus 2","Canine adenovirus 2 oncolytic","Canine adenovirus 2 virotherapy","Canine adenovirus 2 cancer therapy",
    "Avian adenovirus","Avian adenovirus oncolytic","Avian adenovirus virotherapy","Avian adenovirus cancer therapy",
    "CELO virus","CELO virus oncolytic","CELO virus virotherapy","CELO virus cancer therapy",
    "Onyx-015","Onyx-015 oncolytic","Onyx-015 virotherapy","Onyx-015 cancer therapy",
    "dl1520 adenovirus","dl1520 adenovirus oncolytic","dl1520 adenovirus virotherapy","dl1520 adenovirus cancer therapy",
    "H101","H101 oncolytic","H101 virotherapy","H101 cancer therapy",
    "Oncorine","Oncorine oncolytic","Oncorine virotherapy","Oncorine cancer therapy",
    "ONCOS-102","ONCOS-102 oncolytic","ONCOS-102 virotherapy","ONCOS-102 cancer therapy",
    "Ad5/3-D24-GMCSF","Ad5/3-D24-GMCSF oncolytic","Ad5/3-D24-GMCSF virotherapy","Ad5/3-D24-GMCSF cancer therapy",
    "TILT-123","TILT-123 oncolytic","TILT-123 virotherapy","TILT-123 cancer therapy",
    "Igrelimogene litadenorepvec","Igrelimogene litadenorepvec oncolytic","Igrelimogene litadenorepvec virotherapy","Igrelimogene litadenorepvec cancer therapy",
    "DNX-2401","DNX-2401 oncolytic","DNX-2401 virotherapy","DNX-2401 cancer therapy",
    "Tasadenoturev","Tasadenoturev oncolytic","Tasadenoturev virotherapy","Tasadenoturev cancer therapy",
    "LOAd703","LOAd703 oncolytic","LOAd703 virotherapy","LOAd703 cancer therapy",
    "CG0070","CG0070 oncolytic","CG0070 virotherapy","CG0070 cancer therapy",
    "Cretostimogene grenadenorepvec","Cretostimogene grenadenorepvec oncolytic","Cretostimogene grenadenorepvec virotherapy","Cretostimogene grenadenorepvec cancer therapy",
    "VCN-01","VCN-01 oncolytic","VCN-01 virotherapy","VCN-01 cancer therapy",
    "OBP-301","OBP-301 oncolytic","OBP-301 virotherapy","OBP-301 cancer therapy",
    "Telomelysin","Telomelysin oncolytic","Telomelysin virotherapy","Telomelysin cancer therapy",
    "OBP-702","OBP-702 oncolytic","OBP-702 virotherapy","OBP-702 cancer therapy",
    "ColoAd1","ColoAd1 oncolytic","ColoAd1 virotherapy","ColoAd1 cancer therapy",
    "Enadenotucirev","Enadenotucirev oncolytic","Enadenotucirev virotherapy","Enadenotucirev cancer therapy",
    "Ad5/35 chimeric adenovirus","Ad5/35 chimeric adenovirus oncolytic","Ad5/35 chimeric adenovirus virotherapy","Ad5/35 chimeric adenovirus cancer therapy",
    "AdΔ24 adenovirus","AdΔ24 adenovirus oncolytic","AdΔ24 adenovirus virotherapy","AdΔ24 adenovirus cancer therapy",
    "Binary adenovirus system","Binary adenovirus system oncolytic","Binary adenovirus system virotherapy","Binary adenovirus system cancer therapy",
    "CRAd-S-pk7","CRAd-S-pk7 oncolytic","CRAd-S-pk7 virotherapy","CRAd-S-pk7 cancer therapy",
    "Ad5-yCD/mutTKSR39rep-ADP","Ad5-yCD/mutTKSR39rep-ADP oncolytic","Ad5-yCD/mutTKSR39rep-ADP virotherapy","Ad5-yCD/mutTKSR39rep-ADP cancer therapy",
    "Canine CRAd adenovirus","Canine CRAd adenovirus oncolytic","Canine CRAd adenovirus virotherapy","Canine CRAd adenovirus cancer therapy"
]

def normalize_term(term: str) -> str:
    return (term.replace("Δ", "Delta")
                .replace("β", "beta")
                .replace("-", " ")
                .replace("/", " ")
                .strip())

def safe_filename(term: str) -> str:
    # Replace unsafe characters with underscores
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

            df = pd.DataFrame(rows, columns=[
            "PMID","Title","Abstract","Authors","Affiliations",
            "Journal","Year","DOI","Keywords","MeSH","PublicationTypes"
        ])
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
        filename = os.path.join("PubMed_Adenoviridae", f"{safe_filename(original_term)}.xlsx")
        df.to_excel(filename, index=False)   # Save each dataset as Excel
        all_dfs.append(df)
    time.sleep(1)  # polite delay between queries

# Merge and deduplicate
if all_dfs:
    master_df = pd.concat(all_dfs).drop_duplicates(subset=["PMID"])
    master_file = os.path.join("PubMed_Adenoviridae", "Master_Adenoviridae.xlsx")
    master_df.to_excel(master_file, index=False)   # Save master as Excel
    log_file.write("Master_Adenoviridae.xlsx created successfully\n")
else:
    log_file.write("No data retrieved\n")

log_file.close()