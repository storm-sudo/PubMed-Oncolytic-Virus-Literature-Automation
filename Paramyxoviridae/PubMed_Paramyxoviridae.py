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
os.makedirs("PubMed_Paramyxoviridae", exist_ok=True)
log_file = open("PubMed_Paramyxoviridae/log.txt", "w", encoding="utf-8")

# Full search term list
search_terms = [
    "NDV oncolytic","NDV virotherapy","NDV cancer therapy",
    "NDV HRX oncolytic","NDV HRX virotherapy","NDV HRX cancer therapy",
    "NDV MTH-68/H oncolytic","NDV MTH-68/H virotherapy","NDV MTH-68/H cancer therapy",
    "NDV PV701 oncolytic","NDV PV701 virotherapy","NDV PV701 cancer therapy",
    "NDV 73-T oncolytic","NDV 73-T virotherapy","NDV 73-T cancer therapy",
    "NDV Ulster oncolytic","NDV Ulster virotherapy","NDV Ulster cancer therapy",
    "NDV Hitchner B1 oncolytic","NDV Hitchner B1 virotherapy","NDV Hitchner B1 cancer therapy",
    "Sendai virus oncolytic","Sendai virus virotherapy","Sendai virus cancer therapy",
    "SeV oncolytic","SeV virotherapy","SeV cancer therapy",
    "Measles virus oncolytic","Measles virus virotherapy","Measles virus cancer therapy",
    "Measles virus Edmonston strain oncolytic","Measles virus Edmonston virotherapy","Measles virus Edmonston cancer therapy",
    "Canine distemper virus oncolytic","Canine distemper virus virotherapy","Canine distemper virus cancer therapy",
    "CDV Snyder Hill oncolytic","CDV Snyder Hill virotherapy","CDV Snyder Hill cancer therapy",
    "CDV Onderstepoort oncolytic","CDV Onderstepoort virotherapy","CDV Onderstepoort cancer therapy",
    "CDV Lederle attenuated oncolytic","CDV Lederle attenuated virotherapy","CDV Lederle attenuated cancer therapy",
    "MV-CEA oncolytic","MV-CEA virotherapy","MV-CEA cancer therapy",
    "MV-NIS oncolytic","MV-NIS virotherapy","MV-NIS cancer therapy",
    "MV-s-NAP oncolytic","MV-s-NAP virotherapy","MV-s-NAP cancer therapy",
    "MV-antiCD20 oncolytic","MV-antiCD20 virotherapy","MV-antiCD20 cancer therapy",
    "MV-antiEGFRvIII oncolytic","MV-antiEGFRvIII virotherapy","MV-antiEGFRvIII cancer therapy",
    "NDV-HUJ oncolytic","NDV-HUJ virotherapy","NDV-HUJ cancer therapy",
    "rNDV-B1 oncolytic","rNDV-B1 virotherapy","rNDV-B1 cancer therapy",
    "NDV-F3aa oncolytic","NDV-F3aa virotherapy","NDV-F3aa cancer therapy",
    "NDV-IL2 oncolytic","NDV-IL2 virotherapy","NDV-IL2 cancer therapy",
    "NDV-GM-CSF oncolytic","NDV-GM-CSF virotherapy","NDV-GM-CSF cancer therapy",
    "SeV armed variants oncolytic","SeV armed variants virotherapy","SeV armed variants cancer therapy",
    "rCDV-GFP oncolytic","rCDV-GFP virotherapy","rCDV-GFP cancer therapy",
    "rCDV-CD20 oncolytic","rCDV-CD20 virotherapy","rCDV-CD20 cancer therapy",
    "CDV reverse genetics constructs oncolytic","CDV reverse genetics constructs virotherapy","CDV reverse genetics constructs cancer therapy"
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
        filename = os.path.join("PubMed_Paramyxoviridae", f"{safe_filename(original_term)}.xlsx")
        df.to_excel(filename, index=False)
        all_dfs.append(df)
    time.sleep(1)

# Merge and deduplicate
if all_dfs:
    master_df = pd.concat(all_dfs).drop_duplicates(subset=["PMID"])
    master_file = os.path.join("PubMed_Paramyxoviridae", "Master_Paramyxoviridae.xlsx")
    master_df.to_excel(master_file, index=False)
    log_file.write("Master_Paramyxoviridae.xlsx created successfully\n")
else:
    log_file.write("No data retrieved\n")

# Close the log file
log_file.close()

print("✅ Script completed. Individual Excel files are in PubMed_Paramyxoviridae, and Master_Paramyxoviridae.xlsx has been created.")