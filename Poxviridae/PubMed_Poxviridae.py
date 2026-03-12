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
os.makedirs("PubMed_Poxviridae", exist_ok=True)
log_file = open("PubMed_Poxviridae/log.txt", "w", encoding="utf-8")

# Full search term list
search_terms = [
    "Vaccinia virus","Vaccinia virus oncolytic","Vaccinia virus virotherapy","Vaccinia virus cancer therapy",
    "Vaccinia virus Western Reserve","Vaccinia virus Western Reserve oncolytic","Vaccinia virus Western Reserve virotherapy","Vaccinia virus Western Reserve cancer therapy",
    "Vaccinia virus Lister strain","Vaccinia virus Lister oncolytic","Vaccinia virus Lister virotherapy","Vaccinia virus Lister cancer therapy",
    "Vaccinia virus Wyeth strain","Vaccinia virus Wyeth oncolytic","Vaccinia virus Wyeth virotherapy","Vaccinia virus Wyeth cancer therapy",
    "Vaccinia virus Copenhagen strain","Vaccinia virus Copenhagen oncolytic","Vaccinia virus Copenhagen virotherapy","Vaccinia virus Copenhagen cancer therapy",
    "Myxoma virus","Myxoma virus oncolytic","Myxoma virus virotherapy","Myxoma virus cancer therapy",
    "MYXV","MYXV oncolytic","MYXV virotherapy","MYXV cancer therapy",
    "Yaba-like disease virus","Yaba-like disease virus oncolytic","Yaba-like disease virus virotherapy","Yaba-like disease virus cancer therapy",
    "YLDV","YLDV oncolytic","YLDV virotherapy","YLDV cancer therapy",
    "Raccoonpox virus","Raccoonpox virus oncolytic","Raccoonpox virus virotherapy","Raccoonpox virus cancer therapy",
    "Swinepox virus","Swinepox virus oncolytic","Swinepox virus virotherapy","Swinepox virus cancer therapy",
    "Fowlpox virus","Fowlpox virus oncolytic","Fowlpox virus virotherapy","Fowlpox virus cancer therapy",
    "FWPV","FWPV oncolytic","FWPV virotherapy","FWPV cancer therapy",
    "Canarypox virus","Canarypox virus oncolytic","Canarypox virus virotherapy","Canarypox virus cancer therapy",
    "CNPV","CNPV oncolytic","CNPV virotherapy","CNPV cancer therapy",
    "Capripox virus","Capripox virus oncolytic","Capripox virus virotherapy","Capripox virus cancer therapy",
    "JX-594","JX-594 oncolytic","JX-594 virotherapy","JX-594 cancer therapy",
    "Pexa-Vec","Pexa-Vec oncolytic","Pexa-Vec virotherapy","Pexa-Vec cancer therapy",
    "Pexastimogene devacirepvec","Pexastimogene devacirepvec oncolytic","Pexastimogene devacirepvec virotherapy","Pexastimogene devacirepvec cancer therapy",
    "GL-ONC1","GL-ONC1 oncolytic","GL-ONC1 virotherapy","GL-ONC1 cancer therapy",
    "GLV-1h68","GLV-1h68 oncolytic","GLV-1h68 virotherapy","GLV-1h68 cancer therapy",
    "Olvi-Vec","Olvi-Vec oncolytic","Olvi-Vec virotherapy","Olvi-Vec cancer therapy",
    "vvDD vaccinia virus","vvDD oncolytic","vvDD virotherapy","vvDD cancer therapy",
    "TG6002","TG6002 oncolytic","TG6002 virotherapy","TG6002 cancer therapy",
    "CF33","CF33 oncolytic","CF33 virotherapy","CF33 cancer therapy",
    "CF33-hNIS","CF33-hNIS oncolytic","CF33-hNIS virotherapy","CF33-hNIS cancer therapy",
    "CF33-hNIS-antiPDL1","CF33-hNIS-antiPDL1 oncolytic","CF33-hNIS-antiPDL1 virotherapy","CF33-hNIS-antiPDL1 cancer therapy",
    "MYXV-M135KO","MYXV-M135KO oncolytic","MYXV-M135KO virotherapy","MYXV-M135KO cancer therapy",
    "ALVAC","ALVAC oncolytic","ALVAC virotherapy","ALVAC cancer therapy",
    "NYVAC","NYVAC oncolytic","NYVAC virotherapy","NYVAC cancer therapy",
    "V-VET1","V-VET1 oncolytic","V-VET1 virotherapy","V-VET1 cancer therapy"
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
        filename = os.path.join("PubMed_Poxviridae", f"{safe_filename(original_term)}.xlsx")
        df.to_excel(filename, index=False)
        all_dfs.append(df)
    time.sleep(1)

# Merge and deduplicate
if all_dfs:
    master_df = pd.concat(all_dfs).drop_duplicates(subset=["PMID"])
    master_file = os.path.join("PubMed_Poxviridae", "Master_Poxviridae.xlsx")
    master_df.to_excel(master_file, index=False)
    log_file.write("Master_Poxviridae.xlsx created successfully\n")
else:
    log_file.write("No data retrieved\n")

# Close the log file
log_file.close()

print("✅ Script completed. Individual Excel files are in PubMed_Poxviridae, and Master_Poxviridae.xlsx has been created.")