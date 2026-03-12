import os
import time
import pandas as pd
from Bio import Entrez

# Configure Entrez
Entrez.email = "shahebazsajidkazi@gmail.com"   # REQUIRED by NCBI
Entrez.api_key = "2e466171cdb2f63cec7e2a6576ff829bdd09"  # optional but recommended

# All search terms you listed
search_terms = [
    "Coxsackievirus A21",
    "Coxsackievirus A21 oncolytic",
    "Coxsackievirus A21 virotherapy",
    "Coxsackievirus A21 cancer therapy",
    "CAVATAK / V937",
    "CAVATAK oncolytic",
    "V937 virotherapy",
    "CAVATAK cancer therapy",
    "Coxsackievirus B3",
    "Coxsackievirus B3 oncolytic",
    "CVB3 virotherapy",
    "Coxsackievirus B3 cancer therapy",
    "Coxsackievirus B5",
    "Coxsackievirus B5 oncolytic",
    "CVB5 virotherapy",
    "Coxsackievirus B5 cancer therapy",
    "Coxsackievirus A13",
    "Coxsackievirus A13 oncolytic",
    "CVA13 virotherapy",
    "Coxsackievirus A13 cancer therapy",
    "Poliovirus type 1",
    "poliovirus oncolytic",
    "poliovirus virotherapy",
    "poliovirus cancer therapy",
    "PVSRIPO",
    "PVSRIPO oncolytic",
    "PVSRIPO virotherapy",
    "PVSRIPO cancer therapy",
    "A133G mono-cre poliovirus",
    "A133G mono cre poliovirus oncolytic",
    "A133G poliovirus virotherapy",
    "A133G poliovirus cancer therapy",
    "Echovirus 7",
    "Echovirus 7 oncolytic",
    "Echovirus 7 virotherapy",
    "Echovirus 7 cancer therapy",
    "Rigvir",
    "Rigvir oncolytic",
    "Rigvir virotherapy",
    "Rigvir cancer therapy",
    "Seneca Valley virus",
    "Seneca Valley virus oncolytic",
    "Seneca Valley virus virotherapy",
    "Seneca Valley virus cancer therapy",
    "Senecavirus A",
    "Senecavirus A oncolytic",
    "Senecavirus A virotherapy",
    "Senecavirus A cancer therapy",
    "SVV-001",
    "SVV-001 oncolytic",
    "SVV-001 virotherapy",
    "SVV-001 cancer therapy",
    "NTX-010",
    "NTX-010 oncolytic",
    "NTX-010 virotherapy",
    "NTX-010 cancer therapy",
    "Mengovirus",
    "Mengovirus oncolytic",
    "Mengovirus virotherapy",
    "Mengovirus cancer therapy",
    "vMC24 Mengovirus",
    "vMC24 Mengovirus oncolytic",
    "vMC24 Mengovirus virotherapy",
    "vMC24 Mengovirus cancer therapy",
    "Encephalomyocarditis virus",
    "encephalomyocarditis virus oncolytic",
    "EMCV virotherapy",
    "encephalomyocarditis virus cancer therapy",
    "Engineered EMCV",
    "engineered EMCV oncolytic",
    "recombinant EMCV virotherapy",
    "EMCV cancer therapy",
    "Theiler’s murine encephalomyelitis virus",
    "Theilers murine encephalomyelitis virus oncolytic",
    "TMEV virotherapy",
    "TMEV cancer therapy",
    "Bovine enterovirus",
    "bovine enterovirus oncolytic",
    "bovine enterovirus virotherapy",
    "bovine enterovirus cancer therapy",
    "Human rhinovirus",
    "human rhinovirus oncolytic",
    "human rhinovirus virotherapy",
    "human rhinovirus cancer therapy"
]

def fetch_pubmed(term, retmax=10000):
    """Fetch PubMed records for a search term and return as DataFrame."""
    try:
        # Search
        search_handle = Entrez.esearch(db="pubmed", term=term, retmax=retmax)
        search_results = Entrez.read(search_handle)
        pmids = search_results["IdList"]
        if not pmids:
            return pd.DataFrame()
        
        # Fetch metadata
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
        return df
    
    except Exception as e:
        print(f"Error fetching {term}: {e}")
        return pd.DataFrame()

# Create output directory
os.makedirs("PubMed_Results", exist_ok=True)

all_dfs = []
for term in search_terms:
    print(f"Fetching: {term}")
    df = fetch_pubmed(term)
    if not df.empty:
        filename = os.path.join("PubMed_Results", f"{term.replace(' ', '_')}.xlsx")
        df.to_excel(filename, index=False)   # Save as Excel
        all_dfs.append(df)
    time.sleep(1)  # polite delay

# Merge and deduplicate
if all_dfs:
    master_df = pd.concat(all_dfs).drop_duplicates(subset=["PMID"])
    master_df.to_excel("Master_Picornaviridae.xlsx", index=False)   # Save master as Excel
    print("✅ Master_Picornaviridae.xlsx created successfully.")
else:
    print("⚠️ No data retrieved.")