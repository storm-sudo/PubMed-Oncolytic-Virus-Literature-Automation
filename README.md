README – PubMed Oncolytic Virus Literature Automation

📌 Overview
This project consists of 17 automation scripts designed to systematically download literature results from PubMed for specific sets of oncolytic virus search terms. Each script targets a different virus family or group (e.g., Paramyxoviridae, Reoviridae, Flaviviridae, etc.) and follows the same workflow:
- Query PubMed for each search term in the family/group.
- Download all available metadata for matching publications:
- PMID
- Title
- Abstract
- Authors
- Affiliations
- Journal
- Year
- DOI
- Keywords
- MeSH terms
- Publication types
- Export results into Excel files (.xlsx) named exactly after the search term for traceability.
- Merge all individual Excel files into one master dataset per family/group.
- Deduplicate publications using PMID as the unique identifier so that overlapping results across search terms are retained only once.
- Save the master dataset (e.g., Master_Paramyxoviridae.xlsx) while keeping all individual Excel files preserved separately.

⚙️ How It Works
Each script is structured around the following steps:

1. Setup
- Uses Biopython’s Entrez module to connect to PubMed.
- Configures an email and optional API key for authenticated requests.
- Creates an output folder for each virus family/group (e.g., PubMed_Paramyxoviridae).

2. Search Terms
- Each script contains a list of search terms relevant to the virus family/group.
- Example: For Orthomyxoviridae, terms include
Influenza A ΔNS1 oncolytic, PR8 ΔNS1 virotherapy, etc.

3. PubMed Query
- For each search term:
- Performs an Entrez search to retrieve all PMIDs.
- Fetches metadata in XML format.
- Extracts structured fields (PMID, title, abstract, authors, etc.).
- Converts results into a Pandas DataFrame.

4. Export Individual Files
- Each DataFrame is saved as an Excel file (.xlsx) named exactly after the search term.
- Example: Influenza A DeltaNS1 oncolytic.xlsx.

5. Merge & Deduplicate
- All DataFrames are concatenated into one master dataset.
- Duplicate entries are removed using PMID.
- The final dataset is saved as a master Excel file:
- Example: Master_Orthomyxoviridae.xlsx.

6. Logging
- Each script maintains a log file documenting:
- Number of records retrieved per search term.
- Errors (if any).
- Confirmation of master file creation.

📂 Outputs
For each virus family/group, you will find:
- Individual Excel files: One per search term.
- Master Excel file: Deduplicated dataset combining all search terms.
- Log file: Records of retrieval counts and process status.

✅ Virus Families Covered
The 17 automation scripts cover the following groups:
- Poxviridae
- Paramyxoviridae
- Reoviridae
- Parvoviridae
- Togaviridae / Alphavirus
- Orthomyxoviridae
- Flaviviridae
- Coronaviridae
- Nodaviridae
- Birnaviridae
- Bunyaviridae / Phenuiviridae
- Arenaviridae
- Animal Oncolytic Viruses (miscellaneous group)
- (and others as defined in your runs, each with its own dedicated script and master file)

🚀 Usage
- Run the script for the desired virus family/group.
- Wait for PubMed queries to complete (scripts include polite delays to respect server limits).
- Check the output folder:
- Individual .xlsx files for each search term.
- A master .xlsx file with deduplicated results.
- A log file for traceability.

🎯 Purpose
These automations provide:
- Traceability: Each search term has its own file.
- Comprehensiveness: Master files combine all results.
- Clean datasets: Deduplication ensures no repeated publications.
- Ease of analysis: Excel format allows direct use in downstream workflows (data mining, literature reviews, meta-analysis).
