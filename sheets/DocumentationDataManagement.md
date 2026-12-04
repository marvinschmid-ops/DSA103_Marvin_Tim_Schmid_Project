# Documentation and Data Management Plan
Template: Meredith C. Schuman · Filled in by: Marvin Schmid · Project: *Which leaf metabolites look like drugs?* (DSA103, HS2026)


Remember, data include metadata!

## Where do I store my files?
- **How and where are my files backed up and archived?**
  Working copy on my MacBook (`~/Documents/10_Projects/DSA/Project/DSA103_Project_MarvinSchmid`). Every committed version is pushed to a private GitHub repository (shared with Johannes and Merry), which is the off-site backup. The report source can additionally be kept in Overleaf (own version history).
- **How do you ensure that files are never without a backup?**
  At least two places at any time: local disk and the GitHub remote. I commit and push after every working session.
- **Long-term backup and archive?**
  The final submitted version is tagged in Git (`v1.0-submission`). The raw input data stay permanently archived by the authors on Dryad (doi:10.5061/dryad.zpc866tdn), so I only need to archive my code, outputs and report; for long-term archiving the repository could be deposited on Zenodo (DOI via GitHub integration).
- **Version control?**
  Git for code, documentation and report source; meaningful commit messages; generated LaTeX build files are excluded via `.gitignore`.

## How are my processes documented?
- **Data story (motivation, scope, research question, tests, references):** `report/main.tex` → `report/DataStory_MarvinSchmid.pdf`; overview in `README.md`.
- **Permissions to use/share data:** Dryad deposits are published under CC0 (public domain); source cited in README and report. The original R code is only included as reference and credited to the authors.
- **Exact protocols / materials:** the whole analysis is one script (`code/druglikeness_pipeline.py`) with a header describing inputs, steps and outputs; software and versions are fixed in `pyproject.toml` and listed in the README (Python 3.13, RDKit 2026.09.3, pandas, SciPy, Matplotlib). Choices that differ from the authors' R code (tie-breaking in `take_most_common`, use of RDKit instead of CDK) are written in the README and in code comments.

## How are the integrity and traceability of my data and analyses ensured?
- **Explicit and reproducible curation and analysis:** no manual editing – every step from raw files to figure and numbers is scripted; random steps (bootstrap) use a fixed seed (103); `uv sync` recreates the environment.
- **Integrity of raw data:** raw files sit in `data/raw/`, are set read-only (`chmod a-w`) and are never written by the script; outputs go only to `data/processed/` and `figures/`.
- **Current version / raw vs. processed:** folder names separate raw → processed → figures → report; Git history and tags show the current version; all numbers in the report come from `data/processed/results.json` and `family_summary.csv`.
- **Checks for mistakes:** my reconstruction is checked against the original workflow (same 3,364 unique SMILES and 2,779 compounds in eight families); all SMILES parse; the script is re-run from a clean state before submission. Feedback from classmates in class and from the instructors.
- **Reproducibility by others:** a fresh clone + `uv sync` + one command reproduces all outputs; tested in a clean environment before submission.

## How do you make your data and documentation FAIR?
- **Findable:** public sources cited with DOIs; repository with a descriptive README; could receive a DOI via Zenodo.
- **Accessible:** open formats (CSV, TSV, JSON, PDF, Markdown, LaTeX, Python) – no proprietary software needed.
- **Interoperable:** standard identifiers (SMILES, InChIKey), NPClassifier classes, standard descriptors (Lipinski, QED), column names documented.
- **Reusable:** clear provenance (Dryad → script → outputs), licence of the input data stated, environment pinned, code commented.

## How do you ensure compliance with CARE principles / equitable access and benefit-sharing?
- The leaf samples come from plant species of many countries (tropical samples from the Pierre Fabre library). A drug-discovery use of such natural-product data touches the **Nagoya Protocol** on access and benefit-sharing: any follow-up that develops a product from these compounds would need to check the origin of the material and share benefits with the providing countries and communities.
- My analysis is purely computational on published, open data, does not involve Indigenous or personal data, and credits the data creators; results are shared openly so they remain accessible to the countries of origin.
