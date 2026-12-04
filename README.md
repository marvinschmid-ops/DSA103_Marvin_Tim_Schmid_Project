# Which leaf metabolites look like drugs?
**DSA103 Advanced Chemical Data Science – small project (HS2026)** · Marvin Schmid · due 04.12.2026, 23:59

Python analysis of the tropical leaf metabolome data of Walker et al. (2023): every annotated metabolite
is scored for drug-likeness (Lipinski rule of five, QED) and the eight metabolite families are compared.

**Result in one sentence:** alkaloids are the most drug-like family (median QED 0.61), terpenoids – 55 % of all
compounds – reach only 0.40, and passing the rule of five alone does not make a compound drug-like (fatty acids).

---

## Repository structure

| Path | Content | Status |
|---|---|---|
| `README.md` | this overview: data sources, how to run, documentation | |
| `pyproject.toml` | Python environment (uv) | |
| `data/raw/dryad_walker2023/` | **raw data, read-only, never modified** (Dryad, doi:10.5061/dryad.zpc866tdn) | input |
| `data/raw/zenodo_walker2023_rcode/` | the authors' R scripts that the pipeline re-implements (reference only, not run) | input |
| `code/druglikeness_pipeline.py` | **the whole analysis** – one commented script, raw data → table → stats → figure | code |
| `data/processed/` | generated outputs (compound table, family summary, `results.json`) | generated |
| `figures/fig1_druglikeness.pdf/.png` | the data-story figure | generated |
| `report/` | **data story in LaTeX** (`main.tex`, `references.bib`, `figures/`) – synced with Overleaf | deliverable 3 |
| `report/DataStory_MarvinSchmid.pdf` | compiled one-page data story (+ references page) | deliverable 3 |
| `report/DataStory_MarvinSchmid_Word.docx/.pdf` | same data story in the official Word template (`DataStoryTemplate.docx`) | deliverable 3 (alternative) |
| `sheets/ReadingScientificPapers.md` | reading notes on Walker et al. (2023) | deliverable 1 |
| `sheets/DocumentationDataManagement.md` | documentation & data management plan | deliverable 2 |
| `course_material/` | original assignment templates and blackboard photo (unchanged) | reference |

## Data sources & metadata

| File | Source | What it is |
|---|---|---|
| `mtbs_tropical_annotations.tsv` | Walker (2023) Dryad, doi:10.5061/dryad.zpc866tdn | candidate structure annotations per LC-MS feature (SMILES, InChIKey, NPClassifier pathway/superclass/class) for 457 tropical species |
| `mtbs_tropical_gnps.tsv` | same | GNPS molecular-network table: links each feature (`cluster index`) to a network component (`componentindex`) |
| `README_dryad.md` | same | the authors' metadata/README for all Dryad files |
| `*.R` | R code shipped with the Dryad/Zenodo deposit | `load_pf_anns.R`, `compile_mtbs.R`, `derive_chemistry.R`, `take_most_common.R`, `main_chemical_properties.R` |

Raw tropical metabolomics data: doi:10.25345/C59J97 (MassIVE). Licence of the Dryad deposit: CC0.

## How to run

```bash
uv sync                                         # create the environment from pyproject.toml
uv run python code/druglikeness_pipeline.py     # < 1 min; writes data/processed/ and figures/
```
Without uv: `pip install pandas numpy scipy matplotlib rdkit` and `python code/druglikeness_pipeline.py`.
Tested with Python 3.13, pandas 3.0.5, numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2, RDKit 2026.09.3.

## Analysis steps (what the script does)

1. **Load** annotations and the GNPS network table exactly as `load_pf_anns.R`.
2. **Rebuild Walker's metabolite table** (Python port of their R pipeline):
   most common annotation per feature → per network component (unclustered features `CI = -1` removed) →
   family label (`my_class`) from NPClassifier pathway, overridden by superclass keywords
   (alkaloid, terpenoid, flavonoid, coumarin, lignan; same order as `compile_mtbs.R`) →
   one row per unique SMILES → keep Walker's eight families.
   *Check:* 27,029 annotated features → 3,778 components with structure → 3,364 unique SMILES →
   **2,779 compounds** in the eight families, identical to the counts of the original workflow.
   For partial ties in `take_most_common` (R's choice is implementation-dependent) the alphabetically first value is taken.
3. **Drug-likeness (RDKit):** MW, Crippen LogP, H-bond donors/acceptors, TPSA, QED (Bickerton et al. 2012);
   Ro5 pass = ≤ 1 violation (Lipinski et al. 1997). All 2,779 SMILES parsed.
4. **Statistics:** Kruskal–Wallis test of QED across families, ε² effect size,
   bootstrap 95 % CI (2,000 resamples, seed 103) of each family's median QED.
5. **Outputs:** `data/processed/*.csv`, `results.json`, `figures/fig1_druglikeness.*`.

## Report / Overleaf

`report/` is a self-contained Overleaf project (layout copied from `DataStoryTemplate.docx`: A4, margins
2.5/2.5/2.5/2.0 cm, EB Garamond 11 pt, line spacing 1.1, headings 13 pt). Compiles with pdfLaTeX or XeLaTeX.
After re-running the script copy the new figure: `cp figures/fig1_druglikeness.pdf report/figures/`.

## Use of AI
An AI assistant (Claude, Anthropic) was used to help with coding and as writing support, turning my key words
into raw drafts of the texts. I reviewed, checked and edited all code and text. All numbers in the data story
come from `data/processed/results.json` and `family_summary.csv`.

## References
- Walker TWN et al. (2023) Leaf metabolic traits reveal hidden dimensions of plant form and function. *Sci. Adv.* 9, eadi4029. doi:10.1126/sciadv.adi4029
- Lipinski CA et al. (1997) *Adv. Drug Deliv. Rev.* 23, 3–25. doi:10.1016/S0169-409X(96)00423-1
- Bickerton GR et al. (2012) Quantifying the chemical beauty of drugs. *Nat. Chem.* 4, 90–98. doi:10.1038/nchem.1243
