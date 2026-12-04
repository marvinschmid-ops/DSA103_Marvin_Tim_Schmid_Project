# Data from Leaf metabolic traits reveal hidden dimensions of plant form and function
---

R code and datasets to support the findings of the associated manuscript. 

In brief, an observational study of leaf metabolome data taken from samples of tropical (N = 457) and temperate (N = 339) plant species located in situ within their natural geographical distributions.

Tropical and temperate metabolomics data were assembled from two existing datasets (see DOIs below). Both were acquired using tandem liquid chromatography mass spectrometry, but sample collection and metabolomics analysis differed between tropical and temperate samples. This Dryad submission contains flat pre-processed feature tables, associated metabolite annotations and metabolite chemical properties - for further context and raw data, see below and supporting publications.

Tropical and temperate plant functional trait data were derived from the open TRY database (see below for supporting publication). Raw data were processed to remove outliers/unreliable observations. Categorical variables were summarised at the species level by taking the most common value for a species. Numeric data were summarised at the species level vey taking species level means and gap filling missing values using a taxonomically informed approach. See Methods of the associated manuscript for further details.

We also visualised global tropical and temperate species occurrences using processed GBIF data (see manuscript for details). These were assembled from two GBIF API calls (see below for DOIs), which are available for download on the GBIF system but not reproduced here.


## Sharing/Access information

# Metabolomics data sources:
* Manuscript describing raw/annotation data sources for the tropical metabolomics dataset - http://doi.org/10.25345/C59J97
* Temperate metabolomics GNPS run (raw data, feature table, metabolite annotation) - https://gnps.ucsd.edu/ProteoSAFe/status.jsp?task=32bb23eb0e0b475da0336f6f84254d05

# GBIF DOIs (not present on this Dryad submission):
* Tropical GBIF download DOI - http://doi.org/10.15468/dl.824a9z
* Temperate GBIF download DOI - http://doi.org/10.15468/dl.6wappm

# ChemGPS data (not present on this Dryad submission):
* Downloaded "chemgps.txt" file from a query to the ChemGPS system (http://chemgps.bmc.uu.se/batchelor/queue/submit) with smiles codes of all unique metabolites (i.e., row-bound version of pfChem+edChem objects resulting from data processing pipeline)

An OSF project illustrating a functional directory structure for all files/R code is available here - http://doi.org/10.17605/OSF.IO/YZR4C


## Description of the data and file structure

Missing values are always NA. Data relating to tropical and temperate species contain "tropical" or "temperate" in the filename, respectively. Data sourced from the TRY database contain "try" in the filename.

Data files in this submission are input files for the processing R pipeline (see below). To repeat the analysis, please assemble the folder structure as follows (note some folders are empty because they are populated during the processing pipeline):

.
├── analysis_r_code
│   ├── main_chemical_properties.R
│   ├── main_hypervolume_sims_FTs.R
│   ├── main_hypervolume_sims_MTs.R
│   ├── main_metabolic_traits.R
│   ├── main_trait_comparison.R
│   ├── main_traits.R
│   ├── supp_phylo_biplots.R
│   ├── supp_subset_pca_simulations.R
│   └── supp_traits_genus.R
├── data
│   ├── chem_gps [empty; place file from call to ChemGPS system]
│   ├── gbif [empty; place files from call to GBIF]
│   ├── hv_permutations [empty; filled by analysis]
│   ├── interactive
│   │   ├── ed_problem_gbif_lat.csv
│   │   ├── pf_problem_gbif_lat.csv
│   │   └── plant_list_species.csv
│   ├── raw
│   │   ├── mtbs_temperate_annotations.tsv
│   │   ├── mtbs_temperate_feature_table.csv
│   │   ├── mtbs_temperate_gnps.tsv
│   │   ├── mtbs_temperate_metadata.txt
│   │   ├── mtbs_tropical_annotations.tsv
│   │   ├── mtbs_tropical_gnps.tsv
│   │   ├── mtbs_tropical_leaf_feature_table.csv
│   │   ├── try_cats.csv
│   │   ├── try_nums_bhpmf_miss.csv
│   │   ├── try_nums_original.csv
│   │   └── try_species.csv
│   ├── temperate_lat_lon.csv
│   └── tropical_lat_lon.csv
├── drake_plan.R
├── functions
│   ├── getN.R
│   ├── gridCov.R
│   ├── make_arrows.R
│   ├── mm2in.R
│   ├── nullmodel.R
│   ├── ordinate_traits.R
│   ├── subselect.data.R
│   └── subset_try_genus.R
├── interactive_r_code
│   ├── cluster_calculate_hulls_FTs.R
│   ├── collate_gbif.R
│   └── query_gbif.R
├── packages.R
├── plots
│   ├── chemistry [empty; filled by analysis]
│   ├── classical_traits [empty; filled by analysis]
│   ├── metabolic_traits [empty; filled by analysis]
│   ├── si_figures [empty; filled by analysis]
│   └── trait_comparison [empty; filled by analysis]
├── r_code
│   ├── apply_mice.R
│   ├── build_tree.R
│   ├── clean_phylo.R
│   ├── clean_species.R
│   ├── compile_lat_lon.R
│   ├── compile_mtbs.R
│   ├── derive_chemistry.R
│   ├── filter_species.R
│   ├── load_ed_anns.R
│   ├── load_ed_samples.R
│   ├── load_pf_anns.R
│   ├── load_pf_samples.R
│   ├── populate_chemistry.R
│   ├── query_gbif_names.R
│   ├── subset_try.R
│   └── take_most_common.R
└── submitted_analysis.Rproj


## Detailed file information

# File name: try_species.csv
1. Number variables: 8
2. Number observations: 46905 (species)
3. Variable list:
	* submitted_name: Genus/species name in original dataset
	* accepted_name: Genus/species name confirmed by the Plant List
	* gni_uuid: unique species ID
	* score: name assignment score (0-1)
	* genus: genus
	* family: family
	* order: order
	* group: group

# File name: try_nums_original.csv
1. Number variables: 8 (traits)
2. Number observations: 46905 (species)
3. Variable list:
	* leaf_area: total leaf area (mm2)
	* leaf_C: leaf carbon content (mg/g)
	* leaf_N: leaf nitrogen content (mg/g)
	* leaf_P: leaf phosphorus content (mg/g)
	* plant_height: total plant height (m)
	* seed_mass: total seed mass (mg)
	* SLA: specific leaf area (mm2/mg)
	* stem_density: stem specific density (mg/mm3)
4. Notes: cleaned species means with no gap filling

# File name: try_nums_bhpmf_miss.csv
1. Number variables: 8 (traits)
2. Number observations: 46905 (species)
3. Variable list:
	* leaf_area: total leaf area (mm2)
	* leaf_C: leaf carbon content (mg/g)
	* leaf_N: leaf nitrogen content (mg/g)
	* leaf_P: leaf phosphorus content (mg/g)
	* plant_height: total plant height (m)
	* seed_mass: total seed mass (mg)
	* SLA: specific leaf area (mm2/mg)
	* stem_density: stem specific density (mg/mm3)
4. Notes: cleaned species means with gap filling for missing values

# File name: try_cats.csv
1. Number variables: 5 (traits)
2. Number observations: 46905 (species)
3. Variable list:
	* group: angiosperms, gymnosperms
	* growth_form: tree, shrub, herb, graminoid, fern, moss, herb/shrub, shrub/tree, herb/shrub/tree
	* leaf_type: broadleaved, needleleaved, without leaves, scale-shaped, microphylle, scale-shaped/needleleaved
	* woodiness: woody, non-woody, non-woody/woody
	* phenology: evergreen, deciduous, deciduous/evergreen

# File name: mtbs_temperate_metadata.txt
1. Number variables: 3
2. Number observations: 554 (samples)
3. Variable list:
	* filename: sample name identifier (corresponds with column names in mtbs_temperate_feature_table.csv)
	* species: plant Genus_species
	* genus: plant genus

# File name: mtbs_temperate_feature_table.csv
1. Number variables: 557 (metadata plus samples)
2. Number observations: 47700 (all MS features)
3. Variable list:
	* row.ID: unique row identifiers from mass spectrometer (MS)
	* row.m.z: MS feature mass/charge ratio
	* row.retention-time: MS feature retention time
	* [others]: sample peak areas (columns) for each unique MS feature (rows)

# File name: mtbs_temperate_annotations.tsv
1. Number variables: 8
2. Number observations: 22057 (annotated MS features)
3. Variable list:
	* feature_id: ID for matching to MS feature (row.ID column in mtbs_temperate_feature_table.csv)
	* component_index: component index ID, used to link to annotated metabolite to GNPS component ID column (componentindex column in mtbs_temperate_gnps.tsv)
	* libname: quality of annotation (MS1 or ISDB)
	* structure_inchikey: annotated metabolite InChIKey
	* structure_smiles: annotated metabolite smiles
	* structure_molecular_formula: annotate metabolite molecular formula
	* structure_taxonomy_npclassifier_01pathway: annotated metabolite NP classifier assigned pathway
	* structure_taxonomy_npclassifier_02superclass: annotated metabolite NP classifier assigned superclass
	* structure_taxonomy_npclassifier_03class: annotated metabolite NP classifier assigned class

# File name: mtbs_temperate_gnps.tsv
1. Number variables: 1
2. Number observations: 47700 (all MS features)
3. Variable list:
	* componentindex: GNPS molecular network derived unique identifier, used to collapse similar features into consensus metabolites (clusters)

# File name: mtbs_tropical_leaf_feature_table.csv
1. Number variables: 472 (samples)
2. Number observations: 64001 (MS features)
3. Variable list:
	* [all]: sample peak areas (columns) for each unique MS feature (rows)

# File name: mtbs_tropical_annotations.tsv
1. Number variables: 8
2. Number observations: 44982 (annotated MS features)
3. Variable list:
	* feature_id: ID for matching to MS feature (row number in mtbs_tropical_leaf_feature_table.csv)
	* component_index: component index ID, used to link to annotated metabolite to GNPS component ID column (componentindex column in mtbs_tropical_gnps.tsv)
	* libname: quality of annotation (MS1 or ISDB)
	* structure_inchikey: annotated metabolite InChIKey
	* structure_smiles: annotated metabolite smiles
	* structure_molecular_formula: annotate metabolite molecular formula
	* structure_taxonomy_npclassifier_01pathway: annotated metabolite NP classifier assigned pathway
	* structure_taxonomy_npclassifier_02superclass: annotated metabolite NP classifier assigned superclass
	* structure_taxonomy_npclassifier_03class: annotated metabolite NP classifier assigned class

# File name: mtbs_tropical_gnps.tsv
1. Number variables: 1
2. Number observations: 47700 (all MS features)
3. Variable list:
	* cluster index: ID for matching to MS feature (row number in mtbs_tropical_leaf_feature_table.csv)
	* componentindex: GNPS molecular network derived unique identifier, used to collapse similar features into consensus metabolites (clusters)

# File name: ed_problem_gbif_lat.csv
1. Number variables: 3
2. Number observations: 4
3. Variable list:
	* latitude: latitude
	* high_low: binary code specifying type of issue (internal)
	* cutoff: cut-off for issue (internal)
4. Notes: dataset is not biologically meaningful, but is used by data workflow to filter out GBIF occurrences with problems. Follow pipeline for details.

# File name: pf_problem_gbif_lat.csv
1. Number variables: 3
2. Number observations: 20
3. Variable list:
	* latitude: latitude
	* high_low: binary code specifying type of issue (internal)
	* cutoff: cut-off for issue (internal)
4. Notes: dataset is not biologically meaningful, but is used by data workflow to filter out GBIF occurrences with problems. Follow pipeline for details.

# File name: plant_list_species.csv
1. Number variables: 2
2. Number observations: 268
3. Variable list:
	* submitted_name: Genus/species name in original dataset
	* tpl_name: species name from The Plant List, only present when distinct from submitted name
4. Notes: dataset is not biologically meaningful, but is used by data workflow to correct species name discrepancies. Follow pipeline for details.


## Detailed processing code/pipeline

* Main data workflow is implemented using "drake_plan.R" make file, assuming folder structure is set up as specified above. All processing scripts are called upon internally
* R packages - packages.R
* Automatic processing R scripts (called by make file) - apply_mice.R, build_tree.R, clean_phylo.R, clean_species.R, compile_lat_lon.R, compile_mtbs.R, derive_chemistry.R, filter_species.R, load_ed_anns.R, load_ed_samples.R, load_pf_anns.R, load_pf_samples.R, populate_chemistry.R, query_gbif_names.R, subset_try.R, take_most_common.R
* Interactive processing R scripts (run manually to perform data analysis - see manuscript) - cluster_calculate_hulls_FTs.R, collate_gbif.R, query_gbif.R
* Data analysis R scripts - main_chemical_properties.R, main_hypervolume_sims_FTs.R, main_hypervolume_sims_MTs.R, main_metabolic_traits.R, main_trait_comparison.R, main_traits.R, supp_phylo_biplots.R, supp_subset_pca_simulations.R, supp_traits_genus.R
* Custom R functions - mm2in.R, getN.R, gridCov.R, make_arrows.R, nullmodel.R, ordinate_traits.R, subselect.data.R, subset_try_genus.R
