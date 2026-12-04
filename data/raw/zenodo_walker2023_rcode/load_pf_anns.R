################################################################################
#### Project: Metabolism traits
#### Title:   Function | Wrangle | Load PF mtbs annotation
#### Author:  Tom Walker (thomas.walker@usys.ethz.ch)
#### Date:    17 August 2020
#### ---------------------------------------------------------------------------

load_pf_anns <- function(){
  ## Load data ----
  # feature references
  feature_ids <- fread(
    "./data/raw/mtbs_tropical_gnps.tsv",
    stringsAsFactors = F,
    data.table = F
  )
  # annotations
  annotations <- fread(
    "./data/raw/mtbs_tropical_annotations.tsv", 
    drop = 1,
    stringsAsFactors = F, 
    data.table = F,
    na.strings = c(NA, "nan")
  )
  ## Format data ----
  # subset data
  subAnns <- annotations %>%
    mutate(CI = paste0("CI", component_id)) %>%
    select(
      feature_id,
      CI = component_id,
      libname,
      formula = structure_molecular_formula,
      inchikey = structure_inchikey,
      smiles = structure_smiles,
      class = structure_taxonomy_npclassifier_03class,
      superclass = structure_taxonomy_npclassifier_02superclass,
      pathway = structure_taxonomy_npclassifier_01pathway
    )
  ## Collapse to feature level ----
  # split by feature
  splitAnns <- split(subAnns, subAnns$feature_id)
  # apply
  sumAnns <- lapply(
    splitAnns,
    function(x){
      # if only one annotation, take this
      if(nrow(x) == 1){
        out <- x %>%
          select(-libname, -formula)
      } else{
        # get consensus chemical taxonomy
        taxo <- data.frame(
          inchikey = take_most_common(x$inchikey),
          smiles = take_most_common(x$smiles),
          class = take_most_common(x$class),
          superclass = take_most_common(x$superclass),
          pathway = take_most_common(x$pathway)
        )
        # collate to output
        out <- select(x[1, ], feature_id, CI) %>%
          bind_cols(., taxo)
      }
      # return output
      return(out)
    }
  )
  # collapse annotation table
  annotated <- do.call(rbind, sumAnns)
  ## Organise output ----
  output <- feature_ids %>%
    # select all features
    select(feature_id = `cluster index`, componentindex) %>%
    # join annotation table
    left_join(., annotated) %>%
    # generate CI with string precursor
    mutate(CI = paste0("CI", componentindex)) %>%
    # select columns for output
    select(CI, inchikey, smiles, class, superclass, pathway)
  # return
  return(output)
}
