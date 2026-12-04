################################################################################
#### Project: Metabolism traits
#### Title:   Function | Wrangle | Clean metabolite annotations
#### Author:  Tom Walker (thomas.walker@usys.ethz.ch)
#### Date:    17 March 2022
#### ---------------------------------------------------------------------------

compile_mtbs <- function(species, samples, cutoff, isED = F, anns){
  ## Filter by clean species data ----
  index <- match(species$submitted_name, colnames(samples))
  samples <- samples[, index]
  ## For ED data - apply noise cut-off (from mtbs gap-filling) ----
  if(isED){
    # change peak heights < cutoff to 0
    samples[samples < quantile(as.matrix(samples), cutoff)] <- 0
    # remove features from feature and annotation table that are now absent
    alwaysAbsent <- which(rowSums(samples > 0) == 0)
    samples <- samples[-alwaysAbsent, ]
    anns <- anns[-alwaysAbsent, ]
  }
  ## Process peak heights ----
  # split into bins by CI
  splitHeights <- split(
    samples,
    anns$CI
  )
  # summarise at CI level
  paHeights <- splitHeights %>%
    # sum at component index level by species
    sapply(function(x){
      apply(x, 2, sum)
    }) %>%
    # remove unclustered features
    as.data.frame %>%
    dplyr::select(-`CI-1`)
  # convert presence/absence data frame into binary
  paHeights[paHeights > 0] <- 1
  ## Process annotations ----
  # split into bins based on CI
  splitAnns <- split(
    anns, 
    anns$CI
  )
  # aggregate information at bin level
  consAnns <- splitAnns %>%
    lapply(function(x){
      summarise(x, across(c(inchikey, smiles, class:pathway), take_most_common))
    }) %>%
    # bind to data frame
    do.call(rbind, .) %>%
    as.data.frame %>%
    rownames_to_column("CI") %>%
    # remove unclustered features
    filter(CI != "CI-1")
  # add custom pathways
  consAnns <- consAnns %>%
    mutate(my_class = pathway) %>%
    mutate(my_class = ifelse(grepl("alkal", superclass, ignore.case = T), "Alkaloids", my_class)) %>%
    mutate(my_class = ifelse(grepl("terpen", superclass, ignore.case = T), "Terpenoids", my_class)) %>%
    mutate(my_class = ifelse(grepl("flavon", superclass, ignore.case = T), "Flavonoids", my_class)) %>%
    mutate(my_class = ifelse(grepl("coumar", superclass, ignore.case = T), "Coumarins", my_class)) %>%
    mutate(my_class = ifelse(grepl("lign", superclass, ignore.case = T), "Lignans", my_class))
  ## Return ----
  mtbs <- list(
    compounds = consAnns,
    presAbs = paHeights
  )
  return(mtbs)
}
