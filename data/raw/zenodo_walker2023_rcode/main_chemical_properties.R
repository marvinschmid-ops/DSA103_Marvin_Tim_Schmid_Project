################################################################################
#### Project: Mtbs traits analysis
#### Title:   Examine chemical variation among leaf metabolites
#### Author:  Tom Walker (thomas.walker@unine.ch)
#### Date:    12 November 2020
#### ---------------------------------------------------------------------------


#### PROLOGUE ------------------------------------------------------------------

## Options ----
# remove objects from global environment
rm(list = ls())

# configure default R session options (no factors, bias against scientific #s)
options(
  stringsAsFactors = F,
  scipen = 6
)

## Libraries ----
library(data.table)
library(psych)
library(cowplot)
library(tidyverse)
library(dendextend)
library(corrplot)
# custom functions
source("functions/mm2in.R")


#### DATA ----------------------------------------------------------------------

pfChem <- drake::readd(pfChem)
edChem <- drake::readd(edChem)
gps <- fread("./data/chem_gps/chemgps.txt", data.table = F)


#### FORMAT DATA ---------------------------------------------------------------

## Define metabolite families of interest ----
compTypes <- c(
  "Amino acids and Peptides",
  "Carbohydrates",
  "Fatty acids", 
  "Lignans",
  "Alkaloids",
  "Coumarins",
  "Flavonoids",
  "Terpenoids"
)

## Subset data ----
allChems <- pfChem$compounds %>%
  # bind all compound data together
  bind_rows(., edChem$compounds) %>%
  # filter for selected compounds and remove duplicates
  filter(my_class %in% compTypes) %>%
  filter(!duplicated(smiles))
chems <- allChems %>%
  # select chemical variables I understand (!)
  select(
    Fsp3, tpsaEfficiency, XLogP:MW, TopoPSA, nRotB, MLogP:nAtomLC, 
    HybRatio:nHBAcc, FMF, ECCEN, nB, nAtom:naAromAtom, ALogP)
# generate centred/scaled data
chemsCS <- chems %>%
  mutate(across(everything(), arm::rescale))


#### CLUSTER CHEMICAL TRAITS ---------------------------------------------------

## Clustering ----
# get correlations/distances
chemCor <- cor(chemsCS)
chemDist <- as.dist(1 - chemCor)
chemClust <- hclust(chemDist, "ward.D")
# find clusters
par(mfrow = c(1, 2))
plot(find_k(chemClust))
# build dendrogram
dend <- chemClust %>%
  as.dendrogram %>%
  color_branches(k = 5) %>%
  color_labels(k = 5)


#### PCA -----------------------------------------------------------------------

## Do full PCA ----
# do PCA
fullPCA <- principal(chemsCS, nfactor = 3)
fullPCA
# get loadings
var_names <- rownames(fullPCA$loadings)
match_pca <- match(labels(dend), var_names)
fullLoads <- data.frame(
  variable = var_names[match_pca],
  group = labels_colors(dend),
  PC1 = fullPCA$loadings[match_pca, 1],
  PC2 = fullPCA$loadings[match_pca, 2],
  PC3 = fullPCA$loadings[match_pca, 3]
)

## Subset data to key traits ----
subChems <- chems %>%
  select(naAromAtom, XLogP, MW, nHBAcc, HybRatio)
subChemsCS <- subChems %>%
  mutate(across(everything(), arm::rescale))

## Redo PCA with selected traits ----
subPCA <- principal(subChemsCS, nfactor = 3)
subPCA

## Compare PCAs ----
# procrustes rotation
vegan::protest(X = fullPCA, Y = subPCA)
# compare with full PCA using pairwise correlations of PC scores
cor(fullPCA$scores, subPCA$scores)


#### EXTRACT DATA --------------------------------------------------------------

## Various synthetic scores ----
scores <- allChems %>%
  bind_cols(., gps) %>%
  select(my_class, MOLID, PS1:PS3) %>%
  # add PC scores from full PCA
  mutate(fullPC1 = as.vector(fullPCA$scores[, 1])) %>%
  mutate(fullPC2 = as.vector(fullPCA$scores[, 2])) %>%
  mutate(fullPC3 = as.vector(fullPCA$scores[, 3])) %>%
  # flip full PC3 (XLogP should have positive loadings)
  mutate(fullPC3 = fullPC3) %>%
  # add PC scores from subset PCA
  mutate(subPC1 = as.vector(subPCA$scores[, 1])) %>%
  mutate(subPC2 = as.vector(subPCA$scores[, 2])) %>%
  mutate(subPC3 = as.vector(subPCA$scores[, 3])) %>%
  # flip sub PC2 (aromatic should be more positive)
  mutate(subPC2 = subPC2 * -1)

## All chemical properties ----
traits <- allChems %>%
  select(my_class, smiles) %>%
  bind_cols(., chemsCS) %>%
  # make class a factor with levels in bespoke order
  mutate(my_class = factor(my_class, levels = compTypes))

## Selected chemical properties ----
chosen <- scores %>%
  select(my_class, PC1 = subPC1, PC2 = subPC2, PC3 = subPC3) %>%
  bind_cols(., subChems)

## Calculate metabolite class centroids ----
centroids <- chosen %>%
  group_by(my_class) %>%
  summarise(across(PC1:PC3, mean)) %>%
  left_join(
    chosen, ., 
    by = "my_class", 
    suffix = c(".value", ".centre")
  ) %>%
  mutate(my_class = factor(my_class, levels = compTypes))
onlyCentroids <- centroids %>%
  select(my_class, PC1.centre:PC3.centre) %>%
  unique


#### CORRELATIONS --------------------------------------------------------------

## Different correlation combinations ----
STcor <- cor(select(scores, subPC1:subPC3), select(traits, Fsp3:ALogP))
FScor <- cor(select(scores, fullPC1:fullPC3), select(scores, subPC1:subPC3))
SGcor <- cor(select(scores, subPC1:subPC3), select(scores, PS1:PS3))

## Reorder those matched to traits ----
STcorSort <- STcor[, match(labels(dend), colnames(STcor))]

## Tests for full and subset PC axes ----
cor.test(x = scores$subPC1, y = scores$fullPC1)
cor.test(x = scores$subPC2, y = scores$fullPC2)
cor.test(x = scores$subPC3, y = scores$fullPC3)


## Tests for GPS axes ----
cor.test(x = scores$subPC1, y = scores$PS1)
cor.test(x = scores$subPC2, y = scores$PS2)
cor.test(x = scores$subPC3, y = scores$PS3)


#### PLOT FIG 1 ----------------------------------------------------------------

## Dendrogram ----
postscript(
  file = "./plots/chemistry/chem_traits_dendro.eps",
  width = mm2in(150), height = mm2in(90)
)
plot(dend)
dev.off()

## Trait-by-trait correlation plot ----
postscript(
  file = "./plots/chemistry/chem_traits_corr.eps",
  width = mm2in(150), height = mm2in(150)
)
corrplot(
  chemCor, 
  order = "hclust", 
  hclust = "ward.D", 
  col = c("white", "black"), 
  outline = T, 
  cl.pos = "n", 
  addrect = 5, 
  rect.col = colorspace::rainbow_hcl(n = 5)
)
dev.off()

## Sub PC score correlation plot ----
postscript(
  file = "./plots/chemistry/chem_traits_st_corr.eps",
  width = mm2in(150), height = mm2in(60)
)
corrplot(
  STcorSort, 
  col = c("white", "black"), 
  outline = T, 
  cl.pos = "n", 
  addrect = 5, 
  rect.col = colorspace::rainbow_hcl(n = 5)
)
dev.off()

## Full and Sub PC scores ----
postscript(
  file = "./plots/chemistry/chem_traits_fs_corr.eps",
  width = mm2in(60), height = mm2in(60)
)
corrplot(
  FScor, 
  col = c("white", "black"), 
  outline = T, 
  cl.pos = "n"
)
dev.off()

## Sub and GPS scores ----
postscript(
  file = "./plots/chemistry/chem_traits_sg_corr.eps",
  width = mm2in(60), height = mm2in(60)
)
corrplot(
  SGcor, 
  col = c("white", "black"), 
  outline = T, 
  cl.pos = "n"
)
dev.off()


#### PLOT FIG 2 ----------------------------------------------------------------

## Biplots ----
# base plot
baseGroupPlot <- ggplot(centroids) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  guides(col = "none") +
  scale_colour_brewer(palette = "Dark2") +
  geom_segment() +
  geom_hline(yintercept = 0) + 
  geom_vline(xintercept = 0)
# PC1 vs PC2
pc1pc2 <- baseGroupPlot +
  aes(
    x = PC1.value, y = PC2.value, 
    xend = PC1.centre, yend = PC2.centre, 
    col = my_class
  ) +
  scale_x_continuous(limits = c(-2, 6)) +
  scale_y_continuous(limits = c(-2, NA)) +
  geom_point(
    aes(x = PC1.centre, y = PC2.centre),
    data = onlyCentroids,
    shape = 21, 
    fill = "white", 
    size = 2.5
  ) +
  xlab("PC1 (38%) - size") +
  ylab("PC2 (36%) - aromaticity")
# PC1 vs PC3
pc1pc3 <- baseGroupPlot +
  aes(
    x = PC1.value, y = PC3.value, 
    xend = PC1.centre, yend = PC3.centre, 
    col = my_class
  ) +
  scale_x_continuous(limits = c(-2, 6)) +
  scale_y_continuous(limits = c(NA, 6)) +
  geom_point(
    aes(x = PC1.centre, y = PC3.centre), 
    data = onlyCentroids,
    shape = 21, 
    fill = "white", 
    size = 2.5
  ) +
  xlab("PC1 (38%) - size") +
  ylab("PC3 (22%) - polarity")
# do boxplots of scores
baseBox <- ggplot(centroids) +
  theme_bw() +
  guides(fill = "none") +
  scale_fill_brewer(palette = "Dark2") +
  geom_boxplot(outlier.size = 0.5)
# fill them
bpPC1 <- baseBox +
  theme(panel.grid = element_blank(), axis.text.y = element_blank()) +
  aes(
    x = my_class, y = PC1.value, 
    fill = my_class
  ) +
  coord_flip() +
  scale_y_continuous(limits = c(-2, 6)) +
  xlab("") +
  ylab("PC1 (38%) - size")
bpPC2 <- baseBox +
  theme(panel.grid = element_blank(), axis.text.x = element_blank()) +
  aes(
    x = my_class, y = PC2.value, 
    fill = my_class
  ) +
  scale_y_continuous(limits = c(-2, NA)) +
  xlab("") +
  ylab("PC2 (36%) - aromaticity")
bpPC3 <- baseBox +
  theme(panel.grid = element_blank(), axis.text.x = element_blank()) +
  aes(
    x = my_class, y = PC3.value, 
    fill = my_class
  ) +
  scale_y_continuous(limits = c(NA, 6)) +
  xlab("") +
  ylab("PC3 (22%) - a-polarity")
# combine
postscript(
  file = "./plots/chemistry/chem_pca_classes.eps",
  width = mm2in(110), height = mm2in(190)
)
plot_grid(bpPC1, NA, pc1pc2, bpPC2,pc1pc3, bpPC3,
          nrow = 3, rel_heights = c(1, 2, 2), rel_widths = c(2, 1),
          axis = "tlbr", align = "hv")
dev.off()
