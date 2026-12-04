# Critically reading scientific papers
Template: Meredith C. Schuman · Filled in by: Marvin Schmid · Paper: Walker TWN et al. (2023) *Leaf metabolic traits reveal hidden dimensions of plant form and function*, Sci. Adv. 9, eadi4029, doi:10.1126/sciadv.adi4029


## 1. Summarize briefly what the authors claim.

The leaf metabolome of 457 tropical and 339 temperate plant species can be summarised by five chemical properties of the metabolites a species contains ("metabolic functional traits"): carbon hybridisation ratio (sp3:sp2), H-bond acceptor count, molecular weight, XLogP and aromatic atom count. Plants vary along two main axes of metabolic specialisation – a **leaf chemical defence spectrum** (unsaturated, aromatic, non-polar vs. saturated, polar metabolites) and an axis interpreted as **leaf longevity** (large metabolites with many H-bond acceptors vs. small ones). These axes look similar in tropical and temperate species, and they are **orthogonal** to the classic functional traits (height, seed mass, SLA, leaf N/P …). Main claim: the metabolome *expands* the functional trait concept rather than just confirming it.

## 2. Hypotheses, tests, conclusions – are they supported?

| | |
|---|---|
| **Question** | Can leaf metabolome variation be placed in the functional-trait framework, and does it track or add to classic traits? |
| **Hypotheses** | (A) *colinear*: metabolic traits follow classic trait axes; (B) *orthogonal*: metabolic traits describe dimensions classic traits miss. |
| **Data** | Tropical: Pierre Fabre leaf library, LC-MS (Q-Exactive, positive DDA), MZmine. Temperate: Swiss grasslands, LC-MS (SYNAPT G2, DIA), MS-DIAL. GNPS molecular networking, presence/absence of network components, in-silico annotation (~46 % tropical, ~33 % temperate features annotated). Classic traits from TRY, gap-filled (BHPMF, mice). |
| **Tests** | 21 CDK descriptors → clustered into 5 groups, one representative each (Fig. 1); species means → varimax PCA (Fig. 3); hypervolume / "lumpiness" tests against null models; combined PCA of metabolic + classic traits (Fig. 4). |
| **Conclusions** | Two metabolic axes (≈ 50 % and ≈ 40 % of variance); constrained but many viable trait combinations; metabolic and classic traits are uncorrelated → support for hypothesis B. |

**Figures – take-home messages**
- **Fig. 1:** the 21 chemical descriptors collapse into five clusters; a PCA of the five chosen properties closely matches one of all 21 → the five are a fair summary.
- **Fig. 2:** metabolite families (amino acids/peptides, carbohydrates, fatty acids, lignans, alkaloids, coumarins, flavonoids, terpenoids) differ in chemistry but overlap strongly → properties carry more information than family labels. *Hard to read: many panels, several ways of showing similar analyses.*
- **Fig. 3:** two PCs explain ~92 % of metabolic-trait variation in both datasets; interpretation as "defence" and "longevity".
- **Fig. 4:** metabolic and classic traits form separate, uncorrelated clusters.

**Are the arguments supported?**
- The *statistical* pattern (two axes, orthogonality to TRY traits) is well supported and replicated in two independent datasets.
- The *biological interpretation* of the axes (defence, longevity) is plausible but not tested directly – no defence or leaf-lifespan measurements. In class we discussed this as possibly **oversold**.
- Partly **circular**: the five properties were chosen because they summarise the descriptor space, and the PCA then finds that they summarise it.
- Species "traits" are means over presence/absence of *annotated* metabolites only – abundance is ignored and more than half of the features have no annotation.
- Tropical and temperate data come from different instruments and protocols, so they can only be compared qualitatively (the authors acknowledge this).

## 3. Especially well done, interesting, or unclear

- ✅ Very good data and code availability (flat data and R code on Dryad, workflow on OSF) – I could rebuild their metabolite table in Python and got the same counts.
- ✅ Interesting idea to translate chemistry into the trait language of ecology; the same properties are used in drug discovery (my project uses this link).
- ✅ Replication across two continents/datasets.
- ❓ Unclear why so much effort goes into describing the eight families when Fig. 2 shows that they overlap.
- ❓ Terminology (hypervolume, lumpiness, "metabolic functional trait") is heavy for non-ecologists.
- ❓ Why exactly these five representatives per cluster? Other choices would give slightly different axes.

## 4. Summary / assessment (eLife style)

- **For whom is this study of interest?** Plant ecologists and functional-trait researchers; also metabolomics and natural-product chemists.
- **Aims:** test whether leaf metabolome variation fits into, or extends, the plant functional trait concept.
- **What did they do, in what system?** Untargeted LC-MS metabolomics of leaves from 457 tropical and 339 temperate species, chemical descriptors of annotated metabolites, species-level metabolic traits, PCA and hypervolume analyses, comparison with eight TRY traits.
- **How well does the evidence support the conclusions?**

**My 4-sentence assessment:** This **valuable** study shows that leaf metabolomes of almost 800 plant species can be summarised by five chemical properties that vary along two axes, independent of classic functional traits. The approach is new for trait ecology, and data and code are openly available, which makes the analysis reproducible. The evidence for orthogonality to classic traits is **solid** and replicated in two datasets, but the ecological interpretation as defence and leaf longevity is not tested directly and relies on presence/absence of the minority of annotated features. The work opens a useful direction, but its biological claims should be confirmed with direct functional measurements.
