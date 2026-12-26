# Saproxylic beetle communities in protected beech forests of PNALM — Minimal Dataset

Dataset supporting the manuscript on family-level saproxylic beetle communities
in beech (Fagus sylvatica) forests of the Abruzzo, Lazio and Molise National
Park (PNALM), central Apennines, Italy. Beetles were sampled in 2024 and 2025
with ethanol-baited cross-vane (flight-interception) traps in eight stands:
four localities (CM, CP, CV, LM), each with a managed and an old-growth stand.

## Files

1. PNALM_saproxylic_raw_2024_2025.csv  — PRIMARY (raw) DATA
   Trap-level catch records. One row = one family in one trap on one sampling
   occasion. This is the most disaggregated form of the data; every result,
   table and figure in the manuscript derives from it.

2. saproxylic_PNALM_analysis.R  — ANALYSIS CODE
   R script reproducing every result, table and figure. Its first step reads
   the raw file and aggregates the counts to the trap-year unit (the seasonal
   total per trap, summed over sampling occasions), which is the unit of
   replication used in all statistical models (48 trap-year units). It then
   computes: relative dominance (RD%), frequency (f%) and relative importance
   index (RII); rarefaction/extrapolation (iNEXT); alpha diversity (family
   richness, Shannon H', Gini-Simpson 1-D, activity-density) with GLMM/LMM
   (glmmTMB) and DHARMa diagnostics; beta diversity (Bray-Curtis PERMANOVA with
   adonis2, betadisper, NMDS); and relative community composition.

3. README.txt (this file) and variable definitions below.

## Variable definitions — PNALM_saproxylic_raw_2024_2025.csv

| Column      | Type    | Description                                                                 |
|-------------|---------|-----------------------------------------------------------------------------|
| Year        | integer | Sampling year (2024 or 2025).                                               |
| Month       | text    | Calendar month of the sampling occasion (June-September).                   |
| Date        | date    | Trap-servicing date of the sampling occasion, YYYY-MM-DD.                   |
| Site        | text    | Locality code: CM = Coppo del Morto; CP = Coppo del Principe;               |
|             |         | CV = Val Cervara; LM = Selva Moricento.                                      |
| Mgmt        | text    | Management type of the stand: "managed" or "old-growth".                    |
| ID_trap     | integer | Trap identifier within a stand (1-3).                                       |
| Code        | text    | Three-letter family code (internal).                                        |
| Family      | text    | Coleoptera family (taxonomic identification level).                         |
| Saproxylic  | text    | "yes" if the family is treated as saproxylic sensu lato in this study,      |
|             |         | "no" otherwise.                                                             |
| Count       | integer | Number of individuals of that family caught in that trap on that occasion. |

Notes:
- A row with Count = 0 records that the family was checked for but not caught on
  that occasion in that trap (true absence within the sampling design), not a
  missing value.
- 49 Coleoptera families are recorded in total; 26 of them are treated as
  saproxylic sensu lato (Saproxylic = "yes").
- Totals: 14,432 individuals overall (8,878 in 2024; 5,554 in 2025); 13,785
  saproxylic individuals across 48 trap-year units.

## Reproducibility

Place PNALM_saproxylic_raw_2024_2025.csv in the working directory and run
saproxylic_PNALM_analysis.R. The script reads the raw file and aggregates it to
the trap-year unit internally, so no other data file is needed. Required R
packages: iNEXT, vegan, glmmTMB, DHARMa, emmeans, tidyverse, patchwork. The
script is organised in numbered sections matching the Results of the manuscript.

## Sampling design (summary)

Ethanol-baited cross-vane traps, eight stands (4 localities x 2 management
types), 2024 and 2025. Traps were originally part of a bark- and ambrosia-beetle
monitoring scheme; all captured Coleoptera were identified to family, and the
present study analyses the family-level community with a focus on the saproxylic
assemblage.
