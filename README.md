# Spain backlash analysis public replication

This RStudio project examines whether four Backlash Barometer dimensions are associated with party voting propensity, relative party rank and cultural alignment among respondents aged 16–39 in Spain. It uses the 2025 Allianz Foundation Next Generations Study. The common model sample comprises 1,435 of the 1,702 Spain youth respondents. The survey asked how likely respondents were to ever vote for each party. It was a cross-sectional survey, with no follow-up of actual votes. [Study and research design](https://next-generations-study.com/)

## Data access

Survey data © Allianz Foundation 2025. The data are available for scientific use upon request. For access, contact [jamesrhys.edwards@sinus-institut.de](mailto:jamesrhys.edwards@sinus-institut.de).

This public repository contains R code and selected aggregate CSV tables. Survey data, respondent-level derivatives, local configuration and full fitted model objects stay outside this repository.

## Inspect the results

Open [the results guide](results/README.md) to find the aggregate tables and their units. Key results on the common sample:

- The fully adjusted PSOE model estimates a 1.81-point lower voting propensity for respondents high on both political deprivation and retrograde aspirations compared with respondents low on both (95% HC3 interval −2.23 to −1.39).
- High retrograde aspirations are associated with Vox ranking 0.48 places higher across the eight parties, alongside an adjusted difference of 0.03 points in its 0–10 voting-propensity rating.
- For high regressive values, the fully adjusted rating difference is 1.57 points for Vox and 0.05 for PP. The paired difference is 1.52 points.
- For the GAL–TAN outcome, McFadden’s pseudo-R² is 0.214 for the model with demographics and left–right self-placement and 0.269 when the backlash measures are added. This statistic measures likelihood-based fit relative to an intercept-only model.

## Reproduce in RStudio

1. Open `AFNG_Spain_Backlash.Rproj`. Use R 4.1 or later and install the dependencies if needed with `install.packages(c("haven", "dplyr", "tidyr", "broom", "nnet", "ggplot2", "writexl"))`.
2. With authorised access, put the enriched SPSS input in `inputs/restricted/` or set its location in an ignored `config.local.R`. Use [the input guide](inputs/restricted/README.md) and `config.example.R`. The verified left–right item is `q27_r1`. For the G4 item-level diagnostics with the verified extract, set `et_items <- paste0("bl4_et", 1:5)` and `et_confirmed <- TRUE`.
3. Run `source("run_analysis.R")` in RStudio or `Rscript --vanilla run_analysis.R` from the project directory. New tables and figures go to the ignored `outputs/` and `figures/` folders. Saving fitted model objects is disabled by default.
4. Check `sample_flow.csv` and compare new tables with the snapshots in `results/`. Run folders may also include working tables and metadata intended for local review.

## Specifications

Every model includes age, gender and education. M1 adds left–right self-placement to M0, M2 adds the four backlash indicators to M0, and M3 includes both sets of variables. The weighted party OLS and rank models use HC3 standard errors for robust inference. GAL–TAN uses a weighted multinomial logit with Centre as the reference and model-based standard errors. Rank 1 is the highest-rated party within each respondent’s eight ratings. Tied ratings share an average rank. In the first-place percentages, ties split credit among the highest-rated parties.

GAL–TAN is a propensity-weighted average of fixed cultural positions for the eight parties. It requires all eight ratings and a positive sum. We classify the resulting index as GAL (≤3), Centre (>3 and ≤6), or TAN (>6). The index and rankings are derived from the same ratings as the party models. The fixed scores follow the earlier linkage for *Reclamation, Not Regression*. [Published analysis](https://doi.org/10.14512/OEW4103016) · [Chapel Hill Expert Survey](https://www.chesdata.eu/ches-europe/)
