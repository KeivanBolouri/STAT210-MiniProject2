# Reported crime rates in 440 U.S. counties

Keivan Bolouri · STAT 210 · Fall 2026

How did reported serious crime vary with poverty, population and region in 1990? The average county recorded **57.3 crimes per 1,000 residents**. The selected regression explained **61.9%** of the variation in the square root of the county rate.

At the report’s reference values, increasing poverty from 5% to 10% corresponded to 14.3 additional reported crimes per 1,000 in a Northeastern county of 200,000 residents. At 5% poverty, the estimated South–Northeast difference was 24.0 per 1,000. Both contrasts persisted when the analysis omitted Kings County or used the New York State count. In both sensitivity analyses, repeating model selection dropped density and the poverty–population interaction. These are county-level associations for populous counties in 1990.

## Reproduce the analysis

Place the CSV and scripts in one directory. With the R packages `MASS`, `sandwich`, and `lmtest` installed, run `Rscript CDI_short.R` for the main fits or `Rscript STAT210_MiniProject2_Keivan_Bolouri.R` for the full model search, state-level validation, diagnostics, and figures.

[County data](CDI.csv) · [Full analysis](STAT210_MiniProject2_Keivan_Bolouri.R) · [Appendix H script](CDI_short.R) · [County influence diagnostics](CDI_influence.csv)

## Complete report

Pages 1–5 contain the main analysis. Pages 6–23 contain references, statistical output, figures, sensitivity analyses, hypothesis tests, and R code.

![Project 2, page 1](report/cover-centered.png)

![Project 2, page 2](report/page-02.png)

![Project 2, page 3](report/page-03.png)

![Project 2, page 4](report/page-04.png)

![Project 2, page 5](report/page-05.png)

![Project 2, page 6](report/page-06.png)

![Project 2, page 7](report/page-07.png)

![Project 2, page 8](report/page-08.png)

![Project 2, page 9](report/page-09.png)

![Project 2, page 10](report/page-10.png)

![Project 2, page 11](report/page-11.png)

![Project 2, page 12](report/page-12.png)

![Project 2, page 13](report/page-13.png)

![Project 2, page 14](report/page-14.png)

![Project 2, page 15](report/page-15.png)

![Project 2, page 16](report/page-16.png)

![Project 2, page 17](report/page-17.png)

![Project 2, page 18](report/page-18.png)

![Project 2, page 19](report/page-19.png)

![Project 2, page 20](report/page-20.png)

![Project 2, page 21](report/page-21.png)

![Project 2, page 22](report/page-22.png)

![Project 2, page 23](report/page-23.png)

