# GloScope Package

This repository implements the `GloScope` methodology for sample-level analysis of scRNA-Seq data. The details of this methodology can be found in the following paper:

[H. Wang, W. Torous, B. Gong, E. Purdom (2024).
Visualizing scRNA-Seq Data at Population Scale with GloScope. Genome Biology 25, 259.](https://doi.org/10.1186/s13059-024-03398-1)

A vignette demonstrating the basic usage of this package can be found in the [vignettes folder](https://github.com/epurdom/GloScope/tree/main/vignettes) of this repository.

## Installation

This package is available on Bioconductor, and the following R code can be used to install it.

```{r}
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("GloScope")
```
