
<!-- README.md is generated from README.Rmd. Please edit that file -->

# IPCAPS <img src="man/figures/ipcaps_logo.png" align="right" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/kridsadakorn/ipcaps/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kridsadakorn/ipcaps/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://www.r-pkg.org/badges/version/IPCAPS)](https://CRAN.R-project.org/package=IPCAPS)
[![codecov](https://codecov.io/gh/kridsadakorn/ipcaps/branch/master/graph/badge.svg?token=GGF640V5QY)](https://codecov.io/gh/kridsadakorn/ipcaps)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Lifecycle: maturing](https://img.shields.io/badge/lifecycle-maturing-blue.svg)](https://www.tidyverse.org/lifecycle/#maturing)
[![DOI](https://zenodo.org/badge/333291312.svg)](https://zenodo.org/badge/latestdoi/333291312)
<!-- badges: end -->

IPCAPS (Iterative Pruning to CApture Population Structure) finds population
structure in SNP data without labels. It works directly on ordinal data, such
as SNP genotypes, and can pick up fine-level structure.

## How it works

IPCAPS builds on the iterative pruning PCA (ipPCA) algorithm of
Intarapanich et al. (2009) <doi:10.1186/1471-2105-10-382> and
Limpiti et al. (2011) <doi:10.1186/1471-2105-12-255>. It starts with all
individuals in one group and repeats these steps on each group:

1. Run principal component analysis (PCA) on the group.
2. Use `rubikclust()` from the [KRIS](https://CRAN.R-project.org/package=KRIS)
   package to find rough clusters and outliers.
3. Split the group with multivariate Gaussian mixture modelling of the
   principal components and EM clustering, as in Lebret et al. (2015)
   <doi:10.18637/jss.v067.i06>.

Subgroups that are too similar (Fst at or below `min.fst`) are merged back
together. A group stops splitting when it has too little structure left
(EigenFit below `threshold`) or fewer than `min.in.group` individuals.

Steps 2 and 3 are the default method, `method = "mix"`. You can also choose
`"mixmod"`, `"clara"`, `"pam"`, `"meanshift"`, `"apcluster"` or `"hclust"`.

## Installation

Install the released version from [CRAN](https://CRAN.R-project.org/package=IPCAPS):

``` r
install.packages("IPCAPS")
```

Or install the development version from
[GitHub](https://github.com/kridsadakorn/ipcaps):

``` r
install.packages("remotes")
remotes::install_github("kridsadakorn/ipcaps", dependencies = TRUE)
```

## Quick start

The package ships with a small example: 103 individuals and 2,000 SNPs in
PLINK binary format, plus a file with the known population of each
individual.

``` r
library(IPCAPS)

bed_file <- system.file("extdata", "ipcaps_example.bed", package = "IPCAPS")
label_file <- system.file("extdata", "ipcaps_example_individuals.txt.gz",
                          package = "IPCAPS")

result <- ipcaps(bed = bed_file, label.file = label_file, lab.col = 2,
                 out = tempdir())
```

`ipcaps()` prints a progress log for every node it tests; it is hidden here.
Compare the groups it found with the known labels:

``` r
table(result$cluster$label, result$cluster$group)
#>           
#>             1  2  3  4  5
#>   outlier3  1  1  1  0  0
#>   pop1      0  0  0  0 50
#>   pop2      0  0  0 50  0
```

IPCAPS separated `pop1` and `pop2` without seeing the labels, and put each of the
three outliers in a group of its own.

## Output files

All results are saved in the output folder, whose path is printed at the end
of the run and stored in `result$output.dir`:

``` r
list.files(result$output.dir)
#> [1] "groups.txt"                "images"                   
#> [3] "RData"                     "tree_scatter_cluster.html"
#> [5] "tree_scatter_label.html"   "tree_scree.html"          
#> [7] "tree_text.html"
```

- `groups.txt`: the group assigned to each individual.
- `tree_*.html`: the clustering tree with scatter plots, scree plots and a
  text summary. Open them in a web browser.
- `images/`: the plot images used by the HTML pages.
- `RData/`: intermediate data for each node.

## Documentation

- Reference manual: <https://www.biostatgen.org/ipcaps/>
- Supplementary information for the IPCAPS paper:
  <https://www.biostatgen.org/paper_ipcaps/>

The paper:

> Kridsadakorn Chaichoompu, Alisa Wilantho, Pongsakorn Wangkumhang,
> Sissades Tongsima, Bruno Cavadas, Luísa Pereira, and Kristel Van Steen.
> *Fine-scale subpopulation detection via an SNP-based unsupervised method:
> A case study on the 1000 Genomes Project resources.*

To cite the package in a publication, run `citation("IPCAPS")`.

## About

* Prof. Kristel Van Steen, visit  <a href="http://bio3.giga.ulg.ac.be/" border=0 style="border:0; text-decoration:none; outline:none"><img width="40px" src="man/figures/bio3_logo.png" align="center" /></a><br />
* Kridsadakorn Chaichoompu, visit <a href="https://www.biostatgen.org/" border=0 style="border:0; text-decoration:none; outline:none"><img width="110px" src="man/figures/biostatgen_logo.png" align="center" /></a><br />
