
<!-- README.md is generated from README.Rmd. Please edit that file -->

# IPCAPS <img src="man/figures/ipcaps_logo.png" align="right" />

<!-- badges: start -->

[![R-CMD-check](https://github.com/kridsadakorn/ipcaps/workflows/R-CMD-check/badge.svg)](https://github.com/kridsadakorn/ipcaps/actions)
[![CRAN
status](https://www.r-pkg.org/badges/version/IPCAPS)](https://CRAN.R-project.org/package=IPCAPS)
[![codecov](https://codecov.io/gh/kridsadakorn/ipcaps/branch/master/graph/badge.svg?token=GGF640V5QY)](https://codecov.io/gh/kridsadakorn/ipcaps)
[![License: GPL
v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Lifecycle:
maturing](https://img.shields.io/badge/lifecycle-maturing-blue.svg)](https://www.tidyverse.org/lifecycle/#maturing)
[![DOI](https://zenodo.org/badge/333291312.svg)](https://zenodo.org/badge/latestdoi/333291312)
<!-- badges: end -->

`IPCAPS` is an unsupervised clustering algorithm based on iterative
pruning to capture population structure. This version supports ordinal
data which can be applied directly to SNP data to identify fine-level
population structure and it is built on the iterative pruning Principal
Component Analysis (ipPCA) algorithm by Intarapanich et al. (2009)
\<doi: 10.1186/1471-2105-10-382\> and Limpiti et al. (2011) \<doi:
10.1186/1471-2105-12-255\>. The IPCAPS involves an iterative process
using multiple splits based on multivariate Gaussian mixture modeling of
principal components and clustering EM estimation as in Lebret et
al. (2015) \<doi: 10.18637/jss.v067.i06\>. In each iteration, rough
clusters and outliers are also identified using the function
`rubikclust()` from the R package `KRIS`.

## Installation

You can install the released version of IPCAPS from
[CRAN](https://CRAN.R-project.org) with:

``` r
install.packages("IPCAPS")
```

Alternatively, you can install the dev version of IPCAPS from
[GitHub](https://github.com/kridsadakorn/ipcaps) with

``` r
install.packages("remotes")
remotes::install_github("kridsadakorn/ipcaps", dependencies = TRUE)
```

## Document

You can see the reference manual from:
<https://www.biostatgen.org/ipcaps/>

## Extra Supplementary Information for the IPCAPS paper

**Fine-scale subpopulation detection via an SNP-based unsupervised
method: A case study on the 1000 Genomes Project resources**

*Kridsadakorn Chaichoompu, Alisa Wilantho, Pongsakorn Wangkumhang,
Sissades Tongsima, Bruno Cavadas, Luísa Pereira, and Kristel Van Steen*

You can see the extra supplementary information from:
<https://www.biostatgen.org/paper_ipcaps/>

## Example

This is a basic example which shows you how to use the package:

``` r
library(IPCAPS)

BED.file <- system.file("extdata", "ipcaps_example.bed", package = "IPCAPS")
LABEL.file <- system.file("extdata", "ipcaps_example_individuals.txt.gz",
                          package = "IPCAPS")
my.cluster1 <- ipcaps(bed = BED.file, label.file = LABEL.file, lab.col = 2,
out = tempdir())
#> Running ... IPCAPS 
#>  output: /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ 
#>  label file: /Library/Frameworks/R.framework/Versions/4.1-arm64/Resources/library/IPCAPS/extdata/ipcaps_example_individuals.txt.gz
#>  label column: 2
#>  threshold: 0.18
#>  minimum Fst: 8e-04
#>  maximum thread: 1
#>  method: mix
#>  bed: /Library/Frameworks/R.framework/Versions/4.1-arm64/Resources/library/IPCAPS/extdata/ipcaps_example.bed
#>  minimum in group: 20
#>  data type: snp
#>  missing: NA
#> In preprocessing step
#> Note: the directory '/var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ' already exists. 
#> The result files will be saved to this directory: /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output 
#> Input data: 103 individuals, 2000 markers
#> Start calculating
#> Node 1: Start the process
#> Node 1: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 1: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/condition.RData
#> Node 1: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/rawdata.RData
#> Node 1: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node1.RData
#> Node 1: Check for splitting
#> Node 1: Reducing matrix
#> Node 1: EigenFit = 0.652486925995028, Threshold = 0.18, no. significant PCs = 3
#> Node 1: Start clustering
#> Node 1: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node1.RData
#> Node 1: done for clustering
#> Time difference of 0.05004311 secs
#> Node 1: Checking Fst of group 1 and group 2
#> Node 1: Checking Fst of group 1 and group 3
#> Node 1: Checking Fst of group 1 and group 4
#> Node 1: Checking Fst of group 2 and group 3
#> Node 1: Checking Fst of group 2 and group 4
#> Node 1: Checking Fst of group 3 and group 4
#> Node 1 times took 0.190147161483765 secs
#> Node 1: 103 individuals were split into 4 groups
#> Node 1: Return status 0
#> Node 1: Split to sub-nodes
#> Node 1: Saving /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node2.RData
#> Node 1: Saving /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node3.RData
#> Node 1: Saving /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node4.RData
#> Node 1: Saving /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node5.RData
#> Node 1: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 1: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 1: Done!
#> Time difference of 0.2627132 secs
#> Node 2: Start the process
#> Node 2: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 2: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/condition.RData
#> Node 2: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/rawdata.RData
#> Node 2: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node2.RData
#> Node 2: Check for splitting
#> Node 2: A number of node is lower than the minimum number (20), therefore split was not performed
#> Node 2: Return status 1
#> Node 2: No split was performed, Status=1
#> Node 2: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/leafnode.RData
#> Node 2: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 2: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 2: Done!
#> Time difference of 0.01837897 secs
#> Node 3: Start the process
#> Node 3: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 3: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/condition.RData
#> Node 3: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/rawdata.RData
#> Node 3: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node3.RData
#> Node 3: Check for splitting
#> Node 3: A number of node is lower than the minimum number (20), therefore split was not performed
#> Node 3: Return status 1
#> Node 3: No split was performed, Status=1
#> Node 3: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/leafnode.RData
#> Node 3: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 3: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 3: Done!
#> Time difference of 0.01726294 secs
#> Node 4: Start the process
#> Node 4: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 4: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/condition.RData
#> Node 4: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/rawdata.RData
#> Node 4: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node4.RData
#> Node 4: Check for splitting
#> Node 4: A number of node is lower than the minimum number (20), therefore split was not performed
#> Node 4: Return status 1
#> Node 4: No split was performed, Status=1
#> Node 4: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/leafnode.RData
#> Node 4: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 4: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 4: Done!
#> Time difference of 0.01694512 secs
#> Node 5: Start the process
#> Node 5: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 5: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/condition.RData
#> Node 5: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/rawdata.RData
#> Node 5: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node5.RData
#> Node 5: Check for splitting
#> Node 5: Reducing matrix
#> Node 5: EigenFit = 0.343228072167861, Threshold = 0.18, no. significant PCs = 3
#> Node 5: Start clustering
#> Node 5: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node5.RData
#> Node 5: done for clustering
#> Time difference of 0.05382204 secs
#> Node 5: Checking Fst of group 1 and group 2
#> Node 5 times took 0.0761079788208008 secs
#> Node 5: 100 individuals were split into 2 groups
#> Node 5: Return status 0
#> Node 5: Split to sub-nodes
#> Node 5: Saving /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node6.RData
#> Node 5: Saving /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node7.RData
#> Node 5: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 5: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 5: Done!
#> Time difference of 0.149466 secs
#> Node 6: Start the process
#> Node 6: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 6: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/condition.RData
#> Node 6: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/rawdata.RData
#> Node 6: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node6.RData
#> Node 6: Check for splitting
#> Node 6: Reducing matrix
#> Node 6: EigenFit = 0.0221170820186423, Threshold = 0.18, no. significant PCs = 
#> Node 6: No split was performed because EigenFit is lower than threshold
#> Node 6: Return status 1
#> Node 6: No split was performed, Status=1
#> Node 6: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/leafnode.RData
#> Node 6: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 6: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 6: Done!
#> Time difference of 0.05671692 secs
#> Node 7: Start the process
#> Node 7: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 7: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/condition.RData
#> Node 7: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/rawdata.RData
#> Node 7: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/node7.RData
#> Node 7: Check for splitting
#> Node 7: Reducing matrix
#> Node 7: EigenFit = 0.0367738545252401, Threshold = 0.18, no. significant PCs = 
#> Node 7: No split was performed because EigenFit is lower than threshold
#> Node 7: Return status 1
#> Node 7: No split was performed, Status=1
#> Node 7: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/leafnode.RData
#> Node 7: Loading /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 7: Updating /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/RData/tree.RData
#> Node 7: Done!
#> Time difference of 0.0537498 secs
#> In post process step
#> Exporting node 2 as group 1
#> Exporting node 3 as group 2
#> Exporting node 4 as group 3
#> Exporting node 6 as group 4
#> Exporting node 7 as group 5
#> Note: save as /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output/groups.txt
#> The result files were saved at:  /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output 
#> Total runtime is 3.20907402038574 sec
```

The function `ipcaps` does unsupervised clustering, and here is the
result:

``` r
table(my.cluster1$cluster$label, my.cluster1$cluster$group)
#>           
#>             1  2  3  4  5
#>   outlier3  1  1  1  0  0
#>   pop1      0  0  0 50  0
#>   pop2      0  0  0  0 50
```

The output directory will be indicated in the console or in
`my.cluster1$output.dir`. All result files are saved in the output directory. You can navigate
to check the `html` visualizations there.

``` r
print(my.cluster1$output.dir)
#> [1] "/var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpfrFxIQ/cluster_output"

list.files(my.cluster1$output.dir)
#> [1] "RData"                     "groups.txt"               
#> [3] "images"                    "tree_scatter_cluster.html"
#> [5] "tree_scatter_label.html"   "tree_scree.html"          
#> [7] "tree_text.html"
```

## About

-   Prof. Kristel Van Steen, visit
    <a href="http://bio3.giga.ulg.ac.be/" border=0 style="border:0; text-decoration:none; outline:none"><img width="40px" src="man/figures/bio3_logo.png" align="center" /></a><br />
-   Kridsadakorn Chaichoompu, visit
    <a href="https://www.biostatgen.org/" border=0 style="border:0; text-decoration:none; outline:none"><img width="110px" src="man/figures/biostatgen_logo.png" align="center" /></a><br />
