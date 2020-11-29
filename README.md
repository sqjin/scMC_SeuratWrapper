# scMC: Integrating and comparing multiple single cell genomic datasets


scMC is an R toolkit for integrating and comparing multiple single cell genomic datasets across different experiments. scMC learns the biological variation by explicitly subtracting the inferred technical variation.

scMC outputs a corrected data by projecting cells into a shared embedding space, which can enhance a variety of single cell analysis tasks, such as low-dimensional visualization, cell clustering and pseudotemporal trajectory inference. 

## Installation
scMC R package can be easily installed from Github using devtools:  

```
devtools::install_github("sqjin/scMC_SeuratWrapper")
```

## Vignettes
Please check the walkthrough directory of the repo.


## Help
If you have any problems, comments or suggestions, please contact us at Lihua Zhang (lihuaz1@uci.edu).


