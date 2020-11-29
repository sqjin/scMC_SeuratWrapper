# scMC: Integrating and comparing multiple single cell genomic datasets

## Capabilities
- scMC is an R toolkit for integrating and comparing multiple single cell genomic datasets from single cell RNA-seq and ATAC-seq experiments across different conditions, time points and tissues. 
- scMC exhibits superior performance in detecting context-shared and -specific biological signals, particularly noticeable for the datasets with imbalanced cell population compositions across interrelated biological conditions. 
- scMC learns a shared reduced dimensional embedding of cells that retains the biological variation while removing the technical variation. This shared embedding can enhance a variety of single cell analysis tasks, such as low-dimensional visualization, cell clustering and pseudotemporal trajectory inference. 

## Installation
scMC R package can be easily installed from Github using devtools:  

```
devtools::install_github("sqjin/scMC_SeuratWrapper")
```
### Installation of other dependencies
- Install Leiden python pacakge for identifying cell clusters: ```pip install leidenalg```. Please check [here](https://github.com/vtraag/leidenalg) if you encounter any issue.


## Tutorials
Please check the tutorial directory of the repo.

- [R Markdown: Demo of scMC Seurat Wrapper (in-house, SJ2020) ](https://htmlpreview.github.io/?https://github.com/sqjin/scMC_SeuratWrapper/blob/master/tutorial/demo_scMC_SeuratWrapper_SJ2020.html)

- [R code: Demo of scMC Seurat Wrapper (in-house, SJ2020) ](https://htmlpreview.github.io/?https://github.com/sqjin/scMC_SeuratWrapper/blob/master/tutorial/demo_scMC_SeuratWrapper_SJ2020.R)


## Help
If you have any problems, comments or suggestions, please contact us at Lihua Zhang (lihuaz1@uci.edu).


