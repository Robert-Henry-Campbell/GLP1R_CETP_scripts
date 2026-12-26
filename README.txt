To reproduce the environment:

BASH:
###
git clone https://github.com/Robert-Henry-Campbell/GLP1R_CETP_scripts.git
cd GLP1R_CETP_scripts
R
###

R:
###
install.packages("renv")   # if needed
renv::restore()            # reads renv.lock and installs the same package versions
###

after this, each script should run normally. Results for the pre-MR-PheWAS will be written to their local directory. Results from MR-PheWAS will be written to /3-output/. 

Notes: 

To run the positive and negative outcome control MR, you will need:
1. an internet connection
2. an openGWAS API token (https://api.opengwas.io/api/)


To run the both-sex MR-PheWAS analyses, you will need:
1. an internet connection
2. an openGWAS API token (https://api.opengwas.io/api/)
3. approximately 10gb of available space for downloaded files and results

To run the sex-specific MR-PheWAS analyses, you will need:
1. a high speed internet connection
2. an openGWAS API token (https://api.opengwas.io/api/)
3. approximately 800gb of available space for downloaded files and results. Please allow several days for the download of the NEALE lab GWAS summary statistics. 

To run the colocalization of the MR-PheWAS and the MR of GLP1R on the general genetic factor for age-related disease:

R:
###
source("2-MR-PheWAS/run_colocalization_and_ageing_factor.R")
###

This needs no token and downloads only R packages. The data taken from the MR-PheWAS runs and the GWAS files are in the data folders of 2-MR-PheWAS/colocalization and 2-MR-PheWAS/general-ageing-factor; the scripts named 0_ show how they were extracted. Tables, figures with their legends and plotted values, methods.md and results.md are in /3-output/colocalization and /3-output/general-ageing-factor. A colocalization test passes if H4 > H3.

To run the replication of the effect of GLP1R expression on polyarthrosis in the Million Veteran Program:

R:
###
source("2-MR-PheWAS/mvp-replication/1_mr.R")
source("2-MR-PheWAS/mvp-replication/2_figure.R")
###

This needs no token and no downloads. The data folder of 2-MR-PheWAS/mvp-replication holds two GWAS of the Million Veteran Program (GWAS Catalog GCST90479027 and GCST90476254, European ancestry) for chromosome 6, 38 to 40 Mb, GRCh37. The estimates, the figure with its legend and plotted values, methods.md and results.md are in /3-output/mvp-replication.
