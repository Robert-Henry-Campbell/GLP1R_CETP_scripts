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

after this, each script should run normally. Results for the pre-MR-PheWAS will be written to their local directory, except for the negative control of GLP1R expression, which goes to /3-output/glp1r-expression. Results from MR-PheWAS will be written to /3-output/. 

Notes: 

To run the positive and negative outcome control MR of CETP, you will need:
1. an internet connection
2. an openGWAS API token (https://api.opengwas.io/api/)

The negative outcome control of GLP1R expression needs neither; its data are in the repository.

To run the both-sex MR-PheWAS analyses, you will need:
1. an internet connection
2. an openGWAS API token (https://api.opengwas.io/api/)
3. approximately 10gb of available space for downloaded files and results

To run the sex-specific MR-PheWAS analyses, you will need:
1. a high speed internet connection
2. an openGWAS API token (https://api.opengwas.io/api/)
3. approximately 800gb of available space for downloaded files and results. Please allow several days for the download of the NEALE lab GWAS summary statistics. 

To run the MR-PheWAS of GLP1R expression, for both sexes, women and men:

R:
###
Sys.setenv(ARDMR_CACHE_DIR = "FOLDER FOR DOWNLOADS AND RESULTS")
source("2-MR-PheWAS/glp1r-expression/2_fill_cache.R")
source("2-MR-PheWAS/glp1r-expression/3_mr_phewas.R")
source("2-MR-PheWAS/glp1r-expression/4_collect_results.R")
###

You will need:
1. an internet connection
2. PLINK 1.9 (https://www.cog-genomics.org/plink/), or the R package genetics.binaRies: install.packages("genetics.binaRies", repos = "https://mrcieu.r-universe.dev")
3. approximately 10gb of available space for downloaded files and results
4. about four hours

It needs no token and not the 800gb of GWAS files. The instruments, and their effects on every disease, are in the data folder of 2-MR-PheWAS/glp1r-expression; 1_instruments.R selects the instruments, and the scripts named 0_ show how the data were extracted. The one part that uses whole GWAS files is colocalization in women and men: ardmr looks for the file of each disease with P < 0.05 (590mb each, https://www.nealelab.is/uk-biobank) in the folder neale_sumstats of ARDMR_CACHE_DIR, and leaves this check out if it is not there.

The Python scripts 5_figure_2.py and 6_glp1r_category_consolidated.py (pandas and matplotlib) draw Figures 2 and 5. Scripts 4 to 6 also read the runs of the T2D-scaled and BMI-scaled GLP1R instruments. Tables, figures, methods.md and results.md are in /3-output/glp1r-expression.

The GLP1R expression results of the paper come from 2-MR-PheWAS/glp1r-expression. The scripts in 2-MR-PheWAS/prephenoscanner and 2-MR-PheWAS/postphenoscanner that name GLP1R use an older set of instruments.

To run the MR-PheWAS of CETP, for both sexes, women and men:

R:
###
Sys.setenv(ARDMR_CACHE_DIR = "FOLDER FOR DOWNLOADS AND RESULTS")
source("2-MR-PheWAS/cetp/2_fill_cache.R")
source("2-MR-PheWAS/cetp/3_mr_phewas.R")
###

You will need the same as for GLP1R expression, and about an hour. It needs no token and not the 800gb of GWAS files. The data folder of 2-MR-PheWAS/cetp holds the published instruments, the CETP region of the GWAS of CETP concentration, and the effects of the instruments on every disease; the scripts named 0_ show how the last two were extracted. All results are in the direction of a CETP inhibitor: 1_instruments.R gives the published effects the opposite sign, so that every effect is per SD decrease in CETP.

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
