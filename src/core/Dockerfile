FROM bioconductor/bioconductor_docker:RELEASE_3_18-R-4.3.3

# User arguments for build (optional)
ARG USER_ID=1000
ARG GROUP_ID=1000

# Set the working directory in the container
WORKDIR /workspace

# Install system dependencies
RUN apt-get update && apt-get install -y \
  libhdf5-dev \
  libgsl-dev \
  libgdal-dev \
  libgeos-dev \
  libproj-dev \
  libxml2-dev \
  libudunits2-dev \
  libgsl-dev \
  libopenblas-dev \
  libblas-dev \
  liblapack-dev \
  gfortran \
  && rm -rf /var/lib/apt/lists/*

# CRAN packages with versions (install via remotes::install_version)
RUN R -e "options(repos = c(CRAN = 'https://cloud.r-project.org')); library(remotes); \
cran_pkgs <- c( \
  'abind=1.4-8', 'admisc=0.38', 'AnnotationFilter=1.26.0', 'ape=5.8-1', \
  'aplot=0.2.5', 'arm=1.14-4', 'askpass=1.2.1', 'aweSOM=1.3', 'backports=1.5.0', 'base64enc=0.1-3', \
  'beanplot=1.3.1', 'BH=1.87.0-1', 'BIFIEsurvey=3.6-6', 'brio=1.1.5', 'broman=0.84', 'broom=1.0.8', \
  'bslib=0.9.0', 'cachem=1.1.0', 'callr=3.7.6', 'car=3.1-3', 'carData=3.0-5', 'caret=6.0-94', \
  'caTools=1.18.3', 'CDM=8.2-6', 'cellranger=1.1.0', 'checkmate=2.3.2', \
  'classInt=0.4-11', 'cli=3.6.5', 'clipr=0.8.0', 'clock=0.7.3', 'cluster=2.1.8.1', \
  'cmm=1.0', 'coda=0.19-4.1', 'coin=1.4-3', 'colorspace=2.1-1', 'commonmark=1.9.5', 'conflicted=1.2.0', \
  'corpcor=1.6.10', 'corrplot=0.95', 'covr=3.6.4', 'cowplot=1.1.3', 'cpp11=0.5.2', 'crayon=1.5.3', \
  'crosstalk=1.2.1', 'cubature=2.1.2', 'curl=6.2.2', 'data.table=1.17.0', 'datawizard=1.0.2', \
  'DBI=1.2.3', 'dbplyr=2.5.0', 'deldir=2.0-4', 'Deriv=4.1.6', 'desc=1.4.3', \
  'diagram=1.6.5', 'dichromat=2.0-0.1', 'diffobj=0.3.6', 'digest=0.6.37', 'doBy=4.6.26', \
  'dotCall64=1.2', 'downloader=0.4.1', 'dplyr=1.1.4', 'DT=0.33', 'dtplyr=1.3.1', 'e1071=1.7-13', \
  'ellipsis=0.3.2', 'evaluate=1.0.3', 'fansi=1.0.6', 'farver=2.1.2', \
  'fastmap=1.2.0', 'fastmatch=1.1-6', 'fields=16.3.1', 'filelock=1.0.3', 'fontawesome=0.5.3', \
  'forcats=1.0.0', 'foreach=1.5.2', 'foreign=0.8-90', 'formatR=1.14', 'Formula=1.2-5', 'fs=1.6.6', \
  'futile.logger=1.4.3', 'futile.options=1.0.1', 'future=1.40.0', 'future.apply=1.11.3', \
  'gargle=1.5.2', 'generics=0.1.3', 'ggforce=0.4.2', 'ggfun=0.1.8', 'ggnewscale=0.5.1', \
  'ggplot2=3.5.2', 'ggplotify=0.1.2', 'ggpubr=0.6.0', 'ggraph=2.2.1', 'ggrepel=0.9.6', 'ggsci=3.2.0', \
  'ggsignif=0.6.4', 'glmnet=4.1-8', 'globals=0.17.0', 'glue=1.8.0', 'googledrive=2.1.1', \
  'googlesheets4=1.1.1', 'gower=1.0.2', 'gplots=3.2.0', 'graphlayouts=1.2.2', \
  'gridExtra=2.3', 'gridGraphics=0.5-1', 'gtable=0.3.6', 'gtools=3.9.5', 'gUtils=0.2.0', \
  'hardhat=1.4.1', 'haven=2.5.4', 'here=1.0.1', 'highr=0.11', 'Hmisc=5.2-3', 'hms=1.1.3', 'htmlTable=2.4.3', \
  'htmltools=0.5.8.1', 'htmlwidgets=1.6.4', 'httpuv=1.6.16', 'httr=1.4.7', 'httr2=1.1.2', 'ids=1.0.1', 'igraph=2.1.4', \
  'inline=0.3.21', 'insight=1.2.0', 'interp=1.1-6', 'ipred=0.9-15', 'IRdisplay=1.1', 'isoband=0.2.7', \
  'iterators=1.0.14', 'jomo=2.7-6', 'jpeg=0.1-11', 'jquerylib=0.1.4', 'jsonlite=2.0.0', \
  'kernlab=0.9-33', 'knitr=1.50', 'kohonen=3.0.12', 'labeling=0.4.3', 'lambda.r=1.2.4', 'later=1.4.2', \
  'lattice=0.22-7', 'latticeExtra=0.6-30', 'lava=1.8.1', 'lavaan=0.6-19', 'lazyeval=0.2.2', 'libcoin=1.0-10', \
  'lifecycle=1.0.4', 'listenv=0.9.1', 'lme4=1.1-37', 'locfit=1.5-9.12', 'lubridate=1.9.4', 'magrittr=2.0.3', \
  'maps=3.4.2.1', 'Matrix=1.6-5', 'matrixStats=1.5.0', \
  'MCMCglmm=2.36', 'mdmb=1.9-22', 'memoise=2.0.1', 'mgcv=1.9-3', 'mi=1.1', 'mice=3.17.0', 'miceadds=3.17-44', \
  'microbenchmark=1.5.0', 'mime=0.13', 'minqa=1.2.8', 'mipfp=3.2.1', 'mitml=0.4-5', 'mitools=2.4', 'mnormt=2.1.1', \
  'ModelMetrics=1.2.2.2', 'modelr=0.1.11', 'modeltools=0.2-24', 'multcomp=1.4-28', 'munsell=0.5.1', 'mvtnorm=1.3-3', \
  'nlme=3.1-168', 'nlopt=0.1.1', 'nloptr=2.2.1', 'nnet=7.3-20', 'numDeriv=2016.8-1.1', 'OpenMx=2.21.13', 'openssl=2.3.2', \
  'ordinal=2023.12-4.1', 'pan=1.9', 'parallelly=1.43.0', 'party=1.3-18', 'patchwork=1.3.0', 'pbapply=1.7-2', \
  'pbdZMQ=0.3-14', 'pbivnorm=0.6.0', 'pbkrtest=0.5.4', 'pbv=0.5-47', 'pillar=1.10.2', 'pkgbuild=1.4.7', \
  'pkgconfig=2.0.3', 'pkgload=1.4.0', 'plogr=0.2.0', 'plotrix=3.8-4', 'pls=2.8-5', 'plyr=1.8.9', 'plyranges=1.22.0', \
  'png=0.1-8', 'polspline=1.1.25', 'polyclip=1.10-7', 'polycor=0.8-1', 'polynom=1.4-1', 'praise=1.0.0', \
  'prettyunits=1.2.0', 'pROC=1.18.5', 'processx=3.8.6', 'prodlim=2025.04.28', 'progress=1.2.3', 'progressr=0.15.1', \
  'promises=1.3.2', 'proto=1.0.0', 'proxy=0.4-27', 'ps=1.9.1', 'purrr=1.0.4', 'quadprog=1.5-8', \
  'quantmod=0.4.27', 'quantreg=6.1', 'R6=2.6.1', 'ragg=1.4.0', 'randomForest=4.7-1.2', 'ranger=0.17.0', \
  'rappdirs=0.3.3', 'rbibutils=2.3', 'rclipboard=0.2.1', 'RColorBrewer=1.1-3', 'Rcpp=1.0.14', \
  'RcppArmadillo=14.4.2-1', 'RcppEigen=0.3.4.0.2', 'RcppParallel=5.1.10', 'RcppTOML=0.2.3', 'RCurl=1.98-1.17', \
  'Rdpack=2.6.4', 'reader=1.0.6', 'readODS=2.3.2', 'readr=2.1.5', 'readxl=1.4.5', 'recipes=1.3.0', 'reformulas=0.4.1', \
  'rematch=2.0.0', 'rematch2=2.1.2', 'remotes=2.5.0', 'repr=1.1.7', 'reprex=2.1.1', 'reshape2=1.4.4', 'restfulr=0.0.15', \
  'reticulate=1.42.0', 'rex=1.2.1', 'rjson=0.2.23', 'rlang=1.1.6', 'rmarkdown=2.29', 'rmutil=1.1.10', \
  'rols=2.30.2', 'rpart=4.1.24', 'rpf=1.0.15', 'rprojroot=2.0.4', 'Rsolnp=1.16', 'RSQLite=2.3.11', \
  'rstatix=0.7.2', 'rstudioapi=0.17.1', 'rvest=1.0.4', \
  'sandwich=3.1-1', 'sass=0.4.10', 'scales=1.4.0', 'scatterpie=0.2.4', 'selectr=0.4-2', 'sem=3.1-16', 'semTools=0.5-7', \
  'shadowtext=0.1.4', 'shape=1.4.6.1', 'shiny=1.10.0', 'sirt=4.1-15', 'sjlabelled=1.2.0', 'snow=0.4-4', 'sourcetools=0.1.7-1', \
  'spam=2.11-1', 'SparseM=1.84-2', 'sparsevctrs=0.3.3', 'splines=4.3.3', 'SQUAREM=2021.1', \
  'StanHeaders=2.32.10', 'stringi=1.8.7', 'stringr=1.5.1', 'strucchange=1.5-4', \
  'survival=3.8-3', 'synthpop=1.9-1', 'sys=3.4.3', 'systemfonts=1.2.3', 'TAM=4.2-21', 'tensorA=0.36.2.1', 'testthat=3.2.3', \
  'textshaping=1.0.1', 'TH.data=1.1-3', 'tibble=3.2.1', 'tidygraph=1.3.1', 'tidyr=1.3.1', 'tidyselect=1.2.1', \
  'tidytree=0.4.6', 'tidyverse=2.0.0', 'timechange=0.3.0', 'timeDate=4041.110', 'tinytex=0.57', 'treeio=1.26.0', \
  'truncnorm=1.0-9', 'TTR=0.24.4', 'tweenr=2.0.3', 'tzdb=0.5.0', 'ucminf=1.2.2', 'UpSetR=1.4.0', 'utf8=1.2.5', \
  'vctrs=0.6.5', 'viridis=0.6.5', 'viridisLite=0.4.2', 'vroom=1.6.5', 'waldo=0.6.1', \
  'withr=3.0.2', 'xfun=0.52', 'XML=3.99-0.18', 'xml2=1.3.8', 'xtable=1.8-4', 'xts=0.14.1', 'yaml=2.3.10', \
  'yulab.utils=0.2.0', 'zip=2.3.2', 'zoo=1.8-14' \
); \
pkg_versions <- lapply(strsplit(cran_pkgs, '='), function(x) setNames(x[2], x[1])); \
for(spec in pkg_versions) { \
  pkg_name <- names(spec)[1]; \
  pkg_version <- unname(spec)[1]; \
  if(!pkg_name %in% installed.packages()[,'Package']) { \
    if(!is.na(pkg_version) && pkg_version != '') { \
      tryCatch(install_version(pkg_name, version = pkg_version, repos = 'https://cloud.r-project.org', upgrade = 'never'), error = function(e) cat('Failed:', pkg_name, pkg_version, '\n')); \
    } else { \
      install.packages(pkg_name, repos = 'https://cloud.r-project.org'); \
    } \
  } \
}"

# Bioconductor packages (install via BiocManager::install)
# Note: BiocManager::install() does NOT support package-level version pinning
# Version pinning is only available per-Bioconductor-release; packages will install
# at the versions available in Bioconductor 3.18 (R 4.3.3)
RUN R -e "library(BiocManager); \
bioc_pkgs <- c('AnnotationDbi', 'AnnotationFilter', 'Biobase', 'BiocFileCache', 'BiocGenerics', \
  'BiocIO', 'BiocParallel', 'biomaRt', 'Biostrings', 'biovizBase', 'BRGenomics', 'BSgenome', \
  'BSgenome.Hsapiens.UCSC.hg19', 'ChIPseeker', 'DelayedArray', 'DESeq2', 'DOSE', 'ensembldb', \
  'enrichplot', 'fgsea', 'GenomeInfoDb', 'GenomicAlignments', 'GenomicFeatures', 'GenomicRanges', \
  'GOSemSim', 'Gviz', 'HDO.db', 'KEGGREST', 'org.Hs.eg.db', 'ProtGenerics', 'plyranges', \
  'qvalue', 'Rhtslib','rols', 'Rsamtools', 'rtracklayer', 'S4Arrays', 'S4Vectors', 'SNPlocs.Hsapiens.dbSNP144.GRCh37', \
  'SparseArray', 'SummarizedExperiment', 'TxDb.Hsapiens.UCSC.hg19.knownGene', \
  'VariantAnnotation', 'XVector', 'zlibbioc' \
); \
missing_pkgs <- bioc_pkgs[!bioc_pkgs %in% installed.packages()[,'Package']]; \
if(length(missing_pkgs) > 0) { \
  install(missing_pkgs, update = FALSE, ask = FALSE) \
}"

RUN set -eux; if getent group "$GROUP_ID" >/dev/null 2>&1; then :; else groupadd -g "$GROUP_ID" user; fi; if getent passwd "$USER_ID" >/dev/null 2>&1; then if getent passwd user >/dev/null 2>&1; then :; else useradd -m -s /bin/bash user; fi; else useradd -u "$USER_ID" -g "$GROUP_ID" -m -s /bin/bash user; fi; chown -R "$USER_ID":"$GROUP_ID" /workspace

