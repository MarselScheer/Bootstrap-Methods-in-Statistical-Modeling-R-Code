# Bootstrap-Methods-in-Statistical-Modeling-R-Code

This repo holds the R code exactly as contained in the book [Bootstrap Methods in Statistical Modeling](https://tbd). 

# Generate results from the book

In order reproduce the results of a chapter you need:

- bash
- GNU make
- Docker (the necessary image will be downloaded)
- 4 CPUs

Use the following make target

```
make generate chapter=2
```

This will execute the R-code `src/chapter_2.r` in the docker container. Since the downloaded docker image was also used to compile the book, executing the code in the docker container should reproduce the results from the book.

# Notes

1. In case you dont want to use the docker image see below for the R and package versions.
2. The data is stored in `data/`, however some chapters expect a `day.csv` in the folder `src/`, therefore `src/` contains a symbolic link to `data/day.csv`. Currently windows does not support symbolic links and therefore you would need to copy `data/day.csv` to `src/` when running on windows.

# Versions

R-Version: 4.6.0

Packages:
```
       actuar     ADGofTest         arrow       askpass    assertthat 
      "3.3-7"         "0.3"      "24.0.0"       "1.2.1"       "0.2.1" 
    backports     base64enc   BiocManager           bit         bit64 
      "1.5.1"       "0.1-6"     "1.30.27"       "4.6.0"       "4.8.2" 
         blob       bootGOF          brew          brio         broom 
      "1.3.0"       "0.1.1"      "1.0-10"       "1.1.5"      "1.0.13" 
        bslib        cachem         callr    cellranger     checkmate 
     "0.11.0"       "1.1.0"       "3.8.0"       "1.1.0"       "2.3.4" 
          cli         clipr    colorspace    commonmark    conflicted 
      "3.6.6"       "0.8.1"       "2.1-2"       "2.0.0"       "1.2.0" 
       copula       cowplot         cpp11        crayon   credentials 
      "1.1-7"       "1.2.0"       "0.5.5"       "1.5.3"       "2.0.3" 
         curl    data.table           DBI        dbplyr          desc 
      "7.1.0"      "1.18.4"       "1.3.0"       "2.5.2"       "1.4.3" 
     devtools       diffobj        digest        docopt       downlit 
      "2.5.2"       "0.3.6"      "0.6.39"       "0.7.2"       "0.4.5" 
        dplyr        dtplyr        duckdb      ellipsis      evaluate 
      "1.2.1"       "1.3.3"       "1.5.2"       "0.3.3"       "1.0.5" 
       expint         fansi        farver       fastmap   fontawesome 
      "0.2-1"       "1.0.7"       "2.1.2"       "1.2.0"       "0.5.3" 
      forcats            fs           fst       fstcore        gargle 
      "1.0.1"       "2.1.0"       "0.9.8"      "0.10.0"       "1.6.1" 
     generics          gert        GGally       ggplot2       ggstats 
      "0.1.4"       "2.3.1"       "2.4.0"       "4.0.3"      "0.13.0" 
           gh      gitcreds          glue   googledrive googlesheets4 
      "1.6.0"       "0.1.2"       "1.8.1"       "2.1.2"       "1.1.2" 
          gsl        gtable         haven         highr           hms 
      "2.1-9"       "0.3.6"       "2.5.5"        "0.12"       "1.1.4" 
    htmltools   htmlwidgets        httpuv          httr         httr2 
      "0.5.9"       "1.6.4"      "1.6.17"       "1.4.8"       "1.2.2" 
          ids           ini       isoband     jquerylib      jsonlite 
      "1.0.1"       "0.3.1"       "0.3.0"       "0.1.4"       "2.0.0" 
        knitr      labeling        Lahman         later     lifecycle 
       "1.51"       "0.4.3"      "14.0-0"       "1.4.8"       "1.0.5" 
      littler     lubridate      magrittr       memoise          mime 
     "0.3.23"       "1.9.5"       "2.0.5"       "2.0.1"        "0.13" 
       miniUI    minpack.lm        modelr       mvtnorm      numDeriv 
      "0.1.2"       "1.2-4"      "0.1.11"       "1.4-1"  "2016.8-1.1" 
 nycflights13       openssl          otel           pak     patchwork 
      "1.0.2"       "2.4.2"       "0.2.0"      "0.10.0"       "1.3.2" 
        pcaPP        pillar      pkgbuild     pkgconfig       pkgdown 
      "2.0-5"      "1.11.1"       "1.4.8"       "2.0.3"       "2.2.0" 
      pkgload        praise   prettyunits      processx       profvis 
      "1.5.3"       "1.0.0"       "1.2.0"       "3.9.0"       "0.4.0" 
     progress      promises            ps       pspline         purrr 
      "1.2.3"       "1.5.0"       "1.9.3"      "1.0-21"       "1.2.2" 
           R6          ragg      rappdirs     rcmdcheck  RColorBrewer 
      "2.6.1"       "1.5.2"       "0.3.4"       "1.4.0"       "1.1-3" 
         Rcpp         readr        readxl       rematch      rematch2 
  "1.1.1-1.1"       "2.2.0"       "1.5.0"       "2.0.0"       "2.1.2" 
       reprex         rlang      RMariaDB     rmarkdown      roxygen2 
      "2.1.1"       "1.2.0"       "1.3.5"        "2.31"       "8.0.0" 
    RPostgres     rprojroot       RSQLite    rstudioapi     rversions 
     "1.4.10"       "2.1.1"      "3.53.1"      "0.19.0"       "3.0.0" 
        rvest            S7          sass        scales       selectr 
      "1.0.5"       "0.2.2"      "0.4.10"       "1.4.0"       "0.5-1" 
  sessioninfo         shiny       simTool   sourcetools    stabledist 
      "1.2.4"      "1.13.0"       "1.1.9"     "0.1.7-2"       "0.7-2" 
      stringi       stringr           sys   systemfonts      testthat 
      "1.8.7"       "1.6.0"       "3.4.3"       "1.3.2"       "3.3.2" 
  textshaping        tibble         tidyr    tidyselect     tidyverse 
      "1.0.5"       "3.3.1"       "1.3.2"       "1.2.1"       "2.0.0" 
   timechange       tinytex          tzdb    urlchecker       usethis 
      "0.4.0"        "0.60"       "0.5.0"       "1.0.1"       "3.2.1" 
         utf8          uuid         vctrs   viridisLite         vroom 
      "1.2.6"       "1.2-2"       "0.7.3"       "0.4.3"       "1.7.1" 
        waldo       webshot       whisker         withr          xfun 
      "0.6.2"       "0.5.5"       "0.4.1"       "3.0.2"        "0.58" 
         xml2         xopen        xtable          yaml           zip 
      "1.5.2"       "1.0.1"       "1.8-8"      "2.3.12"       "3.0.0" 
         base          boot         class       cluster     codetools 
      "4.6.0"      "1.3-32"      "7.3-23"     "2.1.8.2"      "0.2-20" 
     compiler      datasets       foreign      graphics     grDevices 
      "4.6.0"       "4.6.0"      "0.8-91"       "4.6.0"       "4.6.0" 
         grid    KernSmooth       lattice          MASS        Matrix 
      "4.6.0"     "2.23-26"      "0.22-9"      "7.3-65"       "1.7-5" 
      methods          mgcv          nlme          nnet      parallel 
      "4.6.0"       "1.9-4"     "3.1-169"      "7.3-20"       "4.6.0" 
        rpart       spatial       splines         stats        stats4 
     "4.1.27"      "7.3-18"       "4.6.0"       "4.6.0"       "4.6.0" 
     survival         tcltk         tools         utils 
      "3.8-6"       "4.6.0"       "4.6.0"       "4.6.0" 
```
