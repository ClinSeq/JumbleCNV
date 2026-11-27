FROM rocker/r-ver:4.4.2

LABEL org.opencontainers.image.title="JumbleCNV" \
      org.opencontainers.image.description="Copy number analysis of short read sequencing data" \
      org.opencontainers.image.source="https://github.com/ClinSeq/JumbleCNV" \
      org.opencontainers.image.licenses="Apache-2.0"

# System libraries for Rsamtools (htslib) and curl/xml based Bioconductor deps; pandoc is the rendering backend
# rmarkdown needs for the Frankenplot HTML report (Sarath Murugan)
RUN apt-get update && apt-get install -y --no-install-recommends \
        libcurl4-openssl-dev \
        libssl-dev \
        libxml2-dev \
        zlib1g-dev \
        libbz2-dev \
        liblzma-dev \
        pandoc \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/Jumble

# 1. Install CRAN/Bioconductor dependencies from DESCRIPTION only, plus the suggested packages the command-line
#    scripts (optparse) and the Frankenplot report (rmarkdown, knitr) need, so this expensive layer stays cached when
#    only R code changes.
COPY DESCRIPTION .
RUN Rscript -e 'install.packages("pak", repos = sprintf("https://r-lib.github.io/p/pak/stable/%s/%s/%s", .Platform$pkgType, R.Version()$os, R.Version()$arch))' \
    && Rscript -e 'pak::local_install_deps(dependencies = "hard")' \
    && Rscript -e 'pak::pkg_install(c("optparse", "rmarkdown", "knitr"))' \
    && rm -rf /tmp/* /root/.cache

# 2. Install the JumbleCNV package itself
COPY . .
RUN R CMD INSTALL --no-multiarch --without-keep.source . \
    && Rscript -e 'library(JumbleCNV)' \
    && chmod +x /usr/local/lib/R/site-library/JumbleCNV/scripts/*.R

# Command-line wrappers (jumble-run.R, jumble-count.R, ...) on PATH
ENV PATH="/usr/local/lib/R/site-library/JumbleCNV/scripts:${PATH}"


CMD ["R"]
