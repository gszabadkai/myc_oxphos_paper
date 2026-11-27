# The analysis in a Linux container: R 4.6.1, the system libraries the packages of
# renv.lock need, the environment restored from scratch by renv::restore(), and the
# repository. The default command runs the whole analysis (README.md, "How to run").
#
#   docker build -t myc_oxphos_paper .
#   mkdir -p data/external
#   docker run --rm -v "$PWD/data/external:/myc_oxphos_paper/data/external" \
#     myc_oxphos_paper 2>&1 | tee run_all.log
#
# data/external/ is a mounted volume: run_all.R fetches into it the open downloads that
# are missing (data/fetch_external.R) and verifies every file against data/checksums.txt.
# Without the two METABRIC files it runs the checkpoint route. To compare the run's plotted
# data with the committed files, mount source_data/ as well
# (-v "$PWD/source_data:/myc_oxphos_paper/source_data") and run `git diff --stat
# source_data/` afterwards.
FROM rocker/r-ver:4.6.1

# System libraries, derived from the SystemRequirements fields of the 174 packages in
# renv/library (the same 174 as renv.lock), mapped to Ubuntu packages by the rules renv
# 1.3.1 bundles: renv::sysreqs(packages = <the 174>, source = "library",
# recursive = FALSE, distro = "ubuntu:24.04"). 16 packages declare a requirement; three
# name only a C or C++ standard, which the compilers of rocker/r-ver meet (BiocParallel,
# locfit, sparseMatrixStats). The other 13:
#   cmake                 nloptr (builds its bundled NLopt when no system NLopt is found)
#   gsfonts               magick
#   libcurl4-openssl-dev  curl
#   libicu-dev            stringi (optional: without it stringi builds its bundled ICU)
#   libmagick++-dev       magick
#   libpng-dev            png
#   libssl-dev            curl, openssl
#   libxml2-dev           XML
#   make                  h5mread, lpsymphony, minqa, rhdf5, rhdf5filters ("GNU make")
# Also installed, though no package declares them:
#   curl                  not a library: the download tool renv is set to use below
#                         (RENV_DOWNLOAD_METHOD=curl); rocker/r-ver does not ship it, and
#                         renv then calls a missing executable (first build's log)
#   zlib1g-dev            XVector, data.table: their binaries in renv/library link the
#                         system zlib (otool -L; so do those of curl, png, XML and magick)
#   pkg-config            not a library: the configure scripts of curl, magick, openssl
#                         and stringi look the libraries above up with it
# Not installed: libx11-dev, which the rules derive for clipr: clipr is pure R and needs
# an X11 clipboard tool only to reach the clipboard, which nothing here does.
# The compilers (gcc, g++, gfortran) come with rocker/r-ver.
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
      cmake \
      curl \
      gsfonts \
      libcurl4-openssl-dev \
      libicu-dev \
      libmagick++-dev \
      libpng-dev \
      libssl-dev \
      libxml2-dev \
      make \
      pkg-config \
      zlib1g-dev \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /myc_oxphos_paper

# The environment first, from the lockfile alone, so that this layer is rebuilt only when
# one of these files changes. .Rprofile activates renv, which bootstraps itself (the
# version activate.R names) and installs every package of renv.lock from CRAN and
# Bioconductor 3.23. No cache: the packages go into renv/library itself.
ENV RENV_CONFIG_CACHE_ENABLED=FALSE
COPY renv.lock DESCRIPTION .Rprofile ./
COPY renv/activate.R renv/settings.json renv/
# Downloads of large tarballs were cut off at R's 60-second default.
ENV R_DEFAULT_INTERNET_TIMEOUT=600 RENV_DOWNLOAD_METHOD=curl
RUN MAKEFLAGS="-j$(nproc)" Rscript -e 'renv::restore(prompt = FALSE)'
RUN Rscript -e 'stopifnot(renv::status()$synchronized)'

# Then the repository (.dockerignore keeps out output/, data/external/, renv/library/,
# .git and what else .gitignore keeps out of a clone). Without .git, here::here() takes
# the working directory as the root, which run_all.R checks before it starts.
COPY . .

VOLUME ["/myc_oxphos_paper/data/external"]

CMD ["Rscript", "run_all.R"]
