#!/bin/sh
set -eu
cd "$(dirname "$0")"
export INPUT="${INPUT:-/tmp/v65-ref-input}"
mkdir -p "$INPUT/libR"
fetch() {
  if [ ! -s "$INPUT/$1" ]; then
    curl -fLsS --retry 2 "$2" -o "$INPUT/$1"
  fi
}
fetch series.txt.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE267nnn/GSE267331/matrix/GSE267331_series_matrix.txt.gz
fetch mmc5.xlsx https://ars.els-cdn.com/content/image/1-s2.0-S0091674924006067-mmc5.xlsx
here="$PWD"
(cd "$INPUT" && shasum -a 256 -c "$here/inputs.sha256")
Rscript -e 'path=file.path(Sys.getenv("INPUT"),"libR"); .libPaths(c(path,.libPaths())); if (!requireNamespace("limma",quietly=TRUE)) install.packages(c("statmod","limma"),lib=path,repos=c("https://cloud.r-project.org","https://bioconductor.org/packages/3.22/bioc"),type="source")'
python3 extract.py "$INPUT/mmc5.xlsx" > table.tsv
OPENBLAS_NUM_THREADS=3 Rscript review.R >results.txt 2>&1
