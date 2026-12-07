#!/usr/bin/env bash
# Time each alternative implementation; outputs TSVs and /usr/bin/time -v logs to bench/out/.
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p out
Q=../examples/clusters.bed; T=../examples/repeats.bed.gz; G=../examples/genome.tsv
run() { name=$1; shift
  /usr/bin/time -v -o out/$name.time "$@" > out/$name.tsv 2> out/$name.err || true
  echo "$name $(grep 'Elapsed' out/$name.time | sed 's/.*): //') $(grep 'Maximum resident' out/$name.time | awk '{print $NF}')KB"; }
run python_5000 python3 ../alternatives/cyclic.py $Q $T $G --perms 5000
run base_R_5000 Rscript ../alternatives/cyclic_base.R $Q $T $G --perms 5000
run regioneR_200 Rscript ../alternatives/cyclic_regioneR.R $Q $T $G --perms 200
run R_startup Rscript -e 'suppressPackageStartupMessages(library(regioneR))'
