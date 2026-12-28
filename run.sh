#!/bin/sh
# Reproduce the Erdős #1141 census. Usage: ./run.sh [X]  (default 10^14)
# Full run at X=10^14 takes several minutes single-threaded.
set -e
cd "$(dirname "$0")"
X="${1:-100000000000000}"
nice -n 10 python3 products.py
gcc -O3 -march=native -o census1141 census1141.c
nice -n 10 ./census1141 "$X" census_out_survivors.txt census_out_terms.txt
nice -n 10 python3 verify.py census_out_survivors.txt census_out_terms.txt "$X"
nice -n 10 python3 alt1141.py 10000000000 census_out_survivors.txt
echo "RUN.SH PASS X=$X"
