#!/bin/sh
# builds the small C helpers: libenum3.so / libprice.so / libwcols.so (only needed for the LP solver) and mu_check (optional third check of step (1))
set -e
cd "$(dirname "$0")"
gcc -O3 -march=native -shared -fPIC enum3.c -o libenum3.so
gcc -O3 -march=native -fopenmp -shared -fPIC price.c -o libprice.so
gcc -O3 -march=native -fopenmp -shared -fPIC wcols.c -o libwcols.so
gcc -O2 -o mu_check mu_check.c
echo built
