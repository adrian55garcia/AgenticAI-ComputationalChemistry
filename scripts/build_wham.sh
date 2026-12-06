#!/bin/bash
# Compile the in-house WHAM program (scripts/wham.f90, unchanged) twice:
#   wham.exe     bin_width = 0.1  -> path CV s of the ASM runs (amu^1/2 A), as in ASM-tutorial-amber24
#   wham_xi.exe  bin_width = 0.02 -> xi of the umbrella sampling (A; windows every 0.1 A)
# The only difference is the bin_width parameter, changed on the fly.
set -e
cd "$(dirname "$0")"
gfortran -O2 -o wham.exe wham.f90
sed 's/bin_width = 0.1 /bin_width = 0.02 /' wham.f90 > wham_xi.f90
grep -q "bin_width = 0.02" wham_xi.f90
gfortran -O2 -o wham_xi.exe wham_xi.f90
rm -f wham_xi.f90
echo "built scripts/wham.exe and scripts/wham_xi.exe"
