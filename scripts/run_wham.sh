#!/bin/bash
# Free energy profiles with the in-house WHAM (all the sampling and its two halves)
# for the 5-CV ASM run and the umbrella sampling along xi. Run from the repository root
# after  bash scripts/build_wham.sh.
set -e
cd "$(dirname "$0")/.."
PY=${PY:-python3}
# ASM 5 CVs: 85 342 PMF-stage steps per window -> halves 1-42671 / 42672-85342
$PY scripts/prepare_wham_asm.py --results asm_5cv/results --out asm_5cv/wham
$PY scripts/prepare_wham_asm.py --results asm_5cv/results --out asm_5cv/wham/half1 --last 42671
$PY scripts/prepare_wham_asm.py --results asm_5cv/results --out asm_5cv/wham/half2 --first 42672
for d in asm_5cv/wham asm_5cv/wham/half1 asm_5cv/wham/half2; do (cd $d && "$OLDPWD/scripts/wham.exe" > PMF); done
# US along xi: 20 000 production steps per window -> halves 1-10000 / 10001-20000
W="--data us_xi/data --windows us_xi/setup/windows.dat"
$PY scripts/prepare_wham_us.py $W --out us_xi/wham
$PY scripts/prepare_wham_us.py $W --out us_xi/wham/half1 --last 10000
$PY scripts/prepare_wham_us.py $W --out us_xi/wham/half2 --first 10001
for d in us_xi/wham us_xi/wham/half1 us_xi/wham/half2; do (cd $d && "$OLDPWD/scripts/wham_xi.exe" > PMF); done
grep -H "Barrier" asm_5cv/wham/PMF asm_5cv/wham/half*/PMF us_xi/wham/PMF us_xi/wham/half*/PMF
