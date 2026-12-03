#!/usr/bin/env bash
# Fetch the von Kanel-Matschke S-unit table used by composite_check.py and independent_check.py.
# It is not redistributed here (CC BY-NC 3.0).  Row 16, rad(abc) | 2*3*5*...*53, covers every
# composite separation up to 162.
# usage (from the repository root): code/fetch_tables.sh        (creates tables/vkm/)
set -euo pipefail
mkdir -p tables
if [[ ! -d tables/vkm ]]; then
  git clone --depth 1 --filter=blob:none --sparse \
    https://github.com/bmatschke/solving-classical-diophantine-equations tables/vkm
fi
cd tables/vkm
git sparse-checkout set --no-cone \
  /s-unit-equation/solutions_2_3_5_7_11_13_17_19_23_29_31_37_41_43_47_53.txt
grep -h "contains" s-unit-equation/*.txt
