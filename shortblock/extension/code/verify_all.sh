#!/usr/bin/env bash
# Re-run every check used in the proof of Theorem 1 from the shipped lists and compare with results/.
# Needs: python3 with gmpy2 and sympy (fpylll and mpmath for steps 6 and 7),
#        tables/vkm (code/fetch_tables.sh), and a clone of grimm-minimal-repair for the census files.
# usage (from the repository root): code/verify_all.sh PATH_TO_grimm-minimal-repair
# Any mismatch stops the script with a non-zero exit status.
set -euo pipefail
GMR=${1:?path to a clone of github.com/michaelmross/grimm-minimal-repair}
C=$(dirname "$0"); T=$(mktemp -d)
V=tables/vkm/s-unit-equation/solutions_2_3_5_7_11_13_17_19_23_29_31_37_41_43_47_53.txt
SP=$GMR/shortblock/short_pairs.csv
CE=$GMR/census/collisions_below_1e15.csv
GAPS=("1328602873661153 1328602873661309" "4272905011608029 4272905011608253" "5476254305738039 5476254305738269")

same() {  # same FILE EXPECTED: stop unless the two files are identical
  cmp -s "$1" "$2" || { echo "MISMATCH: $1 differs from $2"; exit 1; }
}
same_line() {  # same_line GOT EXPECTED
  [[ "$1" == "$2" ]] || { echo "MISMATCH: got '$1', expected '$2'"; exit 1; }
  echo "$1"
}

echo "1. digests of the lists"
(cd data && sha256sum -c SHA256SUMS)
awk '{print "T " $1}' data/smooth151_pairs.txt  > "$T/s151.txt"
awk '{print "E " $1}' data/smooth151_evenX.txt >> "$T/s151.txt"

echo "2. Algorithm D: prime-separation pairs at diameter 162"
python3 -I "$C/pair_check.py" "$T/s151.txt" 162 > "$T/pairs.txt"
same "$T/pairs.txt" results/prime_pairs_162.txt
grep '^D=' "$T/pairs.txt"

echo "3. Algorithm C: composite separations 101-162"
python3 -I "$C/composite_check.py" "$T/s151.txt" "$V" "$SP" "$CE" 101 162 > "$T/comp.txt"
same "$T/comp.txt" results/composite_101_162.txt
echo "same-gap pairs: $(grep -c 'same gap:' "$T/comp.txt")"

echo "4. Algorithm E: direct repair of the gaps above 1e15"
for g in "${GAPS[@]}"; do python3 -I "$C/gap_repair.py" $g; echo; done > "$T/gaps.txt"
same "$T/gaps.txt" results/direct_gaps.txt
echo "MINIMAL REPAIR OK: $(grep -c 'MINIMAL REPAIR OK' "$T/gaps.txt") of ${#GAPS[@]}"

echo "5. second implementation of Algorithms C, D and E"
python3 -I "$C/independent_check.py" --Q 151 --diameter 162 \
  --pairs data/smooth151_pairs.txt --evenX data/smooth151_evenX.txt \
  --vkm "$V" --census "$CE" --short "$SP" > "$T/indep.txt" 2>/dev/null
same "$T/indep.txt" results/independent_check_162.txt
tail -1 "$T/indep.txt"

echo "6. Algorithm B: height certificates for consecutive pairs"
for Q in 151 199; do
  same_line "$(python3 -I "$C/height_bound.py" $Q | tail -1)" "$(tail -1 results/certificates/height_$Q.txt)"
done

echo "7. Algorithm B at distance two: height certificate for the even records"
same_line "$(python3 -I "$C/height_bound.py" 151 2 | tail -1)" "$(tail -1 results/certificates/height2_151.txt)"

rm -rf "$T"
echo "ALL CHECKS REPRODUCED"
