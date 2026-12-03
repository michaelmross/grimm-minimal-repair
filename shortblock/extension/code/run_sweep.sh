#!/usr/bin/env bash
# Run a Pell sweep in K restartable parts.  Rerunning skips every part that already has a summary.
# usage: code/run_sweep.sh Q CAPBITS THREADS PARTS OUTDIR    e.g.  code/run_sweep.sh 151 542 4 64 runs151
set -euo pipefail
Q=$1; CAP=$2; THREADS=$3; PARTS=$4; DIR=$5
mkdir -p "$DIR"
for ((j = 0; j < PARTS; j++)); do
  if [[ -f "$DIR/s$Q.p${j}of${PARTS}.summary" ]]; then
    echo "part $j/$PARTS already complete"
    continue
  fi
  "$(dirname "$0")/pell_sweep" -Q "$Q" -cap "$CAP" -threads "$THREADS" -out "$DIR/s$Q" -part "$j/$PARTS"
done
echo "all $PARTS parts complete; next: python3 code/merge_sweep.py $Q $DIR $PARTS"
