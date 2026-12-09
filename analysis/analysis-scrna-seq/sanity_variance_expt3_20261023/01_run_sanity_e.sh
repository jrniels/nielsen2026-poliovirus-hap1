#!/bin/bash
# collaborator's per-gene variance (via author, 10-23): Sanity v1.1.2 with extended output (-e) on the six samples of mock, 60 min and 60+60 min.
# Same binary, input files (../sanity_expt3_floor500_20261013/counts/, the 17,476 floor-500 cells) and settings as Fig 3's run, plus -e,
# which adds per-gene mu (mean log transcription quotient), variance (cell-to-cell variance of it, Poisson noise removed) and error bars.
# Check: the per-cell output must be byte-identical to Fig 3's (02_check_identity.sh). Usage: bash 01_run_sanity_e.sh
set -o pipefail
S=../tools/sanity_v1.1.2/Sanity_macOS
for s in mock_a mock_b 60_0_a 60_0_b 60_60_medium_a 60_60_medium_b; do
  f=../sanity_expt3_floor500_20261013/counts/$s.txt; d=sanity_out/$s
  if [ -s "$d/variance.txt" ]; then echo "$s done"; continue; fi
  mkdir -p "$d"; echo "$s start $(date '+%H:%M:%S')"
  /usr/bin/time -l "$S" -f "$f" -d "$d/" -n 8 -e true > "$d/run.log" 2>&1
  echo "$s end $(date '+%H:%M:%S') | $(grep -E 'There were [0-9]+ cells' "$d/run.log")"
done
