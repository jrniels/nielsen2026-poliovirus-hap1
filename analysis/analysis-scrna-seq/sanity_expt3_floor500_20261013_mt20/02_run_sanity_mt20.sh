#!/bin/bash
#, Sanity at < 20% mt, step 2. 2026-12-06. Same binary and settings as
#../sanity_expt3_floor500_20261013/02_run_sanity.sh: Sanity v1.1.2 (macOS binary, git blob c51a4849…, sha256 fd41fea8…),
# default settings as collaborator ran it (-f, -d only), 8 threads (output byte-identical across thread counts; tested 2026-10-12).
# The binary is called by its absolute path:../tools is a link left stale by the 11-04 move.
# Skips samples already done. Usage: bash 02_run_sanity_mt20.sh | tee -a 02_run_sanity_mt20.out.txt
set -e
cd "$(dirname "$0")"
S=./claude-bulk-rna-seq/tools/sanity_v1.1.2/Sanity_macOS
[ "$(shasum -a 256 "$S" | cut -c1-16)" = "fd41fea81d6bc005" ] || { echo "Sanity binary changed"; exit 1; }
for f in counts/*.txt; do
  s=$(basename "$f" .txt); d=sanity_out/$s
  if [ -s "$d/log_transcription_quotients.txt" ] || [ -s "$d/log_transcription_quotients.txt.gz" ]; then echo "$s done"; continue; fi
  mkdir -p "$d"; echo "$s start $(date '+%H:%M:%S')"
  /usr/bin/time -l "$S" -f "$f" -d "$d/" -n 8 > "$d/run.log" 2>&1
  echo "$s end $(date '+%H:%M:%S') | $(grep -E 'There were [0-9]+ cells' "$d/run.log")"
done
echo "all samples done $(date '+%Y-%m-%d %H:%M:%S')"
