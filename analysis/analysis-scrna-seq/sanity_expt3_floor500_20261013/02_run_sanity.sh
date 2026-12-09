#!/bin/bash
# Floor-500 Sanity rerun, step 2 (same binary and settings as../sanity_expt3_20261012/02_run_sanity.sh): Sanity v1.1.2 (macOS binary, git blob c51a4849…, sha256 fd41fea8…) on each sample, default
# settings as collaborator ran it (-f, -d only), 8 threads (output is byte-identical across thread counts; tested 2026-10-12).
# Skips samples already done. Usage: bash 02_run_sanity.sh
S=../tools/sanity_v1.1.2/Sanity_macOS
for f in counts/*.txt; do
  s=$(basename "$f" .txt); d=sanity_out/$s
  if [ -s "$d/log_transcription_quotients.txt" ] || [ -s "$d/log_transcription_quotients.txt.gz" ]; then echo "$s done"; continue; fi
  mkdir -p "$d"; echo "$s start $(date '+%H:%M:%S')"
  /usr/bin/time -l "$S" -f "$f" -d "$d/" -n 8 > "$d/run.log" 2>&1
  echo "$s end $(date '+%H:%M:%S') | $(grep -E 'There were [0-9]+ cells' "$d/run.log")"
done
