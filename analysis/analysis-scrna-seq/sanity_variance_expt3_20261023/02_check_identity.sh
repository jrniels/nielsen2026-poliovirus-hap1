#!/bin/bash
# Check on 01 (reads the.txt or, after compression, the.txt.gz): per-cell Sanity output with -e must be byte-identical to Fig 3's run (../sanity_expt3_floor500_20261013/sanity_out/).
for s in mock_a mock_b 60_0_a 60_0_b 60_60_medium_a 60_60_medium_b; do
  for f in log_transcription_quotients ltq_error_bars; do
    a=$(gunzip -c ../sanity_expt3_floor500_20261013/sanity_out/$s/$f.txt.gz | md5); if [ -f sanity_out/$s/$f.txt.gz ]; then b=$(gunzip -c sanity_out/$s/$f.txt.gz | md5); else b=$(md5 -q sanity_out/$s/$f.txt); fi
    echo "$s $f $([ "$a" = "$b" ] && echo IDENTICAL || echo DIFFER) $b"
  done
done
