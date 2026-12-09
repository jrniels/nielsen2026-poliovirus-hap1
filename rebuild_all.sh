#!/usr/bin/env bash
# Rebuild every figure in the repository that can be built from the files it contains.
# Usage (from any folder): ./rebuild_all.sh [python]      default python: $PYTHON, then python3
# Outputs: output/<figure>.pdf. Logs: output/logs/. Exit status is 1 if any build that should run failed.
set -u
cd "$(dirname "$0")" || exit 1
PY="${1:-${PYTHON:-python3}}"
OUT="output"; LOG="$OUT/logs"; WORK="$OUT/_work"
mkdir -p "$LOG" "$WORK"
FW="figure work"
fails=0
last_ok=0

run() {  # run <label> <log name> <command...>
  local label="$1" name="$2"; shift 2
  if "$@" > "$LOG/$name.log" 2>&1; then
    echo "ok    $label"; last_ok=1
  else
    echo "FAIL  $label (log: $LOG/$name.log)"; fails=$((fails + 1)); last_ok=0
  fi
}
take() {  # take <label> <built file> <output name>; copies only after a successful run
  [ "$last_ok" = 1 ] || return 0
  if [ -f "$2" ]; then cp "$2" "$OUT/$3"; echo "      -> $OUT/$3"
  else echo "FAIL  $1: $2 not found"; fails=$((fails + 1)); fi
}
skip() { echo "skip  $1 ($2)"; }

skip "Figure 1" "needs BioRender drawings, not in this repository"

run "Figure 2" fig2 "$PY" "$FW/main 8pt 20261120/build_fig2.py"
run "Figure 2 hidden-text strip" fig2_strip "$PY" "$FW/red-team fixes 20261208/strip_fig2a_hidden_text.py" "$FW/main 8pt 20261120/Figure 2.pdf" "$OUT/Figure 2.pdf"

run "Figure 3" fig3 "$PY" "$FW/main 8pt 20261120/build_fig3.py"
take "Figure 3" "$FW/main 8pt 20261120/Figure 3.pdf" "Figure 3 (without panel A swap).pdf"

run "Figure 4" fig4 "$PY" "$FW/main 8pt 20261120/build_fig4.py"
take "Figure 4" "$FW/main 8pt 20261120/Figure 4.pdf" "Figure 4.pdf"

run "Figure 5" fig5 "$PY" "$FW/Figure 5 final script 20261209/make_fig5.py"
take "Figure 5" "$FW/Figure 5 final script 20261209/Figure 5.pdf" "Figure 5.pdf"

run "Figure 6 and S4" fig6 "$PY" "$FW/fig x 20261201/build_fig_x.py"
take "Figure 6" "$FW/fig x 20261201/Figure 6.pdf" "Figure 6.pdf"
take "Figure S4" "$FW/fig x 20261201/Figure S4.pdf" "Figure S4.pdf"

run "Figure 7" fig7 "$PY" "$FW/main 8pt 20261120/build_fig6.py"
run "Figure 7 retitle" fig7_retitle "$PY" "$FW/red-team fixes 20261208/retitle_fig7.py" "$FW/main 8pt 20261120" "$WORK/fig7"
take "Figure 7" "$WORK/fig7/Figure 7.pdf" "Figure 7.pdf"

run "Figure 8" fig8 "$PY" "$FW/Figure 8 final script 20261209/make_fig8.py"
take "Figure 8" "$FW/Figure 8 final script 20261209/Figure 8.pdf" "Figure 8.pdf"

run "Figure 9" fig9 "$PY" "$FW/main 8pt 20261120/build_fig8.py"
take "Figure 9" "$FW/main 8pt 20261120/Figure 9.pdf" "Figure 9.pdf"

run "Figure 10" fig10 "$PY" "$FW/fig9 final 20261202/build_fig9_final.py"
take "Figure 10" "$FW/fig9 final 20261202/Figure 10.pdf" "Figure 10.pdf"

run "Figure 11" fig11 "$PY" "$FW/fig10 rebuild 20261119/build_fig10.py"
take "Figure 11" "$FW/fig10 rebuild 20261119/Figure 11 rebuild.pdf" "Figure 11.pdf"

run "Figure S1" s1 "$PY" "$FW/S1 final script 20261209/make_s1.py"
take "Figure S1" "$FW/S1 final script 20261209/Figure S1.pdf" "Figure S1.pdf"

run "Figure S2" s2 "$PY" "$FW/supp 8pt 20261120/build_s2.py"
take "Figure S2" "$FW/supp 8pt 20261120/Figure S2.pdf" "Figure S2.pdf"

run "Figure S3" s3 "$PY" "$FW/supp 8pt 20261120/build_s3.py"
take "Figure S3" "$FW/supp 8pt 20261120/Figure S3.pdf" "Figure S3.pdf"

run "Figure S5" s5 "$PY" "$FW/supp 8pt 20261120/build_s4.py"
take "Figure S5" "$FW/supp 8pt 20261120/Figure S5.pdf" "Figure S5.pdf"

run "Figure S6" s6 "$PY" "$FW/supp 8pt 20261120/build_s5.py"
take "Figure S6" "$FW/supp 8pt 20261120/Figure S6.pdf" "Figure S6.pdf"

skip "Figure S7" "needs the raw counts, which are not in this repository"

echo
if [ "$fails" -eq 0 ]; then echo "All buildable figures rebuilt into $OUT/."
else echo "$fails build step(s) failed."; exit 1; fi
