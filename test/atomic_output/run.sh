#!/usr/bin/env bash
#===============================================================================
#  The outputs of GROOT replace the previous files only when complete
#  ([GROOT-IO] atomic-output).
#
#  1. bin/atomic_output (its own checks), and in its log one warning for each
#     output whose temporary name is a directory: rad-field and rad-wall, in
#     tecplot ascii and in vtk ascii.
#  2. bin/GROOT at its set-up, in a folder without a gas field (the run stops
#     on it afterwards): the temporary files that a killed run left for
#     rad-field and rad-wall are removed before the inputs are read, MOSE's and
#     other files are kept.
#  3. bin/GROOT with atomic-output = maybe: the run stops at once, exit status
#     non-zero, with the allowed values.
#===============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
GROOT_BIN=${GROOT_BIN:-$ROOT/bin/GROOT}
cd "$HERE"
ulimit -s unlimited || true
fail=0
pass() { echo "PASS: $1"; }
miss() { echo "FAIL: $1"; fail=1; }

# 1. the program
./bin/atomic_output > atomic_output.log 2>&1; rc=$?
cat atomic_output.log
if [[ $rc -eq 0 ]] && grep -q 'atomic_output: all checks passed' atomic_output.log; then
  pass "bin/atomic_output, exit 0"
else
  miss "bin/atomic_output, exit $rc"
fi
for f in rad-field.tec rad-wall.tec rad-field.vtm rad-wall.vtm; do
  n=$(grep -cF " [WARNING] OUTPUT/$f was not written (status " atomic_output.log)
  if [[ $n -eq 1 ]]; then pass "warning for OUTPUT/$f, once"; else miss "warning for OUTPUT/$f written $n time(s)"; fi
done
n=$(grep -cF ' was not written (status ' atomic_output.log)
if [[ $n -eq 4 ]]; then pass "4 warnings in all"; else miss "$n warnings in all, 4 expected"; fi

# 2. and 3. bin/GROOT, in folders of their own
W=$HERE/work
rm -rf "$W"
mkdir -p "$W/start/OUTPUT" "$W/start/INPUT" "$W/refuse/OUTPUT" "$W/refuse/INPUT"
for d in start refuse; do
  printf 'mixture\nN2 28.0134\n' > "$W/$d/INPUT/phase.txt"
done
printf '[GROOT-IO]\natomic-output = nosync\n' > "$W/start/input.ini"
printf '[GROOT-IO]\natomic-output = maybe\n' > "$W/refuse/input.ini"
left="rad-field.part.tec rad-field2.part.vtm rad-wall.part.tec rad-wall.szplt.part"
kept="field.part.tec wall.part.tec rad-other.part.tec rad-fieldnotes.txt"
for f in $left $kept; do echo left > "$W/start/OUTPUT/$f"; done
( cd "$W/start" && timeout 300 "$GROOT_BIN" > run.log 2>&1 ); rc=$?
gone=0; stay=0
for f in $left; do [[ -e $W/start/OUTPUT/$f ]] || gone=$((gone+1)); done
for f in $kept; do [[ -e $W/start/OUTPUT/$f ]] && stay=$((stay+1)); done
if [[ $gone -eq 4 && $stay -eq 4 ]]; then
  pass "set-up: 4 of 4 temporary files removed, 4 of 4 other files kept (the run then stops, exit $rc)"
else
  miss "set-up: $gone of 4 temporary files removed, $stay of 4 other files kept (exit $rc)"
  tail -5 "$W/start/run.log"
fi
( cd "$W/refuse" && timeout 300 "$GROOT_BIN" > run.log 2>&1 ); rc=$?
if [[ $rc -ne 0 ]] && grep -qF 'atomic-output must be one of: true, nosync, false' "$W/refuse/run.log"; then
  pass "atomic-output = maybe refused, exit $rc"
else
  miss "atomic-output = maybe: exit $rc, the allowed values $(grep -qF 'must be one of' "$W/refuse/run.log" && echo given || echo NOT given)"
  tail -5 "$W/refuse/run.log"
fi

if [[ $fail -eq 0 ]]; then echo "atomic_output: PASS"; else echo "atomic_output: FAIL"; fi
exit $fail
