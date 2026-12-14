#!/bin/bash
# Lp(a)HORIZON MR: one-command rerun. Usage:  bash run_all.sh                     (rerun from the bundled extracts)
#                                             bash run_all.sh --check-downloads   (also download the raw public files, about 5 GB, and check the extracts against them)
set -u
cd "$(dirname "$0")"; KIT="$(pwd)"; WORK="$KIT/work"; LOGS="$KIT/logs"
CHECK=0; case " $* " in *" --check-downloads "*) CHECK=1;; esac
echo "== 1/5 Python environment"
PYB=""
for c in python3.13 python3.12 python3.11 python3; do
  if command -v "$c" >/dev/null 2>&1 && "$c" -c 'import sys; sys.exit(0 if sys.version_info>=(3,11) else 1)' 2>/dev/null; then PYB="$c"; break; fi
done
if [ -z "$PYB" ]; then echo "FAIL: Python 3.11 or newer is needed. Install it with:  brew install python@3.13   then rerun."; exit 1; fi
rm -rf "$KIT/.venv"; "$PYB" -m venv "$KIT/.venv" || { echo "FAIL: could not create the virtual environment"; exit 1; }
"$KIT/.venv/bin/python" -m pip install -q --upgrade pip >/dev/null 2>&1
"$KIT/.venv/bin/python" -m pip install -q -r "$KIT/requirements.txt" || { echo "FAIL: pip install (check the internet connection)"; exit 1; }
PY="$KIT/.venv/bin/python"
echo "== 2/5 PLINK 1.9"
mkdir -p "$KIT/bin"; export PATH="$KIT/bin:$PATH"
if ! plink1.9 --version >/dev/null 2>&1; then
  if command -v plink >/dev/null 2>&1 && plink --version 2>/dev/null | grep -q "v1.9"; then ln -sf "$(command -v plink)" "$KIT/bin/plink1.9"
  else
    curl -sSL -o "$KIT/bin/plink.zip" https://s3.amazonaws.com/plink1-assets/plink_mac_20241022.zip && (cd "$KIT/bin" && unzip -o -q plink.zip plink && mv -f plink plink1.9 && chmod +x plink1.9 && rm -f plink.zip)
  fi
fi
plink1.9 --version >/dev/null 2>&1 || { echo "FAIL: PLINK 1.9 does not run. On an Apple-silicon Mac run:  softwareupdate --install-rosetta --agree-to-license   then rerun."; exit 1; }
plink1.9 --version | head -1
echo "== 3/5 Data"
rm -rf "$WORK" "$LOGS"; mkdir -p "$WORK/analysis/locked" "$WORK/v3work/locked" "$WORK/v3work/out" "$WORK/v3" "$WORK/data/ld" "$LOGS"
"$PY" "$KIT/unpack.py" "$KIT" "$WORK" || exit 1
if [ "$CHECK" = "1" ]; then "$PY" -u "$KIT/verify_extracts.py" "$KIT" "$WORK" || exit 1; fi
echo "== 4/5 Analysis (about 5-15 minutes)"
cd "$WORK/analysis"
for s in 02_mr 10_prepare_mvmr 20_mr_locked 21_mvmr 22_translate_locked; do
  echo "   $s"; "$PY" $s.py > "$LOGS/$s.log" 2>&1 || { echo "FAIL in $s (see logs/$s.log)"; tail -15 "$LOGS/$s.log"; exit 1; }
done
cd "$WORK/v3work"
for s in 50_v3_analyses 51_v3_new 52_ceiling 53_more 54_ldl_rho 60_v3_extras 61_v4_mr_endpoint 62_v4_instrument_flow 63_v5_covariance 93_ledger_v4; do
  echo "   $s"; "$PY" $s.py > "$LOGS/$s.log" 2>&1 || { echo "FAIL in $s (see logs/$s.log)"; tail -15 "$LOGS/$s.log"; exit 1; }
done
echo "== 5/5 Compare with the numbers ledger"
"$PY" "$KIT/compare_ledger.py" "$KIT/expected/numbers_ledger.csv" "$WORK/v3/numbers_ledger.csv"
