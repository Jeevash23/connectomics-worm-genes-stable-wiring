#!/bin/sh
# Run one stage of C4 on the MacBook Air. The Python environment lives outside the job folder.
set -e
VENV="$HOME/.venvs/c4-genes"
if [ ! -x "$VENV/bin/python" ]; then
  python3 -m venv "$VENV"
  "$VENV/bin/pip" install -q --upgrade pip
  "$VENV/bin/pip" install -q -r requirements.txt
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p logs
"$VENV/bin/python" -I code/run_stage.py "$@"
