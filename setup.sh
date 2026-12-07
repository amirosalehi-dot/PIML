#!/bin/bash
set -eu
cd "$(dirname "$0")"
if ! command -v python3.12 >/dev/null; then
  echo "Python 3.12 needed. See START_HERE.md for macOS instructions."
  exit 1
fi
if [ ! -x .venv/bin/python ]; then python3.12 -m venv .venv; fi
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run.py
