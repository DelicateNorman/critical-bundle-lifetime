set -eu
python3 -B exact.py pmf.json
python3 -B normalized.py pmf.json
python3 -B audit.py
python3 -B scales.py
