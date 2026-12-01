#!/bin/bash
# Build the NeurIPS submission package (main + supplementary) with tectonic.
set -e
cd "$(dirname "$0")/.."
python3 _work/convert.py
tectonic main.tex 2>&1 | tee _work/build_main.log | grep -E "error|Error|Writing|Overfull" || true
tectonic supplementary.tex 2>&1 | tee _work/build_supp.log | grep -E "error|Error|Writing|Overfull" || true
echo "build done"