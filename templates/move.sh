#!/bin/bash
set -euo pipefail
# Local patch (KNU, 2026-11-25): with the stage-out patch the analyzer jobs of a
# --no-hadd run write their outputs directly to [TARGETDIR] (run.sh). This node
# stages out any output still in the run directory (older layout), checks that
# the target holds outputs, and publishes the provenance.

cd "[WORKDIR]"
shopt -s nullglob
for f in output/hists_*.root; do
  "[SKNANO_HOME]/scripts/sknano_stageout.sh" "$f" "[TARGETDIR]/$(basename "$f")"
  rm -f -- "$f"
done
published=("[TARGETDIR]"/hists_*.root)
if (( ${#published[@]} == 0 )); then
  echo "No analyzer outputs in [TARGETDIR]" >&2
  exit 1
fi
"[SKNANO_HOME]/scripts/sknano_stageout.sh" "[PROVENANCE]" "[TARGETDIR]/provenance.json"
