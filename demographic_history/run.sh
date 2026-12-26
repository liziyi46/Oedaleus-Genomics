#!/usr/bin/env bash
set -euo pipefail
command -v java >/dev/null || { echo "Missing Java" >&2; exit 1; }
[[ -s stairway_plot_es/Stairbuilder.class ]] || { echo "Missing Stairway Plot 2" >&2; exit 1; }

for config in 124C_no_singleton.blueprint Oa_Mongolia_48M_multi_epoch_no_singleton.blueprint \
              180OA_no_singleton.blueprint 166OD_no_singleton.blueprint; do
    java -cp stairway_plot_es/ Stairbuilder "$config"
    bash -e "$config.sh"
done
