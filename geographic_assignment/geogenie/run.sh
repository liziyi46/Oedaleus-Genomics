#!/usr/bin/env bash
# Run from the directory containing data/ with GeoGenIE installed.
set -euo pipefail
command -v geogenie >/dev/null || { echo "Missing geogenie" >&2; exit 1; }
exec geogenie --config "$(dirname "$0")/config.yaml"
