#!/bin/bash
# mode2-band/extraction/run.sh - ensure the shared TSG source run + cylinder
# extraction store (one store feeds modes 2 AND 3, the TSG campaign design).
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
source ../common/shared-store.sh
pin_omp 1
require_tools
df_guard 8
prepare_source_base
ensure_shared_store
