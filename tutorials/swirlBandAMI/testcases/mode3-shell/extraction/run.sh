#!/bin/bash
# mode3-shell/extraction/run.sh - ensure the shared TSG source run + cylinder
# extraction store (the same ONE store that feeds mode 2 - the TSG campaign
# design; rebuilt here only if absent or stale).
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
source ../common/shared-store.sh
pin_omp 1
require_tools
df_guard 8
prepare_source_base
ensure_shared_store
