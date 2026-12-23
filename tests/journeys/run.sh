#!/usr/bin/env bash
# Run only against a fresh loopback network, temporary home and fixture database.
set -euo pipefail
cd "$(dirname "$0")/../.."
if [[ ${STUDIO_JOURNEY_STAGE:-} != isolated ]]; then
    browser=${CHROME_BIN:-$(command -v google-chrome || command -v chromium)}
    node -e "require('playwright-core')"
    # No inherited Studio tokens, API endpoints, scheduler settings or writable checkout.
    exec bwrap --ro-bind / / --tmpfs /run --tmpfs /mnt --proc /proc --dev /dev \
        --unshare-net --unshare-pid --die-with-parent --clearenv \
        --setenv PATH "$PATH" --setenv LANG C.UTF-8 --setenv CHROME_BIN "$browser" \
        --setenv NODE_PATH "${NODE_PATH:-}" --setenv PYTHONUSERBASE "$(python -m site --user-base)" \
        --setenv STUDIO_JOURNEY_STAGE isolated --setenv HOME /run/studio-journeys \
        bash tests/journeys/run.sh "$@"
fi
[[ "$HOME" == /run/studio-journeys && ! -e "$HOME" ]]
[[ $(awk -F: 'NR>2{print $1}' /proc/self/net/dev | xargs) == lo ]] || { echo "Expected a private loopback network" >&2; exit 1; }
umask 077
export XDG_RUNTIME_DIR=$HOME/runtime TMPDIR=$HOME/tmp XDG_CACHE_HOME=$HOME/cache
export XDG_CONFIG_HOME=$HOME/config XDG_DATA_HOME=$HOME/data
mkdir -p "$XDG_RUNTIME_DIR" "$TMPDIR" "$XDG_CACHE_HOME" "$XDG_DATA_HOME"
export PYTHONPATH=$PWD:$PWD/tests PYTHONDONTWRITEBYTECODE=1
export MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE=production
export MN_MOLECULAR_DESIGN_STUDIO_HOME=$HOME/studio MN_MOLECULAR_DESIGN_STUDIO_APP_HOME=$HOME/studio
export MN_MOLECULAR_DESIGN_STUDIO_RESULTS_PARENT=$HOME MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR=$HOME/Results
export MN_MOLECULAR_DESIGN_STUDIO_WORKER_CPU_SLOTS=12 MN_MOLECULAR_DESIGN_STUDIO_SCHEDULER_MODE=local
export MDS_CLUSTER_HOME=$HOME/cluster MDS_API_BASE_URL=http://127.0.0.1:8766
export MN_COMPUTE_SCHEDULER_API_URL=http://127.0.0.2:1 MN_COMPUTE_SCHEDULER_STATE_DIR=$HOME/scheduler
export STREAMLIT_BROWSER_GATHER_USAGE_STATS=false STREAMLIT_SERVER_HEADLESS=true STREAMLIT_SERVER_FILE_WATCHER_TYPE=none
if [[ ${1:-} == --workshop ]]; then
    [[ $# == 2 && $2 == /* && -f $2/lab/migrate_identity.py ]]
    export PYTHONPATH=$PYTHONPATH:$2
    python -B -m pytest -q -p no:cacheprovider --disable-warnings --tb=short tests/journeys/cutover.py
    export LAB_WORKSHOP_IDENTITY_SOCKET=$HOME/identity.sock
elif [[ ${1:-} != --browser-only ]]; then
    python -B -m pytest -q -p no:cacheprovider --disable-warnings --tb=short \
        tests/test_{workspace_controls,student_release_acceptance,dataset_preparations,dataset_selection_integrity,dataset_visibility,dataset_access,datasets_ui}.py \
        tests/test_{pipeline_experience,pipeline_execution_review,pipeline_monitor,pipeline_recovery,pipeline_job_hierarchy}.py \
        tests/test_{md_analysis_ui,md_results_ui,md_browser,ensemble_scope,result_links,result_link_performance}.py \
        tests/test_{result_registration,result_continuation,result_peer,data_browser_shortlist_sync,cluster_navigation}.py \
        tests/test_{results_overview,job_catalog_visibility,job_catalog_resilience,database_browser_cache}.py
fi

export JOURNEY_PASSWORD
JOURNEY_PASSWORD=$(python -c 'import secrets; print(secrets.token_urlsafe(24)+"7aB!")')
python -B tests/journeys/fixture.py > "$HOME/api.log" 2>&1 &
api=$!
python -B -m streamlit run mn_molecular_design_studio/run_app.py --server.address 127.0.0.2 \
    --server.port 8503 --browser.serverAddress 127.0.0.2 --browser.serverPort 8503 > "$HOME/ui.log" 2>&1 &
ui=$!
cleanup() {
    local status=$?
    kill "$ui" "$api" 2>/dev/null || true
    if (( status )); then tail -14 "$HOME/api.log"; tail -6 "$HOME/ui.log"; fi
}
trap cleanup EXIT
for url in "$MDS_API_BASE_URL/api/v1/health" "http://127.0.0.2:8503/_stcore/health"; do
    curl -fs --retry 40 --retry-connrefused --retry-delay 1 --max-time 2 "$url" >/dev/null
done
node tests/journeys/student.cjs
