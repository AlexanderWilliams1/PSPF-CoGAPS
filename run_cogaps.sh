#!/usr/bin/env bash
# =====================================================================
# run_cogaps.sh -- launch the CoGAPS baseline in a detached tmux session
# =====================================================================
# One command to start; survives disconnects; reattach any time; resumes
# automatically (main_cogaps.py skips completed (partition,K) jobs). The full
# console is tee'd to <output>/run.log, and the tmux pane stays open after the
# run finishes so you can scroll the final K* result.
#
#   ./run_cogaps.sh            # start (or tell you it's already running)
#   ./run_cogaps.sh attach     # attach to the running session
#   ./run_cogaps.sh log        # tail the log file
#   ./run_cogaps.sh stop       # kill the session (does NOT delete results;
#                              #   rerun ./run_cogaps.sh to resume)
#   ./run_cogaps.sh status     # is it running?
#
# Select one explicit run mode below; analytical parameters remain in the JSON
# config.
# =====================================================================
set -euo pipefail

# ---- launcher settings ---------------------------------------------------
#
# Select exactly one mode:
#   RUN_MODE=native      use the restored Option 2 project environment
#   RUN_MODE=apptainer   use the archived SIF environment
#
# Native mode defaults to ./.venv/bin/python. Set PYTHON and/or RSCRIPT_BIN
# only when the restored interpreters live elsewhere.

here() { cd "$(dirname "$(readlink -f "$0")")"; }
here

SESSION="${SESSION:-cogaps}"
CONFIG="${CONFIG:-$PWD/cogaps_config.json}"
RUN_MODE="${RUN_MODE:-native}"
APPTAINER_IMAGE="${APPTAINER_IMAGE:-}"
APPTAINER_HOME="${APPTAINER_HOME:-$PWD/.apptainer-home}"
PYTHON="${PYTHON:-}"
RSCRIPT_BIN="${RSCRIPT_BIN:-Rscript}"

fail() {
    echo "ERROR: $*" >&2
    exit 1
}

quote_cmd() {
    printf '%q ' "$@"
}

require_executable() {
    local executable="$1"
    case "$executable" in
        */*) [ -x "$executable" ] || fail "executable not found: $executable" ;;
        *) command -v "$executable" >/dev/null 2>&1 ||
           fail "executable not found on PATH: $executable" ;;
    esac
}

container_exec() {
    apptainer exec --cleanenv \
        --home "$APPTAINER_HOME:$APPTAINER_HOME" \
        --bind "$PWD:$PWD" \
        --pwd "$PWD" \
        --env "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE" \
        --env "RENV_PATHS_ROOT=$APPTAINER_HOME/renv" \
        "$APPTAINER_IMAGE" "$@"
}

[ -f "$CONFIG" ] || fail "config not found: $CONFIG"

case "$RUN_MODE" in
    native)
        [ -z "$APPTAINER_IMAGE" ] ||
            fail "APPTAINER_IMAGE is set. Use RUN_MODE=apptainer to use an image, or unset APPTAINER_IMAGE for Option 2."
        PYTHON="${PYTHON:-$PWD/.venv/bin/python}"
        require_executable "$PYTHON"
        require_executable "$RSCRIPT_BIN"
        ;;
    apptainer)
        [ -n "$APPTAINER_IMAGE" ] ||
            fail "RUN_MODE=apptainer requires APPTAINER_IMAGE=/path/to/PSPF-CoGAPS.sif"
        [ -f "$APPTAINER_IMAGE" ] ||
            fail "Apptainer image not found: $APPTAINER_IMAGE"
        command -v apptainer >/dev/null 2>&1 ||
            fail "apptainer is not available on PATH"
        PYTHON="${PYTHON:-python3}"
        mkdir -p "$APPTAINER_HOME"
        container_exec "$PYTHON" --version >/dev/null
        container_exec "$RSCRIPT_BIN" --version >/dev/null
        ;;
    *)
        fail "RUN_MODE must be native or apptainer; got: $RUN_MODE"
        ;;
esac

read_output_dir() {
    if [ "$RUN_MODE" = "native" ]; then
        "$PYTHON" - "$CONFIG" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as handle:
    config = json.load(handle)
output = (config.get("paths", {}) or {}).get("output")
output = output or config.get("output") or "./results"
print(output)
PY
    else
        container_exec "$PYTHON" - "$CONFIG" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as handle:
    config = json.load(handle)
output = (config.get("paths", {}) or {}).get("output")
output = output or config.get("output") or "./results"
print(output)
PY
    fi
}

OUTPUT="$(read_output_dir)"
mkdir -p "$OUTPUT"
LOG="$OUTPUT/run.log"

PIPELINE_CMD=(
    "$PYTHON"
    main_cogaps.py
    --config "$CONFIG"
    --rscript_bin "$RSCRIPT_BIN"
)

if [ "$RUN_MODE" = "native" ]; then
    RUN="$(quote_cmd "${PIPELINE_CMD[@]}")"
else
    CONTAINER_CMD=(
        apptainer
        exec
        --cleanenv
        --home "$APPTAINER_HOME:$APPTAINER_HOME"
        --bind "$PWD:$PWD"
        --pwd "$PWD"
        --env "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE"
        --env "RENV_PATHS_ROOT=$APPTAINER_HOME/renv"
        "$APPTAINER_IMAGE"
        "${PIPELINE_CMD[@]}"
    )
    RUN="$(quote_cmd "${CONTAINER_CMD[@]}")"
fi

cmd="${1:-start}"
case "$cmd" in
    attach)
        exec tmux attach -t "$SESSION"
        ;;
    log)
        echo "tailing $LOG (Ctrl-C to stop)"; exec tail -f "$LOG"
        ;;
    status)
        if tmux has-session -t "$SESSION" 2>/dev/null; then
            echo "RUNNING (session '$SESSION'). attach: ./run_cogaps.sh attach"
        else
            echo "not running. start: ./run_cogaps.sh"
        fi
        ;;
    stop)
        if tmux has-session -t "$SESSION" 2>/dev/null; then
            tmux kill-session -t "$SESSION"
            echo "stopped '$SESSION'. Results kept in $OUTPUT; rerun to resume."
        else
            echo "no session '$SESSION' to stop."
        fi
        ;;
    start)
        if tmux has-session -t "$SESSION" 2>/dev/null; then
            echo "session '$SESSION' already running. attach: ./run_cogaps.sh attach"
            exit 0
        fi
        echo "===== $(date) START =====" >> "$LOG"
        # tee to log; keep the pane open afterwards (exec bash) so output stays.
        tmux new-session -d -s "$SESSION" \
            "{ $RUN; ec=\$?; echo; echo \"===== finished exit=\$ec \$(date) =====\"; } 2>&1 | tee -a \"$LOG\"; exec bash"
        echo "started in tmux session '$SESSION'."
        echo "  attach : ./run_cogaps.sh attach   (detach with Ctrl-b then d)"
        echo "  log    : ./run_cogaps.sh log"
        echo "  stop   : ./run_cogaps.sh stop"
        echo "  output : $OUTPUT   (log: $LOG)"
        ;;
    *)
        echo "usage: ./run_cogaps.sh [start|attach|log|status|stop]" >&2
        exit 1
        ;;
esac
