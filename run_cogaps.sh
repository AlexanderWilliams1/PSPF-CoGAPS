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
# Edit the four launcher vars below. All pipeline parameters live in the JSON
# config, not here.
# =====================================================================
set -euo pipefail

# ---- launcher settings (edit these) ---------------------------------
SESSION="cogaps"                       # tmux session name
CONFIG="./cogaps_config.json"          # pipeline config (all params)
APPTAINER_IMAGE="${APPTAINER_IMAGE:-/mnt/DATA/home/lenin823543/CoGAPS_3k/cogaps.sif}"                  # path to .sif to run inside Apptainer;
                                       # leave EMPTY to use system python+R.
PYTHON="python3"                       # python interpreter (host or in-container)
# ---------------------------------------------------------------------

here() { cd "$(dirname "$(readlink -f "$0")")"; }
here

[ -f "$CONFIG" ] || { echo "ERROR: config not found: $CONFIG" >&2; exit 1; }

# resolve output dir from the JSON (python is guaranteed available)
OUTPUT="$("$PYTHON" - "$CONFIG" <<'PY'
import json, sys
c = json.load(open(sys.argv[1]))
# support grouped {"paths":{"output":...}} or flat {"output":...}
out = (c.get("paths", {}) or {}).get("output") or c.get("output") or "./cogaps_results"
print(out)
PY
)"
mkdir -p "$OUTPUT"
LOG="$OUTPUT/run.log"

# build the command that runs inside tmux
if [ -n "$APPTAINER_IMAGE" ]; then
    [ -f "$APPTAINER_IMAGE" ] || { echo "ERROR: Apptainer image not found: $APPTAINER_IMAGE" >&2; exit 1; }
    # --no-home blocks host $HOME from being mounted, preventing R from discovering ~/R/...; R_LIBS_USER is unset to stop the default library path fallback.
    RUN="apptainer exec --cleanenv \
        --no-home \
        --bind \"$PWD\":\"$PWD\" \
        --pwd \"$PWD\" \"$APPTAINER_IMAGE\" $PYTHON main_cogaps.py --config \"$CONFIG\""
else
    RUN="$PYTHON main_cogaps.py --config \"$CONFIG\""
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
