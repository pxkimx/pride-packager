#!/bin/bash
# Run the server from source with auto-reload. PP_KEEP_ALIVE=1: it does not quit when the browser tab closes.
cd "$(dirname "$0")"
VENV="$HOME/Library/Application Support/PRIDEPackager/venv"
PORT="${PP_PORT:-8782}"
echo "http://localhost:$PORT"
PP_KEEP_ALIVE=1 exec "$VENV/bin/python" -m uvicorn server.app:app --host 127.0.0.1 --port "$PORT" --reload --reload-dir server --reload-dir web --timeout-graceful-shutdown 2
