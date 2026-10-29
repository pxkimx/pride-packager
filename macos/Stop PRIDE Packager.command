#!/bin/bash
# Stops PRIDE Packager if it is running (same as "Quit" in the app). Closing its browser tab also quits it.
PORT="${PP_PORT:-8782}"
if curl -s -m 2 "http://localhost:$PORT/api/health" 2>/dev/null | grep -q pride-packager; then
  curl -s -m 2 -X POST "http://localhost:$PORT/api/quit" >/dev/null 2>&1; sleep 1
  lsof -nP -iTCP:"$PORT" -sTCP:LISTEN -t 2>/dev/null | xargs kill 2>/dev/null
  echo "PRIDE Packager stopped."
else
  echo "PRIDE Packager was not running."
fi
sleep 1
