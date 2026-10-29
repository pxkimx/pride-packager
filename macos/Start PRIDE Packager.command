#!/bin/bash
# Double-click: runs PRIDE Packager inside a Terminal window so every message is visible (use it if the app will
# not open). Same environment and data as the app.
cd "$(dirname "$0")" || exit 1
APP="$(pwd)/PRIDE Packager.app/Contents/Resources/app"
[ -d "$APP" ] || APP="$(pwd)"
MODE=terminal exec /bin/bash "$APP/launch.sh"
