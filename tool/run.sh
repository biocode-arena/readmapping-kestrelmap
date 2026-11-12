#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -x "$DIR/kestrel" ]; then
    "$DIR/build.sh"
fi
exec "$DIR/kestrel" "$1" "$2" "$3" "${4:-8}"
