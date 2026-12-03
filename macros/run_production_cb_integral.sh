#!/bin/sh
set -eu

macro_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
production_executable="$macro_dir/run_production_cb_integral"

if [ ! -x "$production_executable" ]; then
    printf 'Build %s using the command in README.md.\n' "$production_executable" >&2
    exit 1
fi
exec "$production_executable"
