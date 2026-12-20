#!/bin/sh
set -eu

docs_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
port=${1:-8000}

julia --startup-file=no --project="$docs_dir" "$docs_dir/make.jl"
exec npm --prefix "$docs_dir" run docs:preview -- --port "$port" --strictPort
