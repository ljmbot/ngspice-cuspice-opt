#!/bin/sh
# Simulation server for the local network. Options are passed on, e.g. ./serve.sh --workers 3
# For this machine only: ./serve.sh --host 127.0.0.1
cd "$(dirname "$0")" || exit 1
exec python3 simserver.py --host 0.0.0.0 "$@"
