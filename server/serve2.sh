#!/bin/sh
# A second server next to serve.sh, on port 8091. It has its own jobs and its own
# queue; the access key and the model library are those of the first server.
cd "$(dirname "$0")" || exit 1
exec python3 simserver.py --host 0.0.0.0 --port 8091 --data ./data2 --shared ./data "$@"
