#!/bin/sh
set -eu
ME=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$ME/mapper_bin" ]; then
  "$ME/build.sh"
fi
exec "$ME/mapper_bin" "$@"
