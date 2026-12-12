#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -march=native -std=c++17 -pthread mapper.cpp -o mapper_bin
