#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
for f in census_full/*.cpp src/*.cpp;do
    extra=()
    if [[ $f == census_full/* ]];then extra=(-DNMAX=18);fi
    g++ -O3 -march=native -std=c++17 "${extra[@]}" "$f" -o bin/$(basename "$f" .cpp)
done
