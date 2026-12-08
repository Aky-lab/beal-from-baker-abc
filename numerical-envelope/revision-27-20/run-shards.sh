#!/bin/bash
set -eu
exe=$1
parts=$2
prefix=$3
pids=()
for ((i=0;i<parts;i++)); do ./$exe "$i" "$parts" < rows > "$prefix-$i.txt" & pids+=("$!"); done
for pid in "${pids[@]}"; do wait "$pid"; done
for ((i=0;i<parts;i++)); do tail -n 1 "$prefix-$i.txt"; done
