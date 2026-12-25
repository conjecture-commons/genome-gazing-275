#!/bin/bash
set -euo pipefail
bin="$PWD/results/u32-audit/rantoul/ncbi/sratoolkit.3.4.1-mac-arm64/bin"
cd results/fen1118/cache
run=$1
[[ "$run" == SRR8464962 || "$run" == SRR8465028 ]]
[[ $(wc -c < "$run.sra") -eq $(awk 'tolower($1)=="content-length:" {printf "%.0f", $2}' "$run.headers" | tr -d '\r') ]]
shasum -a 256 "$run.sra" > "../$run.sha256"
"$bin/fasterq-dump" --split-files -e 6 -t "$run.tmp" "$run.sra" 2>"../$run.dump.log"
./minimap2-2.31/minimap2 -ax sr -t 7 --secondary=no --sam-hit-only joint.fa "${run}_1.fastq" "${run}_2.fastq" 2>"../$run.map.log" | gzip -1 > "$run.sam.gz"
