#!/bin/bash
# Map one PromethION run against its own sample's bins.
# Usage, from the conjecture directory: bash scripts/local/next275/rc_map.sh MFD02416 ERR11571143
set -euo pipefail

sample=$1
run=$2
root=$PWD
bin="$root/results/u32-audit/rantoul/ncbi/sratoolkit.3.4.1-mac-arm64/bin"
mm="$root/results/fen1118/cache/minimap2-2.31/minimap2"
cd "$root/results/readcheck/cache"

[[ -s "$run.sra" ]] || { echo "missing $run.sra" >&2; exit 1; }
shasum -a 256 "$run.sra" > "../$run.sha256"

# Stream the reads straight into the mapper so no multi-hundred-GB FASTQ is written.
# --cs records the per-base difference string, which the indel check needs.
rm -rf "$run.tmp"; mkdir -p "$run.tmp"
"$bin/fasterq-dump" --stdout --concatenate-reads -e 4 -t "$run.tmp" "$run.sra" \
  2> "../logs/$run.dump.log" \
  | "$mm" -cx map-ont -t 12 --secondary=no --cs "ref_$sample.fa" - \
    2> "../logs/$run.map.log" \
  | gzip -1 > "$run.paf.gz"

rm -rf "$run.tmp"
echo "$run: $(gzcat "$run.paf.gz" | wc -l | tr -d ' ') alignments"
