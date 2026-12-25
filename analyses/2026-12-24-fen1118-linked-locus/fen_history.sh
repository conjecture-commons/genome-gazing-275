#!/bin/bash
# Replay from conjectures/275-u32-sterol with the earlier U32 comparison cache.
set -euo pipefail
d=results/fen-history
mkdir -p "$d/cache"
if [[ ! -s "$d/family.tsv" ]]; then
  curl -fsSL https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz | gzip -dc | LC_ALL=C grep -F 'f__Fen-1088;' > "$d/family.tsv"
fi
run_stage() {
  uv run --no-project --python 3.12 --with pyrodigal==3.7.1 --with pyhmmer==0.12.3 --with biopython==1.89 --with pyfamsa==0.7.0 python "scripts/local/next275/fen_$1.py"
}
run_stage fetch
run_stage panel
(
  cd "$d"
  cat cache/G*.faa >cache/all.faa
  ../u32-next/cache/mmseqs/bin/mmseqs easy-cluster cache/all.faa cache/core cache/tmp --min-seq-id 0.35 -c 0.8 --cov-mode 0 --threads 8 --cluster-mode 2 -s 5.7 >cache/core.log 2>&1
)
run_stage trees
run_stage matched
run_stage quartets
run_stage context
run_stage sites
run_stage neighbors
run_stage windows
(
  cd "$d"
  mm=../u32-next/cache/mmseqs/bin/mmseqs
  "$mm" easy-search cache/se_query.faa cache/dna.fa translated.tsv cache/translated --search-type 2 --min-length 25 -s 7.5 --threads 6 -e 0.001 --format-output 'query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits' >cache/search.log 2>&1
  for pair in window:reviewed windows:annotations; do
    "$mm" easy-search "cache/${pair%:*}.faa" ../u32-next/cache/swissDB "${pair#*:}.tsv" "cache/tmp_${pair%:*}" -s 7.5 -e 0.00001 --threads 4 --format-output 'query,target,pident,qcov,tcov,evalue,bits,theader' >"cache/${pair#*:}.log" 2>&1
  done
)
run_stage check
