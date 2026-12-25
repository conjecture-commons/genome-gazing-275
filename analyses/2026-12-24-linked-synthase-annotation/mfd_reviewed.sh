#!/bin/bash
set -euo pipefail
cd results/fen-gap
awk '/^>/{p=($0~/963723955.1\|c8_1(4[4-9]|5[0-9]|60)$/ || $0~/963824555.1\|c0_(9[0-9]|10[0-6]|3[01][0-9]|32[0-9])$/)}p' cache/four.faa >cache/regions.faa
awk '/^>/{p=($0~/963737265.1\|c15_([12][0-9]|3[0-5])$/)}p' ../fen-history/cache/all.faa >cache/extra.faa
for q in regions extra candidates; do
  out=$q
  if [[ $q == candidates ]]; then out=reviewed; fi
  ../u32-next/cache/mmseqs/bin/mmseqs easy-search cache/$q.faa ../u32-next/cache/swissDB "$out.tsv" "cache/search_$q" -s 7.5 -e 1e-5 --threads 4 --format-output 'query,target,pident,qcov,tcov,evalue,bits,theader' >cache/search_$q.log 2>&1
done
