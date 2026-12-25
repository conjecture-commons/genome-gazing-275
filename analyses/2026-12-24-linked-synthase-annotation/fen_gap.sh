#!/bin/bash
set -euo pipefail
cd results/fen-gap
mm=../u32-next/cache/mmseqs/bin/mmseqs
c=../fen-history/cache
cat "$c"/GCA_963{782545,796685,824555,723955}.1.faa >cache/four.faa
for a in 963782545 963796685 963824555 963723955;do
  "$mm" easy-search cache/four.faa "$c/GCA_$a.1.faa" "$a.tsv" "cache/t$a" --threads 5 -s 7.5 -e 1e-5 --max-seqs 50 --format-output query,target,pident,qcov,tcov,evalue,bits >cache/$a.log 2>&1
done
"$mm" easy-search "$c/windows.faa" "$c/GCA_963723955.1.fna.gz" translated.tsv cache/tDNA --threads 5 -s 7.5 --search-type 2 --min-length 25 -e 0.01 --format-output query,target,pident,qcov,qstart,qend,tstart,tend,evalue,bits >cache/dna.log 2>&1
for a in 963824555 963796685 963782545; do
  ../fen1118/cache/minimap2-2.31/minimap2 -cx asm20 "$c/GCA_963723955.1.fna.gz" "$c/GCA_$a.1.fna.gz" 2>cache/$a.paf.log |grep 'tp:A:P'|cut -f1-12 >$a.paf
done
