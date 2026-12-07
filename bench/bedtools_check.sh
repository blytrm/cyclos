#!/usr/bin/env bash
# Independent observed F per chromosome via bedtools (merged query vs merged target).
cd "$(dirname "$0")"; E=../examples
zcat $E/repeats.bed.gz | bedtools merge -i - > out/t_merged.bed
sort -k1,1 -k2,2n $E/clusters.bed | bedtools merge -i - > out/q_merged.bed
bedtools intersect -a out/q_merged.bed -b out/t_merged.bed | awk '{c[$1]+=$3-$2} END{for(k in c)print k,c[k]}' | sort > out/cov.txt
awk '{q[$1]+=$3-$2} END{for(k in q)print k,q[k]}' out/q_merged.bed | sort | join - out/cov.txt | awk '{printf "%s\t%.9f\n",$1,$3/$2}'
rm -f out/t_merged.bed out/q_merged.bed out/cov.txt
