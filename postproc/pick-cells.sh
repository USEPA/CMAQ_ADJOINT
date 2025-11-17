#!/bin/bash

lgrid=/home/shunliu/data/ext/cmaq/adj/matt/bwd/tst-adv/cf-all-l1
lgrid=$lgrid/lgrid_2008099.ncf
lay=1
spc=O3
wtime=000000
wdate=2008099
output=sens-$spc-l$lay.txt

tmp=.tmp
x1lay.sh -l $lay -s $spc -d $wdate -t $wtime $lgrid -o $tmp
cat $tmp | sort -g -k 3 >$output
rm $tmp

output2=${output/.txt/_picked.txt}
cat /dev/null >$output2

nlines=$((148*112))

npick=20 ##total pick: npick * nseg
nseg=3

dr=$((nlines/3))
r1=1
r2=$dr

for seg in `seq $nseg`; do
 for pick in `seq $npick`; do
  np=$((RANDOM * dr / 32767)) ##random number 0 - 32767
  np=$((r1 + np))
  cat $output | sed -n "$np"p >>$output2
 done
 r1=$((r2+1))
 r2=$((r2+dr))
done
