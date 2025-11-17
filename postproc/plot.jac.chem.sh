#!/bin/bash

size=1000

function gettics_gas {
##72 gas species
 tics_gas='('
 for ns in `seq 71`; do
  spc=$(chkspc.sh $ns)
  tics_gas=$tics_gas"\"$spc\" $ns,"
 done

 ns=72
 spc=$(chkspc.sh $ns)
 tics_gas=$tics_gas"\"$spc\" $ns)"
}


gettics_gas
#ytics="0,1,73"
ytics=$tics_gas
xtics=$tics_gas" rotate"

range="1.e-6:1.e1"

file=jac_adj.txt
absfile=jac_adj_abs.txt
cat $file | sed 's/ -/ /' >$absfile
title="ADJ: ABS(∂X/∂Y)"
gtile -xr 0:73 -yr 0:73 -margin 10:2:4:8 -ytics "$ytics" -xtics "$xtics" \
      -log -cbfmtl -r $range -t "$title" -s $size $absfile
rm $absfile

file=jac_cvm.txt
absfile=jac_cvm_abs.txt
cat $file | sed 's/ -/ /' >$absfile
title="CVM: ABS(∂X/∂Y)"
gtile -xr 0:73 -yr 0:73 -margin 10:2:4:8 -ytics "$ytics" -xtics "$xtics" \
      -log -cbfmtl -r $range -t "$title" -s $size $absfile
rm $absfile

pica jac_adj_abs.png jac_cvm_abs.png -ph -w $((size*2)) -o figure-chem-jac-adj-cvm.png

mv jac_adj_abs.png figure-chem-jac-adj.png
mv jac_cvm_abs.png figure-chem-jac-cvm.png
