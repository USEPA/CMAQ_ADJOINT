#!/bin/bash

function main {
 spc=ASO4J
 spc_ptb=ASO4I
# unit=$(chkspc.sh -u $spc)/$(chkspc.sh -u $spc_ptb)
 unit="(~F33~m~F~g/m~S~3~N~) / ~F33~m~F~g/m~S~3~N~)"
 scaling=1.
 min=0.; max=2.4
 scale=1
 min=$(python -c "print ($min/$scale)")
 max=$(python -c "print ($max/$scale)")
 range="$min:$max"
 range_scatter=$range
 wdate=2008099
 lay=1

##adj
 dbgmode="_relax-more"
# dbgmode=""
 input1=~/data/ext/cmaq/adj/matt/bwd/tst-aero/cf-aso4j$dbgmode
 input1=$input1/lgrid_$wdate.ncf
 spc1=$spc_ptb
 title1="ADJ"

##cvm
 file=SGRID_$wdate.ncf
 input2=~/data/ext/cmaq/cvm/matt/tst-aero-${spc_ptb}
 input2=$input2/$file
 spc2=$spc

 title2="CVM"
 output=sens-of-${spc}-to-${spc_ptb}-l${lay}_adj${dbgmode}_cvm.png

 plot2
 plot_scatter
 figure=figure_sens-$spc-to-${spc_ptb}-l${lay}_adj${dbgmode}_cvm_scatter.png
 plot_merge
}

function plot2 {
 if [ -z "$range" ]; then
  ntile2 -dbg -ts2 24 -s $spc1 -s2 $spc2 -u "$unit" -t "$title1" -t2 $"title2" -sm -l $((lay-1)) -o $output $input1 $input2
 else
  ntile2 -dbg -ts2 24 -r $range -s $spc1 -s2 $spc2 -u "$unit" -t "$title1" -t2 "$title2" -sm -l $((lay-1)) -o $output $input1 $input2
 fi

 tmp=.tmp.png
 convert -trim $output $tmp
 convert -bordercolor White -border 10x10 $tmp $output
 rm $tmp
}

function plot_scatter {
 file_adj=sens_adj.txt
 x1lay.sh -l $lay -s $spc_ptb $input1 -d $wdate -t 000000 \
          -o $file_adj

 file_cvm=sens_cvm.txt
 x1lay.sh -l $lay -s $spc $input2 -d $wdate -t 240000\
          -o $file_cvm

 filexy=sens_adj_cvm.txt
 paste $file_adj $file_cvm | awk '{print $1" "$2" "$3" "$6" "$6-$3}' >$filexy
 if [ ! -z "$range_scatter" ]; then
  gscatter -r $range_scatter -margin 10:2:2:5 -t "" -c 3:4 -ns \
           $filexy
 else
  gscatter -margin 10:2:2:5 -t "" -c 3:4 -ns \
           $filexy
 fi

 rm $file_adj $file_cvm $filexy
}

function plot_merge {
 size=900
 files=$output
 files=$files" ${filexy/.txt/.png}"

 pica -ph -w $size $files -o $figure
 rm $files
}

main "$@"
exit 0
