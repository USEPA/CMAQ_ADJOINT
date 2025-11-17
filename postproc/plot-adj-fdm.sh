###!/bin/bash

function main {
 spc=NO2
 spc_ptb=NO2
# unit=$(chkspc.sh -u $spc)/$(chkspc.sh -u $spc_ptb)
# unit="(~F33~m~F~g/m~S~3~N~) / ppmV"

 scale=1.e5
 unit="x10~S~-5~N~ ppmV / moles/s"

 scaling=1.
 ##min=5.e-6; max=4.e-5
 min=0.4; max=3.6
 shrink=1.
 min=$(python -c "print ($min/$shrink)")
 max=$(python -c "print ($max/$shrink)")
 range="$min:$max"
 range_scatter= #$range
 wdate=2008099
 lay=1


##adj
 dbgmode=""
# dbgmode=""
 input1=~/data/ext/cmaq/adj/matt/bwd/tst-vdiff/cf-all$dbgmode
 input1=$input1/lgrid_em_$wdate.ncf
 spc1=$spc_ptb
 title1="ADJ"
 scale1=$scale

##fdm
 file=CGRID_$wdate.ncf
 ptb=1.e-1  ##moles/s
# ptbppmv=$(python -c "print ($ptb / 1000.)")
# scale2=$(python -c "print (1./$ptbppmv)")
 scale2=$(python -c "print ($scale/$ptb)")
## ptb=${ptb}ppb

 tmp1=~/data/ext/cmaq/adj/matt/fwd/tst-vdiff_emis-${spc_ptb}-$ptb/$file
 tmp2=~/data/ext/cmaq/adj/matt/fwd/tst-vdiff/$file

 tmpout=diff-in-${spc}-by-ptb$ptb-in-${spc_ptb}.ncf

 m3- -s $spc -o $tmpout $tmp1 $tmp2

 input2=$tmpout
 spc2=$spc

 title2="FDM"
 output=sens-of-${spc}-to-${spc_ptb}-l${lay}_adj${dbgmode}_adj.png

 plot2
 plot_scatter
 figure=figure_sens-$spc-to-${spc_ptb}-l${lay}_adj${dbgmode}_fdm${ptb}_scatter.png
 plot_merge
}

function plot2 {
 if [ -z "$range" ]; then
  ntile2 -dbg -s $spc1 -s2 $spc2 -scale $scale1 -scale2 $scale2 -u "$unit" -t "$title1" -t2 "$title2" -sm -l $((lay-1)) -o $output $input1 $input2
 else
  ntile2 -dbg -r $range -s $spc1 -scale $scale1 -s2 $spc2 -scale2 $scale2 -u "$unit" -t "$title1" -t2 "$title2" -sm -l $((lay-1)) -o $output $input1 $input2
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

 cat $file_adj | awk "{print \$1\" \"\$2\" \"\$3 * $scale1}" \
 >.tmp
 mv .tmp $file_adj

 file_fdm=sens_fdm.txt
 x1lay.sh -l $lay -s $spc $input2 \
          -o $file_fdm

 cat $file_fdm | awk "{print \$1\" \"\$2\" \"\$3 * $scale2}" \
 >.tmp
 mv .tmp $file_fdm

 filexy=sens_adj_fdm.txt
 paste $file_adj $file_fdm | awk '{print $1" "$2" "$3" "$6" "$6-$3}' >$filexy
 if [ ! -z "$range_scatter" ]; then
  gscatter -r $range_scatter -margin 10:2:2:5 -t "" -c 3:4 -ns \
           $filexy
 else
  gscatter -margin 10:2:2:5 -t "" -c 3:4 -ns \
           $filexy
 fi
 rm $file_adj $file_fdm $filexy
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
