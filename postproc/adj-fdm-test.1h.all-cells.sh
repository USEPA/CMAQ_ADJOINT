#!/bin/bash


function main {
 init

 cells="111:66:1
 100:53:1
 80:29:1
 18:54:1
 73:29:1
 101:64:1
 "
 
 for cell in $cells; do
  get_sens
 done
}

function init {
 scf=ASO4J
 sptb=SO2
 #sptb=ASO4J
 #scf=O3
 #sptb=NO2
 ptb=0.1
 #ptb=1.0
 tptb=230000

 output1=sens.txt
 echo CADJ DADJ CADJ_v1-eq4 CADJ_v6-v1 FDM"(ptb:$ptb)" >$output1
 output2=conc.txt; echo "$sptb $scf" >$output2
 output3=sens_sn.txt; cat /dev/null >$output3
 echo CADJ DADJ CADJ_v1-eq4 CADJ_v6-v1 FDM"(ptb:$ptb)" >$output3
}

function get_sens {
 PTB_CRL1=${cell//:/ }
 PTB_CRL2=${cell//:/ }
 recptr_crl1=${cell//:/ }
 recptr_crl2=${cell//:/ }
 
 ##9-cell
 ##PTB_CRL1="110 65 1"
 ##PTB_CRL2="112 67 1"
 ##recptr_crl1="110 65 1"
 ##recptr_crl2="112 67 1"
 
 ptb_bl=C${PTB_CRL1/ /R}; ptb_bl=${ptb_bl/ /L}
 ptb_tr=C${PTB_CRL2/ /R}; ptb_tr=${ptb_tr/ /L}
 ptbcase=$sptb-${ptb}-${ptb_bl}-${ptb_tr}-${tptb}
 echo "ptb case: $ptbcase"
 
 ptbc1=$(echo $PTB_CRL1 | cut -d " " -f1)
 ptbr1=$(echo $PTB_CRL1 | cut -d " " -f2)
 ptbl1=$(echo $PTB_CRL1 | cut -d " " -f3)
 
 ptbc2=$(echo $PTB_CRL2 | cut -d " " -f1)
 ptbr2=$(echo $PTB_CRL2 | cut -d " " -f2)
 ptbl2=$(echo $PTB_CRL2 | cut -d " " -f3)
 
 cfc1=$(echo $recptr_crl1 | cut -d " " -f1)
 cfr1=$(echo $recptr_crl1 | cut -d " " -f2)
 cfl1=$(echo $recptr_crl1 | cut -d " " -f3)
 
 cfc2=$(echo $recptr_crl2 | cut -d " " -f1)
 cfr2=$(echo $recptr_crl2 | cut -d " " -f2)
 cfl2=$(echo $recptr_crl2 | cut -d " " -f3)
 
 recptr_bl=C${recptr_crl1/ /R}; recptr_bl=${recptr_bl/ /L}
 recptr_tr=C${recptr_crl2/ /R}; recptr_tr=${recptr_tr/ /L}
 
 costfunc=cf-${scf}-${recptr_bl}-${recptr_tr}
 echo "cf case: $costfunc"
 
 ssadj=0.
 ssadj_dadj=0.
 ssadj_v1=0.
 
 for c in `seq $ptbc1 $ptbc2`; do
  for r in `seq $ptbr1 $ptbr2`; do
   for l in `seq $ptbl1 $ptbl2`; do
    input=CONC_2008098.ncf
    input=~/data/ext/cmaq/adj/matt/fwd/all-xmmm-xwt-cadj/$input
    if [ ! -f $input ]; then
     echo "  ** error 000 ** invalid file: \"$input\""; exit 1;fi
    ccf0=$(x1.sh -s $sptb -c $c -r $r -l $l -t $tptb $input)
    echo "conc of $sptb at $tptb of c${c}r${r}l$l = $ccf0"
 
    input=lgrid_2008098.ncf
    input=~/data/ext/cmaq/adj/matt/bwd/all-xmmm-xwt-cadj/${costfunc}-rb2/$input
    if [ ! -f $input ]; then
     echo "  ** error 001 ** invalid file: \"$input\""; exit 1;fi
    sadj=$(x1.sh -s $sptb -c $c -r $r -l $l -t $tptb $input)
    echo "cadj sens to $sptb at $tptb of c${c}r${r}l$l = $sadj"
    ssadj=$(python -c "print($ssadj + $sadj*$ccf0)")
    echo "semi-normalized cadj sens to $sptb at $tptb of c${c}r${r}l$l = $ssadj"
 
    input=lgrid_2008098.ncf
    input=~/data/ext/cmaq/adj/matt/bwd/all-xmmm-xwt-dadj/${costfunc}_rb2/$input
    if [ ! -f $input ]; then
     echo "  ** error 002 ** invalid file: \"$input\""; exit 1;fi
    sadj_dadj=$(x1.sh -s $sptb -c $c -r $r -l $l -t $tptb $input)
    echo "dadj sens to $sptb at $tptb of c${c}r${r}l$l = $sadj_dadj"
    ssadj_dadj=$(python -c "print($ssadj_dadj + $sadj_dadj * $ccf0)")
    echo "semi-normalized dadj sens to $sptb at $tptb of c${c}r${r}l$l = $ssadj_dadj"
 
 ##input=lgrid_2008098.ncf
 ##input=~/data/ext/cmaq/adj/matt/bwd/all-xmmm-xwt-dadj/hadv-only/${costfunc}_pedram/$input
 ##sadj_pedram=$(x1.sh -s $sptb -c $c -r $r -l $l -t $tptb $input)
 
 ##   input=lgrid_2008098.ncf
 ##   input=~/data/ext/cmaq/adj/matt/bwd/all-xmmm-xwt-dadj/${costfunc}_rb2/$input
 ##   if [ ! -f $input ]; then
 ##    echo "  ** error 005 ** invalid file: \"$input\""; exit 1;fi
 ##   sadj_rb2=$(x1.sh -s $sptb -c $c -r $r -l $l -t $tptb $input)
 ##   ssadj_rb2=$(python -c "print($ssadj_rb2 + $sadj_rb2 * $ccf0)")
 
    input=lgrid_2008098.ncf
    input=~/data/ext/cmaq/adj/matt/bwd/all-w-filter/${costfunc}_v1-eq4/$input
    if [ ! -f $input ]; then
     echo "  ** error 002 ** invalid file: \"$input\""; fi ## exit 1;fi
    sadj_v1=$(x1.sh -s $sptb -c $c -r $r -l $l -t $tptb $input)
    echo "sadj_v1 sens to $sptb at $tptb of c${c}r${r}l$l = $sadj_v1"
    ssadj_v1=$(python -c "print($ssadj_v1 + $sadj_v1 * $ccf0)")
    echo "semi-normalized adj_v1 sens to $sptb at $tptb of c${c}r${r}l$l = $ssadj_v1"

    input=lgrid_2008098.ncf
    input=~/data/ext/cmaq/adj/matt/bwd/all-w-filter/${costfunc}_v6-v1/$input
    if [ ! -f $input ]; then
     echo "  ** error 002 ** invalid file: \"$input\""; fi ## exit 1;fi
    sadj_v6v1=$(x1.sh -s $sptb -c $c -r $r -l $l -t $tptb $input)
    echo "sadj_v6v1 sens to $sptb at $tptb of c${c}r${r}l$l = $sadj_v6v1"
    ssadj_v6v1=$(python -c "print($ssadj_v6v1 + $sadj_v6v1 * $ccf0)")
    echo "semi-normalized adj_v6v1 sens to $sptb at $tptb of c${c}r${r}l$l = $ssadj_v6v1"
   done
  done
 done
 
 ccf1=0.
 count=0
 for c in `seq $cfc1 $cfc2`; do
  for r in `seq $cfr1 $cfr2`; do
   for l in `seq $cfl1 $cfl2`; do
    input=CGRID_2008098.ncf
    input=~/data/ext/cmaq/adj/matt/fwd/all-xmmm-xwt-cadj/$input
    if [ ! -f $input ]; then
     echo "  ** error 003 ** invalid file: \"$input\""; exit 1;fi
    ccf=$(x1.sh -s $scf -c $c -r $r -l $l $input)
    ccf1=$(python -c "print($ccf1 + $ccf)")
    count=$((count+1))
   done
  done
 done
 ccf1=$(python -c "print($ccf1 / $count)")
 echo "final conc of $scf at c${c}r${r}l$l = $ccf1"
 
 ccf2=0.
 for c in `seq $cfc1 $cfc2`; do
  for r in `seq $cfr1 $cfr2`; do
   for l in `seq $cfl1 $cfl2`; do
    input=CGRID_2008098.ncf
    input=~/data/ext/cmaq/adj/matt/fwd/all-xmmm-xwt-cadj_ptb-${ptbcase}/$input
    if [ ! -f $input ]; then
     echo "  ** error 004 ** invalid file: \"$input\""; exit 1;fi
    ccf=$(x1.sh -s $scf -c $c -r $r -l $l $input)
    ccf2=$(python -c "print($ccf2 + $ccf)")
   done
  done
 done
 ccf2=$(python -c "print($ccf2 / $count)")
 
 cdiff=$(python -c "print ($ccf2 - $ccf1)")
 
 ssfdm=$(python -c "print ($cdiff/$ptb)")
 sfdm=$(python -c "print ($cdiff/$ptb/$ccf0)")
 
 echo $sadj $sadj_dadj $sadj_v1 $sadj_v6v1 $sfdm >>$output1
 echo $ssadj $ssadj_dadj $ssadj_v1 $ssadj_v6v1 $ssfdm >>$output3
 echo $ccf0 $ccf1 >>$output2
# echo
# echo "Semi-normalized Sensitivity of $scf to $sptb @ $tptb"
# echo "--------------------------------------"
# ( echo CADJ DADJ CADJ_v1-eq4 FDM"(ptb:$ptb)"
#   echo $ssadj $ssadj_dadj $ssadj_v1 $ssfdm
# ) | column -t
# echo
}

main "$@"
exit 0
