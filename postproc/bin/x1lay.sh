#!/bin/bash

##
## shunliu zhao
## carleton university
##

function help {
 echo
 echo "  x1lay.sh: extract a lay/col/row at a given time for a species"
 echo "-----------------------------------------------------------------"
 echo
 echo "   usage: x1lay.sh [options] file"
 echo 
 echo "      -l: set layer"
 echo "          -c for columen"
 echo "          -r for row"
 echo "      -s: set species name"
 echo "      -d: set julian day"
 echo "      -t: set time (HHMMSS)"
 echo "      -o: set output name"
 echo "      -i: change retrieval method from xtract3 to interpx"
##interpx: interpolate <variable> from <file> to <time>, with a user-defined window
##xtract3: READ <window> of <timestep> of <variable> from <file>
##read3: read <timestep> of <layer> of <variable> from <file>
 echo "      -n: dry run"
 echo
 echo " example: x1lay.sh -d \$wdate -t \$wtime -s \$spc -l \$lay -o \$output \$input"
 echo
 exit 1
}

##init
wl=1; ws=""; wtime=""
dryrun=false
input=""
output=""
##default output construct in x1lay: ${filename}-$ws-l${wl}-${wdate}-${wtime}.txt
#### vname3d(1) used if ws not specified

method="xtract3"

 while [ $# -gt 0 ]; do
  case "$1" in #(
   -d) shift; wdate=$1;; #(
   -i|-interpx) method='interpx';; #(
   -l) shift; wl=$1;; #(
   -c) shift; wl=""; wc=$1;; #(
   -r) shift; wl=""; wr=$1;; #(
   -n) dryrun=true;; #(
   -o) shift; output=$1;; #(
   -s) shift; ws=$1;; #(
   -t) shift; wtime=$1;; #(
   -h|-help) help;;
   *) input=$1;;
  esac
  shift
 done

 if [ ! -f "$input" ]; then
  echo; echo "***"
  echo "err: file \"$input\" does not exists"
  echo "***"; echo
  exit 2
 fi

 if [ "$wtime" = 240000 ]; then
  wtime=000000
  wdate=$((wdate+1))
 fi

 export input; export output
 export method
 export ws; export wdate; export wtime

 if [ ! -z $wl ]; then export wl1=$wl; export wl2=$wl; fi 
 if [ ! -z $wc ]; then export wc1=$wc; export wc2=$wc; fi
 if [ ! -z $wr ]; then export wr1=$wr; export wr2=$wr; fi

 binhome=$(dirname `which $0`)/exe
##init end


function main {
 dump_setup
 if [ ! $dryrun = true ]; then
  retrieve; fi
}


function dump_setup {
 echo
 echo "=== setups ==="
 echo "input: $input"
 echo "date: $wdate"
 echo "time: $wtime"
 echo "species: $ws"
 echo "layer: $wl"
 echo "output: $output"
 echo
}


function retrieve {
 $binhome/x1lay
}


main; exit 0
