#!/bin/bash

##
## shunliu zhao
## carleton university
##

function help {
 echo
 echo "  x1.sh: extract data for one point at one time"
 echo "----------------------------------------------------"
 echo
 echo "   usage: x1.sh [options] file"
 echo 
 echo "      -c: set column"
 echo "      -r: set row"
 echo "      -l: set layer"
 echo "      -s: set species name"
 echo "      -d: date"
 echo "      -t: time"
 echo "      -n: dry run"
 echo
 echo " example: x1day.sh -c 2 -r 3 -l 1 -s SRFATKN  $file"
 echo
 exit 1
}

function main {
 init "$@"
 if [ $verbose = true ]; then dump_setup; fi
 if [ ! $dryrun = true ]; then retrieve; fi
}

function init {
 wc=1; wr=1; wl=1; ws=O3
 wdate=""; wtime=000000
 dryrun=false; verbose=false
 while [ $# -gt 0 ]; do
  case "$1" in #(
   -c) shift; wc=$1;; #(
   -r) shift; wr=$1;; #(
   -l) shift; wl=$1;; #(
   -s) shift; ws=$1;; #(
   -d) shift; wdate=$1;; #(
   -t) shift; wtime=$1;; #(
   -n) dryrun=true;; #(
   -v) verbose=true;; #(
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

 export wc; export wr; export wl; export ws
 export input
 if [ -z "$wdate" ]; then
  wdate=$(ncdump -h $input | grep ":SDATE = " | awk '{print $3}')
 fi
 export wdate; export wtime

 binhome=$(dirname `which $0`)/exe
}

function dump_setup {
 echo
 echo "=== setups ==="
 echo "input: $input"
 echo "wdate: $wdate"
 echo "wtime: $wtime"
 echo "step size (min): $wtstep"
 echo "point: (col: $wc, row: $wr, lay: $wl, spc: $ws)"
 echo
}

function retrieve {
 if [ $wtime -eq 240000 ]; then
  wtime=000000
  export wdate=$((wdate+1))
 fi
 if [ $verbose = true ]; then
  echo -n "Value: "; fi
 exec $binhome/x1 | grep 'slzx1' | awk '{print " "$3}'
}

main "$@"; exit 0
