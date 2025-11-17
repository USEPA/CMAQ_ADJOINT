#!/bin/bash

##
## shunliu zhao
## carleton university
##

function help {
 echo
 echo "usage: chkspc.sh [options] \$spc" 
 echo "       spc is spc number or name"
 echo "       cgrid checked by default"
 echo
 echo "   options:"
 echo "        -c: check conc"
 echo " -chk-chem: species checkpointed for process chem"
 echo " -chk-hadv: 107 species checkpointed for process hadv"
 echo "            also for vadv"
 echo "        -p: check precursor"
 echo "        -v: verbose"
 echo
 exit 1
}

function main {
 init "$@"
 search
 dump
}

function init {
 binhome=$(dirname `which $0`)
 spcin=""
 spclist=""
 mech=""
 type=""
 verbose=false
 unitonly=false
 showall=false

 while [ $# -gt 0 ]; do
  case $1 in #(
   -a|-all) showall=true;; #(
   -c|-conc) if [ -z "$type" ]; then
              type=conc;fi;; #(
   -chk-chem) if [ -z "$type" ]; then
              type=chk-chem;fi;; #(
   -chk-hadv) if [ -z "$type" ]; then
              type=chk-hadv;fi;; #(
   -l|-list) shift;spclist=$1;; #(
   -p|-precursor) if [ -z "$type" ]; then
              type=precursor;fi;; #(
   -u|-unit) unitonly=true;; #(
   -v|-verbose) verbose=true;; #(
   -h|-help) help;; #(
   *) spcin=$1;;
  esac
  shift
 done 
 
 if [ -z "$mech" ]; then mech=cb05cl-ae5-aq; fi
 if [ -z "$type" ]; then type=cgrid; fi

 if [ -z "$spclist" ]; then
  spclist=${binhome}/${mech}.${type}; fi

 if [ $showall = true ]; then
  less $spclist; exit 0; fi

 if [ -z "$spcin" ]; then
  echo; echo "error: spc number/name must be given"; echo; exit 2; fi

 if [ ! -f $spclist ]; then
  echo; echo "error: species list missing"; echo; exit 3; fi

##local var
 isname=true
 nspcs=$(cat $spclist | wc -l)
}

function search {
 spc=$spcin

 if [[ "$spc" =~ ^[1-9][0-9]*$ ]]; then
  isname=false
  spc=$(awk "{if ( \$1 == $spc ) {print \$1 \" \" \$2 \" \" \$3;}}" $spclist)
  if [[ "$spc" = "" ]]; then
   echo "error: spc # $spcin must be [1-$nspcs]"; exit 4;fi
 else
  spc=$(echo $spc | tr '[a-z]' '[A-Z]')
  spc=$(awk "{if ( \$2 == \"$spc\" ) {print \$1 \" \" \$2 \" \" \$3;}}" $spclist)
  if [[ "$spc" = "" ]]; then
   echo "error: spc \"$spcin\" not in \"`basename $spclist`\""; exit 4; fi
 fi
}

function dump {
 if [ $verbose = true ]; then
  echo; echo $spc; echo
 elif [ $unitonly = true ]; then
  echo $spc | cut -d " " -f 3
 elif [ $isname = true ]; then
  echo $spc | cut -d " " -f 1
 else
  echo $spc | cut -d " " -f 2
 fi
}

main "$@"; exit 0
