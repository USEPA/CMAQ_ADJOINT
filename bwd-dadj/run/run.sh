#!/bin/sh

## SBATCH Directives
#SBATCH --export=ALL
#SBATCH -J b_dadv ##job name
#SBATCH -o log.bdadv ##standard output
#SBATCH -e log.bdadv ##standard error output
#SBATCH --partition intel ##amd/intel/matt/defq
#SBATCH --nodes=1  ##number of nodes
#SBATCH --ntasks=24 ##nprocs; check against nprocs defined for domain decomposition
#SBATCH --time=UNLIMITED ##minutes, [hours:]minutes:seconds, days-hours


if [ `basename $0` = slurm_script ]; then
##to run with slurm, `sbatch run.sh`
 export yn_slurm=Y ##Y/N; used in run.parallel.1
else
 export yn_slurm=N
 echo; echo "Not a SLURM job"
 echo; echo -n "And the job will be run on "; cat dena.txt
 echo
 read -p "press Enter to proceed or Ctrl + c to stop"
fi


export npcol=1 ##number of processors for a col
export nprow=24 ##number of processors for a row
#export npcol=1 ##number of processors for a col
#export nprow=1 ##number of processors for a row

export initdate="2008099"
export process=tst-dadj

##FDM test
export ADJ_FRC=N #Y - Use adjoint forcing files
                 #N - Create a receptor

export RECPTR_SPC=ASO4J   ##PMIJ
recptr_crl1="73 29 1"
recptr_crl2="73 29 1"
recptr_bl=C${recptr_crl1/ /R}; recptr_bl=${recptr_bl/ /L}
recptr_tr=C${recptr_crl2/ /R}; recptr_tr=${recptr_tr/ /L}

export RECPTR_BCOL_ECOL=$(echo $recptr_crl1 $recptr_crl2 | cut -d " " -f 1,4)
export RECPTR_BROW_EROW=$(echo $recptr_crl1 $recptr_crl2 | cut -d " " -f 2,5)
export RECPTR_BLEV_ELEV=$(echo $recptr_crl1 $recptr_crl2 | cut -d " " -f 3,6)  #points

export costfunc=cf-${RECPTR_SPC}-${recptr_bl}-${recptr_tr}
##export costfunc=cf-all-l1_orig
#export costfunc=cf-all-l21_orig
#export costfunc=cf-all-l21_v6-v1
##export costfunc=cf-all-l1

export ADJ_LGRID_FREQ="SYNC_STEP" ##OUTPUT_STEP ONCE SYNC_STEP

export execsuffix="-dadj_gnu"
export mpirun=/cm/shared/apps/mvapich2/gcc/64/2.1rc2-gnu4.8.2_x-slurm/bin/mpirun

dbgsuffix=""
export tdir=$HOME/data/ext/cmaq/adj/matt/bwd/$process/$costfunc$dbgsuffix; mkdir -p $tdir

for day in {08..08}; do
 export STDATE=$(date -d "2008/04/$day" +%Y%j)
 if [ ! $STDATE = $initdate ]; then ##
  export INIT_LGRID_1=$tdir/lgrid_$((STDATE+1)).ncf
  if [ ! -f "$INIT_LGRID_1" ]; then
   echo
   echo " Error: Initial LGRID file, \"$INIT_LGRID_1\" is invalid"
   echo
   exit 1
  fi
 fi

 ./run.parallel.1 2008 04 $day
done
