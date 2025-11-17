#!/bin/sh

if [ `basename $0` = slurm_script ]; then
##`sbatch run.sh`
 export yn_slurm=Y ##Y/N; used in run.parallel.1
else
 export yn_slurm=N
 echo; echo "Not a SLURM job"
 echo; echo -n "And the job will be run on "; cat dena.txt
 echo
 read -p "press Enter to proceed or Ctrl + c to stop"
fi

## SBATCH Directives
#SBATCH --export=ALL
#SBATCH -J fdm-aero ##job name
#SBATCH -o log.fdm ##standard output
#SBATCH -e log.fdm ##standard error output
#SBATCH --partition intel ##amd/intel/matt/defq
#SBATCH --nodes=1  ##number of nodes
#SBATCH --ntasks=24 ##nprocs; check against nprocs defined for domain decomposition
#SBATCH --time=UNLIMITED ##minutes, [hours:]minutes:seconds, days-hours

export npcol=2 ##number of processors for a col
export nprow=12 ##number of processors for a row
export nprocs=$((npcol*nprow))

export execsuffix="-aero_gnu"  ##exe: fwd$execsuffix
##commentted out all science processes but AERO in sciproc.F
## and then recompile
##baseline run needs also to be AERO only

export mpirun=/cm/shared/apps/mvapich2/gcc/64/2.1rc2-gnu4.8.2_x-slurm/bin/mpirun

export FDM_TEST=Y ##Y/N
export PTB_SPC_NAME=ASO4J
export PTB_ABS=Y
export PTB_SIZE=0.1 ##microgram/m^3
export PTB_TIME=000000  ##perturbation at hour 0/1/2 so that CONC can be used for sens calc
export PTB_CRL1="1 1 1"
export PTB_CRL2="148 112 24"

ptb_bl=C${PTB_CRL1/ /R}; ptb_bl=${ptb_bl/ /L}
ptb_tr=C${PTB_CRL2/ /R}; ptb_tr=${ptb_tr/ /L}
ptbcase=${PTB_SPC_NAME}-${PTB_SIZE}-${ptb_bl}-${ptb_tr}-$PTB_TIME
ptbcase="_ptb-$ptbcase"
if [ $FDM_TEST = 'N' ]; then ptbcase=""; fi

##export case=tst$ptbcase
export case=tst-aero-${PTB_SPC_NAME}+${PTB_SIZE}mgm3

export tdir=$HOME/data/ext/cmaq/adj/matt/fwd/$case; mkdir -p $tdir
cd $tdir; ln -s ../all-xmmm-xwt-cadj/CGRID_2008098.ncf .; cd -

for day in {08..08}; do ##test
 ./run.parallel.1 2008 04 $day
done

exit 0
