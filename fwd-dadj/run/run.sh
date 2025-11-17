#!/bin/sh

## SBATCH Directives
#SBATCH --export=ALL
#SBATCH -J f_dadv ##job name
#SBATCH -o log.fdadv ##standard output
#SBATCH -e log.fdadv ##standard error output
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

export execsuffix="-dadj_gnu"  ##exe: fwd$execsuffix
export mpirun=/cm/shared/apps/mvapich2/gcc/64/2.1rc2-gnu4.8.2_x-slurm/bin/mpirun

export FDM_TEST=N ##Y
export PTB_SPC_NAME=SO2
export PTB_SIZE=0.1 ##0.1 for a 10% perturbation
export PTB_TIME=230000  ##perturbation at hour 0/1/2 so that CONC can be used for sens calc
export PTB_CRL1="107 68 1"
export PTB_CRL2="107 68 1"

ptb_bl=C${PTB_CRL1/ /R}; ptb_bl=${ptb_bl/ /L}
ptb_tr=C${PTB_CRL2/ /R}; ptb_tr=${ptb_tr/ /L}
ptbcase=${PTB_SPC_NAME}-${PTB_SIZE}-${ptb_bl}-${ptb_tr}

case=tst-dadj
export tdir=$HOME/data/ext/cmaq/adj/matt/fwd/$case; mkdir -p $tdir
cd $tdir; ln -s ../all-xmmm-xwt-cadj/CGRID_2008098.ncf .; cd -

for day in {08..08}; do
 ./run.parallel.1 2008 04 $day
done
