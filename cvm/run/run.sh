#!/bin/sh

## SBATCH Directives
#SBATCH --export=ALL
#SBATCH -J c6c1h1so2 ##job name
#SBATCH -o log.cvm ##standard output
#SBATCH -e log.cvm ##standard error output
#SBATCH --partition dena6 ##amd/intel/matt/defq
#SBATCH --nodes=1  ##number of nodes
#SBATCH --ntasks=24 ##nprocs; check against nprocs defined for domain decomposition
#SBATCH --time=UNLIMITED ##minutes, [hours:]minutes:seconds, days-hours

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

export npcol=2 ##number of processors for a col
export nprow=12 ##number of processors for a row
#export npcol=1 ##number of processors for a col
#export nprow=1 ##number of processors for a row
export nprocs=$((npcol*nprow))

dbg=''
export execsuffix="-adv${dbg}_gnu"  ##exe: pcvm$execsuffix
export mpirun=/cm/shared/apps/mvapich2/gcc/64/2.1rc2-gnu4.8.2_x-slurm/bin/mpirun

export PTB_SPC_NAME=ALL
export PTB_SIZE=1.E-12
export PTB_TIME=000000

c=$1; r=$2; l=$3
                     
export PTB_CRL1="$c $r $l" 
export PTB_CRL2="$c $r $l" 

ptb_bl=C${PTB_CRL1/ /R}; ptb_bl=${ptb_bl/ /L}
ptb_tr=C${PTB_CRL2/ /R}; ptb_tr=${ptb_tr/ /L}
ptbcase=${PTB_SPC_NAME}-${PTB_SIZE}-${ptb_bl}-${ptb_tr}-$PTB_TIME

case=tst-adv_ptb-$ptbcase$dbg

export tdir=$HOME/data/ext/cmaq/cvm/matt/tst-adv-e-12/$case; mkdir -p $tdir
export CHKDIR=$HOME/data/ext/cmaq/adj/matt/fwd/all-xmmm-xwt-cadj
cd $tdir; rm *2008099*; ln -s $CHKDIR/CGRID_2008098.ncf .; cd -

for day in {08..08}; do ##test
 ./run.matt 2008 04 $day
done

exit 0
