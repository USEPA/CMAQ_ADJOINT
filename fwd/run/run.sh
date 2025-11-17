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
#SBATCH -J fwd ##job name
#SBATCH -o log.fwd ##standard output
#SBATCH -e log.fwd ##standard error output
#SBATCH --partition dena6 ##amd/intel/matt/defq
#SBATCH --nodes=1  ##number of nodes
#SBATCH --ntasks=24 ##nprocs; check against nprocs defined for domain decomposition
#SBATCH --time=UNLIMITED ##minutes, [hours:]minutes:seconds, days-hours

export npcol=2 ##number of processors for a col
export nprow=12 ##number of processors for a row
export nprocs=$((npcol*nprow))

export execsuffix="_gnu"  ##exe: fwd$execsuffix

export mpirun=/cm/shared/apps/mvapich2/gcc/64/2.1rc2-gnu4.8.2_x-slurm/bin/mpirun

export case=tst ##chk LGRID_EM_FILE
export tdir=$HOME/data/ext/cmaq/adj/matt/fwd/$case; mkdir -p $tdir
cd $tdir; ln -s ../all-xmmm-xwt-cadj/CGRID_2008098.ncf .; cd -

for day in {08..08}; do ##test
 ./run.parallel.1 2008 04 $day
done

exit 0
