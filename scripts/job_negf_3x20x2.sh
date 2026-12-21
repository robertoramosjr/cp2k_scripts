#!/bin/bash
#PBS -N azo_negf_3x20x2
#PBS -q par120
#PBS -l nodes=3:ppn=40
#PBS -l walltime=72:00:00
#PBS -j oe
#PBS -o job.log
#PBS -M robeerto.aguiar.ramos@gmail.com
#PBS -m abe
# Produção NEGF ponte trans -S/-S: 3 nós x 40 núcleos = 120 núcleos usados por inteiro.
# 60 ranks MPI (20/nó) x 2 threads OMP. Substitui o 6x20 (inviável: par120 aceita só 3 nós).
cd $PBS_O_WORKDIR
source ~/software/cp2k_env.sh
source ~/skills/global/job_watchdog.sh
export I_MPI_HYDRA_BOOTSTRAP=rsh I_MPI_HYDRA_BOOTSTRAP_EXEC=/opt/pbs/bin/pbs_tmrsh
export I_MPI_FABRICS=shm:ofi OMP_NUM_THREADS=2 OMP_STACKSIZE=512M WATCHDOG_IDLE_SEC=3600
export I_MPI_JOB_RESPECT_PROCESS_PLACEMENT=off
ulimit -s unlimited
P=azo_bridge_negf
INP=$P.inp
OUT=$P.out; [ -f $OUT ] && OUT=$P.${PBS_JOBID%%.*}.out
hostname; sort $PBS_NODEFILE | uniq -c; which cp2k.psmp || exit 1
[ $(sort -u $PBS_NODEFILE | wc -l) -eq 3 ] || { echo "ERRO: esperados 3 nós"; exit 1; }
run_watched mpirun -np 60 -ppn 20 -genv OMP_NUM_THREADS 2 cp2k.psmp -i $INP -o $OUT; rc=$?
echo rc=$rc
grep -E "NEGF run converged|NOT converged|PROGRAM ENDED" $OUT | tail -3
exit $rc
