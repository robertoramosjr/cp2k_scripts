#!/bin/bash
#PBS -N azo_negf_smoke120
#PBS -q par120
#PBS -l nodes=3:ppn=40
#PBS -l walltime=00:15:00
#PBS -j oe
#PBS -o job.log
#PBS -M robeerto.aguiar.ramos@gmail.com
#PBS -m abe
# Smoke multi-no (3x40) para validar bootstrap pbsdsh e fabric (shm:ofa) antes da producao NEGF.
cd $PBS_O_WORKDIR
source ~/software/cp2k_env.sh
source ~/skills/global/job_watchdog.sh
export I_MPI_HYDRA_BOOTSTRAP=pbsdsh I_MPI_FABRICS=shm:ofa I_MPI_DEBUG=5 WATCHDOG_IDLE_SEC=600
hostname
sort -u $PBS_NODEFILE
run_watched mpirun -np 120 hostname > smoke_hosts.out 2>&1; rc=$?
echo rc=$rc
grep -c -i "ofa\|provider" smoke_hosts.out
exit $rc
