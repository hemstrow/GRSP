#!/bin/bash -l
#SBATCH -t 2-4:00:00
#SBATCH --mem=1G
#SBATCH -J stats_handler
#SBATCH -A christ99
#SBATCH --output=./slurm_%x_%A_%a.out
#SBATCH --error=./slurm_%x_%A_%a.err

set -e

echo "Starting!"
start=0 # starting job (-1, since the SLURM_ARRAY_TASK_ID will be added, so to start at job 1 set to 0)
cap=1000 # max number of jobs at once
end=($(wc -l gone_parmfile.txt)) # number of final job

sed -i "s/array=.*/array=1-${cap}/g" run_GONE.sh

while [ $start -le $end ]; do
	echo $start
	sed -i "s/progress=.*/progress=${start}/g" run_GONE.sh
	cuttoff=$(($start + $cap))
	if (( "$cuttoff" > "$end" )); then
		dif=$(($end - $start))
		sed -i "s/#SBATCH --array=1-${cap}/#SBATCH --array=1-${dif}/g" run_GONE.sh
	fi
	sbatch --wait run_GONE.sh
	wait

	start=$(($start + $cap))
	echo ${start}
done


