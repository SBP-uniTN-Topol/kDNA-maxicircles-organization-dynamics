#!/bin/bash

echo 
echo "+---------------------------------+"
echo "| production.chain.job.sh         |"
echo "+---------------------------------+"
# Set maximum number of restarts
NRESTARTS=25

# Get jobid of the first job and set restart variable to 0
# https://mcsr.olemiss.edu/docs/using-pbs-variables/
jobid=$(qsub -v RESTART=0 ./production.job.pbs | awk '{n=split($0,a,".");print(a[1])}')
echo "launched job $jobid"

# Lunch the remaining jobs specifying that they have to wait for the previous one to end before running
for ((i=1;i<=${NRESTARTS};i++))
do
  jobidold=$jobid
  jobid=$(qsub -W depend=afterok:${jobidold} -v RESTART=1 ./production.job.pbs | awk '{n=split($0,a,".");print(a[1])}')
  echo "$i Launched job $jobid -depending on $jobidold"
done

echo 
echo "+---------------------------------+"
echo "| Current status of your jobs     |"
echo "+---------------------------------+"
qstat -u $(whoami)

# Show current status of common_cpuQ in a nice way
echo
echo "+---------------------------------+"
echo "| Current status of common_cpuQ    |"
echo "+---------------------------------+"
qstat | grep -e 'Elap' -e 'Time' -e 'common_cpuQ' -e '---'