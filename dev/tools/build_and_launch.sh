#!/bin/bash
# Build, submit every tutorial to the queue (slurm), wait for all jobs and report. On the HPC head node:
#
#   c=COMMIT
#   git clone REPOSITORY ~/nightly/$c
#   cd ~/nightly/$c && git checkout $c
#   nohup bash dev/tools/build_and_launch.sh > launch.log 2>&1 &
#
# Use a new directory for each commit. Do not remove or update it while its jobs are in the queue,
# because they continue to write there and their results would be lost or mixed with those of another commit.
# When finished, the last line of build/summary_long.log is "N results, M failures".

mkdir -p build
cd build

python3 -m venv feasst_test_env
source feasst_test_env/bin/activate
python3 -m pip install --upgrade pip
pip install numpy jupyter matplotlib pandas scipy biopandas pdb2pqr
CMAKE_BUILD_PARALLEL_LEVEL=4 pip install ..
cmake -DUSE_PIP=OFF .. # just to generate plugins.txt for lnch_tutorials.py

echo "" > summary.log
echo "" > summary_long.log

#tail -1 tutorial_failures.txt >> summary.log
echo "********** launch py **********" >> summary.log
python ../dev/tools/lnch_tutorials.py >> summary_long.log 2>&1
grep "Error" summary_long.log >> summary.log
grep "Throw" summary_long.log >> summary.log
grep "FAILED" summary_long.log >> summary.log
grep "Segmentation" summary_long.log >> summary.log
cat launch_failures.txt >> summary.log

