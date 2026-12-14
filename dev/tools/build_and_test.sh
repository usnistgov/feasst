#!/bin/bash
export OMP_NUM_THREADS=4
feasst_dir=`pwd`
mkdir -p build
cd build
python3 -m venv feasst_test_env
source feasst_test_env/bin/activate
python3 -m pip install --upgrade pip
pip install numpy jupyter matplotlib pandas scipy wheel biopandas
echo "" > summary_build.log
CMAKE_BUILD_PARALLEL_LEVEL=12 CMAKE_ARGS="-DUSE_PYBIND11=ON" pip install .. >> summary_build.log 2>&1 || echo "FAILED pip install" >> summary_build.log
#module load mpi/openmpi-x86_64 # sudo dnf install openmpi-devel
cmake -DUSE_PIP=OFF -DUSE_GTEST=ON -DUSE_HEADER_CHECK=ON -DUSE_PYBIND11=OFF .. >> summary_build.log 2>&1 || echo "FAILED cmake" >> summary_build.log #-DUSE_SWIG=ON
#make feasst -j12
make install -j12 >> summary_build.log 2>&1 || echo "FAILED make install" >> summary_build.log
#pip install ../
#cp _core*so feasst_test_env/lib/python*/site-packages/feasst/
echo "" > summary_long.log
echo "" > summary.log

echo "********** build **********" >> summary.log
grep -E "error:|FAILED" summary_build.log >> summary.log

python3 ../dev/tools/unittest_parallel.py --build . --prefix "valgrind --error-exitcode=1" --gtest_filter=-*LONG*:*NOVALGRIND* > summary_valgrind.log 2>&1
cat summary_valgrind.log >> summary_long.log
echo "********** valgrind **********" >> summary.log
grep "ERROR SUMMARY: [1-9]" summary_valgrind.log >> summary.log
grep FAIL summary_valgrind.log >> summary.log
grep Throw summary_valgrind.log >> summary.log
tail -1 summary_valgrind.log >> summary.log

~/software/gtest-parallel/gtest-parallel bin/unittest --gtest_color=no -d tmp >> summary_long_allt.log 2>&1
cat summary_long_allt.log >> summary_long.log
echo "********** all gtest **********" >> summary.log
grep FAIL summary_long_allt.log >> summary.log
grep Throw summary_long_allt.log >> summary.log

echo "********** python doctest **********" >> summary.log
pushd ../src/feasst
  for f in *.py; do
    python -m doctest "$f" >> ../../build/summary_doctest.log 2>&1 || echo "FAILED doctest $f" >> ../../build/summary.log
  done
popd

#python ../py/test.py >> summary_long.log 2>&1
#echo "********** pytest **********" >> summary.log
#tail -1 summary_long.log >> summary.log

echo "********** pytutorial **********" >> summary.log
python ../dev/tools/run_tutorials.py --feasst_install $feasst_dir >> summary_long.log 2>&1
for fl in `find ../ -name 'tutorial_failures.txt'`; do
  cat $fl >> summary.log
done

echo "********** pybind11 **********" >> summary.log
python ../tutorial/test.py >> summary_pyb.log 2>&1
python ../tutorial/block_average.py >> summary_pyb.log 2>&1
for flag in "Error" "error" "Assert"; do
  grep $flag summary_pyb.log >> summary.log
done

echo "********** cpplib **********" >> summary.log
#export LD_LIBRARY_PATH="$PWD:$LD_LIBRARY_PATH"
pushd ../tutorial/
  mkdir build; cd $_
  cmake .. >> log.txt 2>&1
  make >> log.txt 2>&1
  ./tutorial >> log.txt 2>&1
popd
for flag in "Error" "error" "Assert"; do
  grep $flag ../tutorial/build/log.txt >> summary.log
done

echo "********** example **********" >> summary.log
pushd ../tutorial/
  bash example.sh >> log.txt 2>&1
  bash "restart.sh" >> log.txt 2>&1
  python "test.py" >> log.txt 2>&1
popd
for flag in "Error" "error" "Assert"; do
  grep $flag ../tutorial/log.txt >> summary.log
done

echo "********** feasst-menu **********" >> summary.log
python ../src/feasst/menu.py --test 1 >> menu-log.txt 2>&1
for flag in "FAIL"; do
  grep $flag menu-log.txt >> summary.log
done

#tail -1 tutorial_failures.txt >> summary.log
#echo "********** launch py **********" >> summary.log
#python ../dev/tools/lnch_tutorials.py >> summary_long_long.log 2>&1
#tail -1 launch_failures.txt >> summary.log

