# Script to perform speedup test
# Usage: sh ./speedup.sh "1 2 4 8" [N]
#        N: number of grid points in each direction (default 64, i.e. 64^3 points)
if [ $# -lt 1 ]
then
   echo "Usage: Specify list of processors and optionally the grid size"
   echo "       sh ./speedup.sh \"1 2 3 4\" [N]"
   exit 1
fi

procs=$1
n=${2:-64}

rm -f *.plt *.h5 times.txt
for p in $procs
do
   echo "Running with $p processors on a ${n}^3 grid"
   # solution files are not written (-itsave) so that the timing measures the solver only
   mpirun -np $p ../src/exe -da_grid_x $n -da_grid_y $n -da_grid_z $n -itsave 100000000 -log_view > log_$p.txt || echo "mpirun failed"
   t=`grep "Iter runtime min" log_$p.txt | awk '{print $5}'`
   echo "$p  $t" >> times.txt
   rm -rf *.plt *.h5
done
