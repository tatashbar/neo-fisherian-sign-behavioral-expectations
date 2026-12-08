# The runs of r17a.py with depth 14 on the eight theta strips, as they were first run.
# Run from anywhere: the script moves to code/ and writes the logs and left-over boxes to code/r19/.
cd "$(dirname "$0")/.." || exit 1
mkdir -p r19
export NOM=1 LEFTDIR=r19
run(){ timeout 5000 python3 r17a.py $1 $2 $3 50 14 > r19/c_$1.log 2>/dev/null; }
run 0.03 0.0775 24 & run 0.0775 0.125 24 & run 0.125 0.2125 18 & run 0.2125 0.3 18 &
run 0.3 0.375 13 & run 0.375 0.45 13 & run 0.45 0.525 13 & run 0.525 0.61 14 &
wait
