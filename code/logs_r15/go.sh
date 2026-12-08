# The runs of r15a.py (an earlier form of the box check of Proposition 46, strips 1 and 2) and of r15c.py (the further check on rho-boxes), as they were first run.
# Run from anywhere: the script moves to code/ and writes the logs to code/final/.
cd "$(dirname "$0")/.." || exit 1
mkdir -p final
( timeout 7000 python3 r15a.py 0.03 0.0775 24 50 12 > final/a1.log 2>&1; timeout 7000 python3 r15c.py 0.3 0.375 13 50 9 > final/c3.log 2>&1 ) &
( timeout 7000 python3 r15a.py 0.0775 0.125 24 50 12 > final/a2.log 2>&1; timeout 7000 python3 r15c.py 0.375 0.45 13 50 9 > final/c4.log 2>&1 ) &
( timeout 7000 python3 r15c.py 0.125 0.2125 18 50 9 > final/c1.log 2>&1; timeout 7000 python3 r15c.py 0.45 0.525 13 50 9 > final/c5.log 2>&1 ) &
( timeout 7000 python3 r15c.py 0.2125 0.3 18 50 9 > final/c2.log 2>&1; timeout 7000 python3 r15c.py 0.525 0.6 13 50 9 > final/c6.log 2>&1 ) &
wait
