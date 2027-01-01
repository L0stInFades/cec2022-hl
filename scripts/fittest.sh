set -e
make build/hl
cp build/hl build/fit
for i in 0 5852 12345; do for d in 10 20; do (FIT_ONLY=1 bash scripts/trace.sh 12 $d $i fit 123 200000 >build/t$d-$i 2>&1)& done;done
wait
for f in build/t[12]*;do echo "$f";grep -E 'fit |fit2 |observations' "$f" |head -16;tail -1 "$f"|cut -c1-34; done
