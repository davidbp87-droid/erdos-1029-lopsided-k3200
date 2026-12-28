#!/bin/sh
# Regenerate results.csv (4 parallel chunks, nice -n 10) and verify.
set -e
cd "$(dirname "$0")"
nice -n 10 python3 table.py 3 800 part1.csv &
nice -n 10 python3 table.py 801 1600 part2.csv &
nice -n 10 python3 table.py 1601 2400 part3.csv &
nice -n 10 python3 table.py 2401 3200 part4.csv &
wait
head -1 part1.csv > results_regen.csv
for f in part1.csv part2.csv part3.csv part4.csv; do
  tail -n +2 "$f" >> results_regen.csv
done
diff results.csv results_regen.csv
echo "regenerated table identical"
nice -n 10 python3 verify.py
