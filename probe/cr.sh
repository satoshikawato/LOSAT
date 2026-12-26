#!/bin/bash
# cr.sh LOSAT: the lines with a CR in -help of every program, in one USAGE error, and all lines
total=0
for p in blastn blastp blastx tblastn tblastx psiblast deltablast rpsblast rpstblastn makeblastdb rpsbproc blastdbcmd dustmasker segmasker windowmasker convert2blastmask makembindex makeprofiledb blastdb_aliastool blastdbcheck cleanup-blastdb-volumes.py blast_formatter; do
  "$1" $p -help > help.txt 2>&1
  n=$(grep -c $'\r' help.txt); total=$((total + n)); echo "CR $p -help: $n of $(wc -l < help.txt)"
done
"$1" blastp -nosuch > usage.txt 2>&1
n=$(grep -c $'\r' usage.txt); total=$((total + n)); echo "CR blastp -nosuch: $n of $(wc -l < usage.txt)"
echo "CR total: $total"
