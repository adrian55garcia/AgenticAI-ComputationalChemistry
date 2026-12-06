#!/bin/bash
# Writes one MD input per string node (1.in ... N.in, each with a random seed)
# and the groupfile. Replica i starts from the final (sorted) structure
# of the 7-CV DFTB3/MM run whose CVs are closest to the position of node i
N=36
top=ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop

rm -f group_file
for i in $(seq 1 $N); do
    sed "s/XXXXX/$RANDOM/" template > $i.in
    echo "-O -i $i.in -o $i.out -p $top -c initial_structures/node$i.rst7 -r $i.rst -x $i.nc -inf $i.mdinfo" >> group_file
done
echo "N replicas = $N"
