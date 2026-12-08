#!/bin/bash
for age in `seq 10 5 120`
do
 j=$age
 if [ $age -lt 100 ]; then
   j=0$age
 fi
 file=temp"$j".dat
 T1=`head -n 1 $file | awk '{print $1}'`
 T2=`head -n 2 $file | tail -n 1 | awk '{print $1}'`
 Q=`echo $T1 $T2 | awk '{print 2.5*($2-$1)}'`
 echo $j $Q
done
