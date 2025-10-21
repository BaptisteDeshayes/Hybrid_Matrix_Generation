#!/bin/bash

INSTANCES=../../../instances/sonet/slimsonet/*
BLOCKS=../../../instances/blocks/separatesonets/*
out_path=../../../instances/output/
path_arrowinst=../../../instances/sonet/arrow_fat_mu/

pp='1'
bigm='1'
es='0'
popu='0'
addallcols='0'
msdel='0'
onecol='1'
swap='0'
seed='0'


for inst in $INSTANCES; do
	NEW_INST=$(echo ${inst} | rev | cut -d'/' -f-1 | rev )	
	NEW_INST=${NEW_INST%.*}
	#echo $NEW_INST
	for block in $BLOCKS; do
		NEW_BLOCK=$(echo ${block} | rev | cut -d'/' -f-1 | rev )
		NEW_BLOCK=${NEW_BLOCK%.*}
		#echo $NEW_BLOCK
		if [[ $NEW_INST == "${NEW_BLOCK}"* ]]; then
			for k in 1 2 3 4 5 6 7 8 9 10; do
				string="./cpsolver $inst $block $out_path${NEW_INST}_${k}_${seed}_${es}_${msdel}.csv $pp $bigm $es $popu $addallcols $msdel $onecol $swap $k $seed $path_arrowinst${NEW_INST}_arrow_${k}_0.lp"
				echo $string
			done
		fi	
	done
done
