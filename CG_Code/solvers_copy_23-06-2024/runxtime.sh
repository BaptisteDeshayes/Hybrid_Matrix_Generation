#!/bin/bash

#############################################
#              PARAMÈTRES
#############################################

# Nom de l’instance (juste le nom, pas le chemin)
INSTANCE_NAME1="ins.16.v1_nc_qc"  
INSTANCE_NAME2="ins.16.v2_nc_qc"  
INSTANCE_NAME3="ins.16.v3_nc_qc"  

# Fichier de sortie
OUT_PATH="../output/multiblock_qaoa_multicol.csv"

# Nombre de répétitions
REPEAT=10

# Chemins de base
PATH_INSTANCE="../../../instances/sonet/slimsonet/"
PATH_BLOCK="../../../instances/blocks/separatesonets/"
PATH_ARROW="../../../instances/sonet/arrow_fat_mu/"


# Paramètres numériques fixes
pp=1
bigm=1
es=0
popu=0
addallcols=0
msdel=0
onecol=0
swap=0
param10=0      # l’avant-dernier 0
seed=0

#############################################
#     CONSTRUCTION AUTOMATIQUE DES CHEMINS
#############################################

INSTANCE_FILE="${PATH_INSTANCE}${INSTANCE_NAME1}.lp"
BLOCK_FILE="${PATH_BLOCK}${INSTANCE_NAME1}.txt"
ARROW_FILE="${PATH_ARROW}${INSTANCE_NAME1}_arrow_0.lp"

INSTANCE_FILE2="${PATH_INSTANCE}${INSTANCE_NAME2}.lp"
BLOCK_FILE2="${PATH_BLOCK}${INSTANCE_NAME2}.txt"
ARROW_FILE2="${PATH_ARROW}${INSTANCE_NAME2}_arrow_0.lp"

INSTANCE_FILE3="${PATH_INSTANCE}${INSTANCE_NAME3}.lp"
BLOCK_FILE3="${PATH_BLOCK}${INSTANCE_NAME3}.txt"
ARROW_FILE3="${PATH_ARROW}${INSTANCE_NAME3}_arrow_0.lp"

#############################################
#     BOUCLE DE RÉPÉTITION
#############################################

for ((i=1; i<=REPEAT; i++)); do
    
    CMD="./cpsolver $INSTANCE_FILE $BLOCK_FILE $OUT_PATH \
         $pp $bigm $es $popu $addallcols $msdel $onecol $swap \
         $param10 $seed $ARROW_FILE"
         
        
	CMD2="./cpsolver $INSTANCE_FILE2 $BLOCK_FILE2 $OUT_PATH \
         $pp $bigm $es $popu $addallcols $msdel $onecol $swap \
         $param10 $seed $ARROW_FILE2"
         
         CMD3="./cpsolver $INSTANCE_FILE3 $BLOCK_FILE3 $OUT_PATH \
         $pp $bigm $es $popu $addallcols $msdel $onecol $swap \
         $param10 $seed $ARROW_FILE3"

    #echo "$CMD"
    eval "$CMD"  # ← décommente pour exécuter réellement
    #eval "$CMD2"
    #eval "$CMD3"

done

