#!/bin/bash

#############################################
#              PARAMÈTRES
#############################################

# Nom de l’instance (juste le nom, pas le chemin)
INSTANCE_NAME="ins.16.v1_nc_qc"  

# Fichier de sortie
OUT_PATH="../output/multiblock_annealing_multicol.csv"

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

INSTANCE_FILE="${PATH_INSTANCE}${INSTANCE_NAME}.lp"
BLOCK_FILE="${PATH_BLOCK}${INSTANCE_NAME}.txt"
ARROW_FILE="${PATH_ARROW}${INSTANCE_NAME}_arrow_0.lp"

#############################################
#     BOUCLE DE RÉPÉTITION
#############################################

for ((i=1; i<=REPEAT; i++)); do
    
    CMD="./cpsolver $INSTANCE_FILE $BLOCK_FILE $OUT_PATH \
         $pp $bigm $es $popu $addallcols $msdel $onecol $swap \
         $param10 $seed $ARROW_FILE"

    #echo "$CMD"
    eval "$CMD"  # ← décommente pour exécuter réellement

done

