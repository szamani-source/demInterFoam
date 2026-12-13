#!/bin/bash
# usage: mkcase.sh name VEL COUPLED NX NZ ENDTIME DTMAX RHOP
set -e
d=~/cases/runs/$1; rm -rf $d; mkdir -p ~/cases/runs; cp -r ~/cases/template $d
sed -i "s/VEL/$2/; s/COUPLED/$3/; s/RHOP/$8/" $d/constant/kinematicCloudProperties
sed -i "s/NX NX NZ/$4 $4 $5/" $d/system/blockMeshDict
sed -i "s/ENDTIME/$6/; s/DTMAX/$7/" $d/system/controlDict
