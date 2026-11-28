#!/bin/bash
cd "$(dirname "$0")" || exit 1
find . -name "*.csv" -exec rm {} \;
# RNA
python ../src/gsp/compute.py -t RNA/R1107_D_1292119758_model-annotate_P1human.pdb -m RNA/models
# protein
python ../src/gsp/compute.py -t protein/T1104-D1.pdb -m protein/models -d 2.0
# RNP
python ../src/gsp/compute.py -t RNAP/7yr6.pdb -m RNAP/models
