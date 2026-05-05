#!/bin/bash

for folder in mpcSolver/*/;
do
    cd $folder
    ./Allclean.sh
    ./Allrun.sh
    cd ../..
done
