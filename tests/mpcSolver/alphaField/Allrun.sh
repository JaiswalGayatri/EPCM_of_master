#!/bin/bash

echo 'Running test in: ' ${PWD##*/}

blockMesh > log.mpcSolver

mpcSolver > log.mpcSolver

python runTest.py 
