#!/bin/bash
# run a command inside the OpenFOAM v2606 container, in ~/cases
sudo docker run --rm -u $(id -u):$(id -g) -v $HOME/cases:/cases -w /cases opencfd/openfoam-run:2606 bash -lc "$*"
