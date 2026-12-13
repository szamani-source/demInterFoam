#!/bin/bash
cd "${0%/*}" || exit 1
rm -rf 0 && cp -r 0.orig 0
blockMesh > log.blockMesh 2>&1
setFields > log.setFields 2>&1
MPPICInterFoam > log.MPPICInterFoam 2>&1
