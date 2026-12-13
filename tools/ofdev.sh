#!/bin/bash
# Run a command in the v2606 dev container (prebuilt libs + host source headers)
sudo docker run --rm --network host -v /root/OpenFOAM/OpenFOAM-v2606:/src:ro -v /root/dem:/dem -w /dem ofdev:2606 bash -c '
P=/usr/lib/openfoam/openfoam2606
mkdir -p $P/platforms/tools && ln -sfn /src/platforms/tools/linux64Gcc $P/platforms/tools/linux64Gcc
for d in src wmake applications; do [ -e $P/$d ] || ln -s /src/$d $P/$d; done
source $P/etc/bashrc >/dev/null 2>&1
export FOAM_USER_APPBIN=/dem/userbin FOAM_USER_LIBBIN=/dem/userbin/lib PATH=/dem/userbin:$PATH LD_LIBRARY_PATH=/dem/userbin/lib:$LD_LIBRARY_PATH
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
'"$*"
