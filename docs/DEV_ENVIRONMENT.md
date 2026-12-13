# Dev environment (cloud container)
1. `sudo dockerd &`; `docker pull opencfd/openfoam-run:2606` (official runtime, Ubuntu 26.04, no compiler).
2. Derive `ofdev:2606`: run that image with `--network host`, remove the openfoam apt list, install the proxy CA,
   `apt-get install g++ make flex libopenmpi-dev libfftw3-dev zlib1g-dev`, then `docker commit` as `ofdev:2606`.
3. Headers: v2606 source tarball (sourceforge) unpacked at /root/OpenFOAM/OpenFOAM-v2606, with `wmakeLnIncludeAll`
   done and wmake tools (wmkdepend) built. `ofdev.sh` mounts it at /src and links src, wmake and tools into the image.
4. Build: `ofdev.sh 'cd /dem/demInterFoam && wmake'`. The binary goes to /dem/userbin.
