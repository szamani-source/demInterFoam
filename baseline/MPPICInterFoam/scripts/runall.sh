#!/bin/bash
ls -d /cases/runs/* | xargs -P4 -I{} bash -c '{}/Allrun.sh'
