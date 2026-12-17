# Body-fitted reference: sphere falling into water

Axisymmetric (5-degree wedge) interFoam case with a sixDoF moving mesh, used as the
reference for the resolved/unresolved demInterFoam fall tests (5 mm glass sphere,
0.3 m/s at 3.5 mm above the surface, 14.5k cells, 0.02 mm first cell at the sphere).

    python3 makeCase.py <caseDir> <contactAngleDeg>
    cd <caseDir> && ./Allrun
    python3 parseLog.py <caseDir>/log.interFoam     # speed vs depth

The sphere mass is the wedge share (5/360) of the full sphere.
