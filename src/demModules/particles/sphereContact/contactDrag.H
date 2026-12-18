/*---------------------------------------------------------------------------*\
    demInterFoam - drag inside the DEM sub-steps (milestone M2)

    For point particles with the implicit drag, the coupling applies the
    whole step's drag in one kick before the DEM sub-cycles, so contact and
    surface forces then act on an undamped particle: a 3 um particle in
    water (response time ~1 us) is accelerated ballistically for the whole
    fluid step instead of moving at its drag-limited speed F/beta.
    With contactDrag on (resolvedCouplingProperties), the coupling stores
    each parcel's drag coefficient beta and its velocity after the kick
    (the drag-limited velocity) here, and sphereContact adds the implicit
    drag -beta/(1 + beta dt_s/m) (U - U_kick) to the parcel in every
    sub-step. Without contact forces U stays at U_kick, so the step is
    unchanged; with them the extra velocity relaxes at the drag rate.
\*---------------------------------------------------------------------------*/

#ifndef contactDrag_H
#define contactDrag_H

#include "HashTable.H"
#include "labelPair.H"
#include "vector.H"

namespace Foam
{
namespace contactDrag
{
    struct entry
    {
        scalar beta;
        vector U;
    };

    typedef HashTable<entry, labelPair, labelPair::hasher> tableType;

    //- Per-parcel drag coefficient and post-kick velocity (this processor)
    tableType& table();
}
}

#endif
