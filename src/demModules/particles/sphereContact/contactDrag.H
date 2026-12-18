/*---------------------------------------------------------------------------*\
    demInterFoam - drag inside the DEM sub-steps (milestone M2)

    For point particles with the implicit drag, the coupling normally applies
    the whole step's drag and other fluid forces in one kick before the DEM
    sub-cycles, so contact and surface forces then act on an undamped
    particle: a 3 um particle in water (response time ~1 us) is accelerated
    ballistically for the whole fluid step instead of moving at its
    drag-limited speed. With contactDrag on (resolvedCouplingProperties) the
    kick is skipped for these parcels; the coupling stores the drag rate
    beta m/(m + m_a) and the drag-limited velocity Ut = u + F_other/beta here,
    and sphereContact applies -beta_I (U - Ut) in every sub-step, with
    beta_I = beta/(1 + beta dt_s/m). The sub-step is limited to
    beta dt_s/m <= dragDampingCourant (default 0.1) whenever the table is
    not empty, also without contacts.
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
