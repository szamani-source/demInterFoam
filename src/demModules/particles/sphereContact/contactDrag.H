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
    beta_I = beta/(1 + beta dt_s/m). With the implicit added mass the drag
    rate is beta/(m + m_a); the contact and liquid-phase forces of the
    sub-steps are scaled by m/(m + m_a) as well (contactDragAddedMass, default
    true), so every force sees the same inertia and the overdamped balance
    U = Ut + F_contact/beta does not depend on m_a. Without that scaling
    (v0.5.1) a sub-step force was balanced by a drag (m + m_a)/m too weak:
    a point particle settling onto a wall under lubrication was 18%
    (1 + rho_f/(2 rho_p)) too slow. The sub-step is limited to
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
        //- Inertia ratio m/(m + m_a) applied to the sub-step (contact and
        //  liquid-phase) forces, so that they accelerate the particle with
        //  its added mass like the drag does (1: v0.5.1 behaviour)
        scalar fm = 1;
    };

    typedef HashTable<entry, labelPair, labelPair::hasher> tableType;

    //- Per-parcel drag coefficient and post-kick velocity (this processor)
    tableType& table();
}
}

#endif
