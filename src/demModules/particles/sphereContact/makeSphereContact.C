#include "basicKinematicCollidingCloud.H"
#include "SphereContact.H"

makeCollisionModelType(SphereContact, basicKinematicCollidingCloud);

#include "contactDrag.H"

Foam::contactDrag::tableType& Foam::contactDrag::table()
{
    static tableType t;
    return t;
}
