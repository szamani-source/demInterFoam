// Dissolved solids (solute) module (libdemModules soluteModel): switched on
// by constant/soluteProperties; absent = off
autoPtr<soluteModel> solutePtr;
{
    IOobject soluteIO
    (
        "soluteProperties", runTime.constant(), mesh,
        IOobject::MUST_READ, IOobject::NO_WRITE
    );
    if (soluteIO.typeHeaderOk<IOdictionary>(true))
    {
        solutePtr.reset(new soluteModel(mesh, alpha1, rho1.value()));
        if (suspPtr && suspPtr->crustActive())
        {
            // Precipitate joins the continuum crust seen by the fluid
            suspPtr->setExtraSolids(solutePtr->sSolute());
            Info<< "solute: precipitate added to the suspension crust"
                << endl;
        }
        else
        {
            Info<< "solute: no suspension crust (constant/"
                << "suspensionProperties crust true): the precipitate is "
                << "tracked but does not act on the fluid" << endl;
        }
    }
}
