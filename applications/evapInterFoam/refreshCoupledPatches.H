// Re-evaluate the coupled (processor, processorCyclic, cyclic) patches of
// every volume field read at start-up.
//
// A coupled patch value is the neighbour cell value, and it is only refreshed
// when the field is evaluated. Until then the solver uses whatever was read
// from disk. decomposePar writes the owner-side cell values on
// processorCyclic patches (a periodic plane split between processors), not
// the neighbour values it writes on ordinary processor patches, so on the
// first time step grad(p_rgh), grad(U), ... were wrong in the cells next to
// a split periodic plane (serial vs parallel: 6% of grad p_rgh, 7e-3 m/s in
// U after one step). Fields derived from them in createFields (rho, p) are
// refreshed too.
{
    auto refresh = [&](auto* typeTag)
    {
        using FieldType = std::remove_pointer_t<decltype(typeTag)>;
        for (const word& name : mesh.sortedNames<FieldType>())
        {
            FieldType& fld = mesh.lookupObjectRef<FieldType>(name);
            fld.boundaryFieldRef().template evaluateCoupled<void>();
        }
    };
    refresh(static_cast<volScalarField*>(nullptr));
    refresh(static_cast<volVectorField*>(nullptr));
    refresh(static_cast<volSymmTensorField*>(nullptr));
    refresh(static_cast<volTensorField*>(nullptr));
}
