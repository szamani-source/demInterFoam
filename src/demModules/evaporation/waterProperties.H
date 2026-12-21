#ifndef demModules_waterProperties_H
#define demModules_waterProperties_H

// Saturation pressure, latent heat and vapour diffusivity used by the
// interface mass-transfer model of evapInterFoam.

namespace evapModels
{

//- IAPWS-IF97 region-4 saturation pressure of water [Pa], T in K
inline Foam::scalar pSatIAPWS(Foam::scalar T)
{
    using namespace Foam;
    static const scalar n[10] =
    {
        0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2,
        0.12020824702470e5, -0.32325550322333e7,  0.14915108613530e2,
       -0.48232657361591e4,  0.40511340542057e6, -0.23855557567849,
        0.65017534844798e3
    };
    T = Foam::min(Foam::max(T, 273.15), 647.0);
    const scalar th = T + n[8]/(T - n[9]);
    const scalar A = th*th + n[0]*th + n[1];
    const scalar B = n[2]*th*th + n[3]*th + n[4];
    const scalar C = n[5]*th*th + n[6]*th + n[7];
    const scalar x = 2*C/(-B + Foam::sqrt(B*B - 4*A*C));
    return 1e6*Foam::pow4(x);
}

} // End namespace evapModels


// Model coefficients, read from constant/evaporationProperties
struct evapCoeffs
{
    Foam::word pSatModel;     // IAPWS | Antoine | constant
    Foam::scalar AntA, AntB, AntC;  // log10(p/Pa) = A - B/(C + T)
    Foam::scalar pSatConst;
    Foam::word latentModel;   // Watson | constant
    Foam::scalar L0;          // constant latent heat [J/kg]
    Foam::scalar Wv, Wg;      // molar masses vapour, inert gas [kg/kmol]
    Foam::scalar D0, TD0, nD, pD0;  // D = D0 (T/TD0)^nD (pD0/p)

    Foam::scalar pSat(Foam::scalar T) const
    {
        if (pSatModel == "IAPWS") return evapModels::pSatIAPWS(T);
        if (pSatModel == "Antoine") return Foam::pow(10.0, AntA - AntB/(AntC + T));
        return pSatConst;
    }

    //- Saturated vapour mass fraction at the interface; aw: water activity
    //  of the liquid (solute module; 1 = pure liquid)
    Foam::scalar Ysat(Foam::scalar T, Foam::scalar p, Foam::scalar aw = 1) const
    {
        const Foam::scalar X = Foam::min(aw*pSat(T)/p, 0.999);
        return X*Wv/(X*Wv + (1 - X)*Wg);
    }

    Foam::scalar L(Foam::scalar T) const
    {
        if (latentModel == "Watson")
        {
            // Water: 2.257 MJ/kg at 373.15 K, Tc 647.1 K, exponent 0.38
            return 2.257e6*Foam::pow(Foam::max(647.1 - T, 0.0)/(647.1 - 373.15), 0.38);
        }
        return L0;
    }

    Foam::scalar D(Foam::scalar T, Foam::scalar p) const
    {
        return D0*Foam::pow(T/TD0, nD)*(pD0/p);
    }
};

#endif
