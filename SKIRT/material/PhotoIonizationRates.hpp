/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef PHOTOIONIZATIONRATES_HPP
#define PHOTOIONIZATIONRATES_HPP

#include "Basics.hpp"

//////////////////////////////////////////////////////////////////////

/** The PhotoIonizationRates class provides rate coefficients for recombination (radiative and
    dielectronic), collisional ionization, and charge exchange for all ions of H, He, C, N, O, Ne,
    Mg, Si, S, and Fe. Sources: Case B recombination from Hui & Gnedin (1997), recombination of H
    and He to the ground state from Wood, Mathis & Ercolano (2004), radiative recombination from
    Badnell (2006), dielectronic recombination from Badnell (2006), collisional ionization from
    Voronov (1997), charge exchange from Kingdon & Ferland (1996).
    All rates in cm^3/s, temperature T in K.

    The individual per-ion rate functions and their fitting coefficients are file-local to the
    implementation translation unit; only the dispatch entry points and the small set of
    rates consumed directly by the solver / cooling code are exposed here. */
class PhotoIonizationRates final
{
public:
    // ============================================================
    //  Dispatch functions by linear ion index
    //  (same ordering as VernerCrossSections)
    // ============================================================

    /** Total recombination rate alpha_RR + alpha_DR for the recombination from ion stage m+1 -> m.
        The ion index refers to the LOWER state (the state being recombined INTO).
        For H and He, returns Case B recombination. For metals, returns RR + DR. */
    static double alphaTotal(int ion, double T);

    /** Collisional ionization rate [cm^3/s] for ion stage m -> m+1.
        The ion index refers to the state being ionized FROM. */
    static double beta(int ion, double T);

    /** Hydrogen charge exchange recombination rate [cm^3/s] for a given ion (Verner index).
        Reaction: ion + HI -> ion_lower + HII.
        The ion index refers to the HIGHER stage (the one being recombined). */
    static double xiHI(int ion, double T);

    /** Hydrogen charge exchange ionization rate [cm^3/s] for a given ion (Verner index).
        Reaction: ion + HII -> ion_higher + HI.
        The ion index refers to the LOWER stage (the one being ionized). */
    static double chiHII(int ion, double T);

    /** Helium charge exchange recombination rate [cm^3/s] for a given ion (Verner index).
        Reaction: ion + HeI -> ion_lower + HeII.
        The ion index refers to the HIGHER stage (the one being recombined). */
    static double xiHeI(int ion, double T);

    /** Helium charge exchange ionization rate [cm^3/s] for a given ion (Verner index).
        Reaction: ion + HeII -> ion_higher + HeI.
        The ion index refers to the LOWER stage (the one being ionized). */
    static double chiHeII(int ion, double T);

    // ============================================================
    //  H and He rates used directly by the solver and cooling code
    // ============================================================

    /** Case B recombination coefficient for HII [cm^3/s]. Hui & Gnedin (1997). */
    static double alphaBHII(double T);

    /** Case B recombination coefficient for HeII [cm^3/s]. Hui & Gnedin (1997). */
    static double alphaBHeII(double T);

    /** Case B recombination coefficient for HeIII [cm^3/s]. Hui & Gnedin (1997). */
    static double alphaBHeIII(double T);

    /** Coefficient for the recombination of HII to the ground state [cm^3/s]. This is equation (24)
        of Wood, Mathis & Ercolano (2004), limited to the difference between the Case A and Case B
        fits by Hui & Gnedin (1997). The limit matters for hot gas only, because the equation is
        too high above 50000 K. For the temperature of a nebula, the equation is more accurate than
        the difference between the two fits, which magnifies the error on each fit. */
    static double alpha1HII(double T);

    /** Coefficient for the recombination of HeII to the ground state [cm^3/s]. This is the fit
        used in the CMACIONIZE code, which differs from equation (25) of Wood, Mathis & Ercolano
        (2004). */
    static double alpha1HeII(double T);

    /** Case A recombination coefficient for HII [cm^3/s], i.e. for recombination to all levels.
        This is the sum of the Case B coefficient and the coefficient for the ground state, so that
        the three coefficients are consistent with each other at any temperature. The result agrees
        with the Case A fit by Hui & Gnedin (1997) within 3 % for temperatures above 3000 K. */
    static double alphaAHII(double T);

    /** Case A recombination coefficient for HeII [cm^3/s], i.e. for radiative recombination to
        all levels, calculated as described for alphaAHII(). */
    static double alphaAHeII(double T);

    /** Dielectronic recombination rate for HeII [cm^3/s]. Aldrovandi & Pequignot (1973). */
    static double alphaDRHeII(double T);

    /** HI collisional ionization rate [cm^3/s]. */
    static double betaHI(double T);

    /** HeI collisional ionization rate [cm^3/s]. */
    static double betaHeI(double T);

    /** HeII collisional ionization rate [cm^3/s]. */
    static double betaHeII(double T);

    /** HI charge exchange with HeII [cm^3/s]. */
    static double xiHIHeII(double T);

    /** HI charge exchange with HeIII [cm^3/s]. */
    static double xiHIHeIII(double T);
};

//////////////////////////////////////////////////////////////////////

#endif
