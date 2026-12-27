/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef MEANPINTEBENCHMARKDUSTMIX_HPP
#define MEANPINTEBENCHMARKDUSTMIX_HPP

#include "SingleGrainDustMix.hpp"

////////////////////////////////////////////////////////////////////

/** The MeanPinteBenchmarkDustMix class represents a population of identical dust grains used for
    the benchmark described by Pinte et al. 2009, A&A, 498, 967P. The grains are homogeneous
    spheres of astronomical silicate with a radius of 1 micron and a density of 3.5
    \f$\mathrm{g}\,\mathrm{cm}^{-3}\f$. The optical properties, including the scattering asymmetry
    parameter and the Mueller matrix coefficients, are available for wavelengths from 0.1 to 3000
    micron.

    The authors of the benchmark published the opacities at 100 wavelengths, and the Mueller matrix
    only at a wavelength of 1 micron. This data used to be available from the web site
    http://ipag.osug.fr/~pintec/benchmark/index.shtml. The properties used by this class have been
    calculated for a much finer wavelength grid through Mie theory, using a refractive index for
    astronomical silicate that has been adjusted to reproduce the published opacities. At 1 micron,
    the resulting Mueller matrix is virtually identical to the published one.

    The opacities vary rapidly with wavelength near the silicate features around 10 and 18 micron.
    A simulation with dust emission thus needs a sufficiently fine wavelength grid to reproduce the
    spectrum in this range. */
class MeanPinteBenchmarkDustMix : public SingleGrainDustMix
{
    /** The enumeration type indicating the scattering mode. */
    ENUM_DEF(ScatteringType, HenyeyGreenstein, MaterialPhaseFunction, SphericalPolarization)
        ENUM_VAL(ScatteringType, HenyeyGreenstein, "use the Henyey-Greenstein phase function (unpolarized)")
        ENUM_VAL(ScatteringType, MaterialPhaseFunction,
                 "use the phase function derived from actual material properties (unpolarized)")
        ENUM_VAL(ScatteringType, SphericalPolarization, "support polarization through scattering by spherical grains")
    ENUM_END()

    ITEM_CONCRETE(MeanPinteBenchmarkDustMix, SingleGrainDustMix,
                  "a Pinte 2D benchmark dust mix (mean properties, optionally with polarization)")
        ATTRIBUTE_TYPE_DISPLAYED_IF(MeanPinteBenchmarkDustMix, "Level2")

        PROPERTY_ENUM(scatteringType, ScatteringType, "the type of scattering to be implemented")
        ATTRIBUTE_DEFAULT_VALUE(scatteringType, "HenyeyGreenstein")

    ITEM_END()

    //======================== Capabilities =======================

public:
    /** This function returns the scattering mode supported by this material mix as configured by
        the user through the scatteringType property. */
    ScatteringMode scatteringMode() const override;

    /** This function returns a flag indicating whether the material mix supports polarization
        during scattering events or not. For this dust mix, the function returns true if the user
        configured the SphericalPolarization scattering type, and false otherwise. */
    bool hasPolarizedScattering() const override;

    //======================== Other Functions =======================

protected:
    /** This function returns the name of the stored table resource tabulating the basic optical
        properties for this dust mix. */
    string resourceNameForOpticalProps() const override;

    /** This function returns the name of the stored table resource tabulating the Mueller matrix
        elements for this dust mix. */
    string resourceNameForMuellerMatrix() const override;
};

////////////////////////////////////////////////////////////////////

#endif
