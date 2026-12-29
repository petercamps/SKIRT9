/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef PHOTONPACKETOPTIONS_HPP
#define PHOTONPACKETOPTIONS_HPP

#include "SimulationItem.hpp"

////////////////////////////////////////////////////////////////////

/** The PhotonPacketOptions class simply offers a number of configuration options related to the
    Monte Carlo photon packet life cycle. These options are relevant as soon as there is a medium
    in the configuration.

    Several variations of the photon life cycle implementation can be configured:

    - With or without explicit absorption. Explicit absorption allows absorption cross sections to
    be negative, which can be the case for materials that exhibit stimulated emission. Note that
    scattering cross sections never can be negative. The default behavior is not to use explicit
    absorption, because the effects of this recent technique have not yet been well studied.

    - With or without forced scattering. Forced scattering tends to reduce noise for simulations
    with low to limited optical depths, such as for most dust models on galaxy-wide scales.
    Therefore, forced scattering is the default behavior except when resonant line scattering is
    included, because the extra peel-offs for the many resonant scattering events tend to slow down
    the simulation. Furthermore, the implementation without forced scattering currently does \em
    not support storing the radiation field, which means it cannot be used when the simulation
    includes secondary emission or dynamic state iteration.

    The remaining three options serve to further configure the detailed behavior of the forced
    scattering photon cycle. The first two options determine when the photon life cycle will be
    terminated, i.e. after the weight of a photon packet has decreased to some insignificant
    fraction of its original weight (luminosity) through interaction with the medium, with a given
    minimum number of scattering events if so desired.

    Terminating a photon packet discards its remaining contribution. As a result, very faint light
    is systematically underestimated, for example after penetrating a region of high optical depth.
    Launching more photon packets does not help, and the recorded statistics may not reveal the
    problem. To avoid this, the weight reduction factor should be at least ten times larger than
    the factor by which the faintest light of interest is fainter than the original luminosity.

    The last option configures the path length stretching mechanism. When determining the next
    interaction location of a photon packet with the medium, this technique samples in part from a
    distribution representing unphysically long path segments, correcting this deviation through a
    bias factor on the photon packet's weight. This allows a photon packet to more easily skip
    through high optical depth regions. The value configured for this option determines the
    fraction of path lengths sampled from the unphysical distribution. A value of zero disables the
    mechanism altogether.

    In each scattering event, the weight of a photon packet changes by at most a factor of
    \f$a/(1-\xi)\f$, where \f$a\f$ is the albedo of the medium and \f$\xi\f$ is the path length
    bias. If the bias is larger than \f$1-a\f$, the weight of some photon packets may grow. At high
    optical depth, much of the light is then carried by rare photon packets with a very large
    weight, so that the result is usually too low, and improves only slowly with the number of
    photon packets. The default value of 0.5 is appropriate for an albedo up to about 0.6. For a
    higher albedo, use a value of at most \f$1-a\f$, or about half of that at high optical depth.

    The path length stretching mechanism is automatically disabled during setup in the following
    cases:

    - A scattering event can change the wavelength of the photon packet, as for Compton scattering
    or fluorescence. The mechanism is ineffective in this case. This limitation does not apply to
    the wavelength shifts caused by bulk motions in the medium.

    - Explicit absorption is enabled. Combining both techniques is ineffective as well. However,
    for media with both a high albedo and a high optical depth, explicit absorption by itself is
    more effective than path length stretching.

    - Forced scattering is disabled. The mechanism is \em not implemented for this photon cycle.

    Without path length stretching or explicit absorption, a simulation lacks the potential
    optimization brought by these techniques. In particular, penetrating regions of high optical
    depth may require many scattering events with correspondingly longer running times. */
class PhotonPacketOptions : public SimulationItem
{
    ITEM_CONCRETE(PhotonPacketOptions, SimulationItem, "a set of options related to the photon packet lifecycle")

        PROPERTY_BOOL(explicitAbsorption, "use explicit absorption to allow negative absorption (stimulated emission)")
        ATTRIBUTE_DEFAULT_VALUE(explicitAbsorption, "false")
        ATTRIBUTE_DISPLAYED_IF(explicitAbsorption, "Level3")

        PROPERTY_BOOL(forceScattering, "use forced scattering to reduce noise")
        ATTRIBUTE_DEFAULT_VALUE(forceScattering, "Resonance:false;true")
        ATTRIBUTE_RELEVANT_IF(forceScattering, "!(Emission|IteratePrimary)")
        ATTRIBUTE_DISPLAYED_IF(forceScattering, "Level3")
        ATTRIBUTE_INSERT(forceScattering, "Emission|IteratePrimary|forceScattering:ForceScattering")

        PROPERTY_DOUBLE(minWeightReduction, "the minimum weight reduction factor before terminating a packet")
        ATTRIBUTE_MIN_VALUE(minWeightReduction, "[1e3")
        ATTRIBUTE_DEFAULT_VALUE(minWeightReduction, "1e4")
        ATTRIBUTE_RELEVANT_IF(minWeightReduction, "ForceScattering")
        ATTRIBUTE_DISPLAYED_IF(minWeightReduction, "Level3")

        PROPERTY_INT(minScattEvents, "the minimum number of forced scattering events before terminating a packet")
        ATTRIBUTE_MIN_VALUE(minScattEvents, "0")
        ATTRIBUTE_MAX_VALUE(minScattEvents, "1000")
        ATTRIBUTE_DEFAULT_VALUE(minScattEvents, "0")
        ATTRIBUTE_RELEVANT_IF(minScattEvents, "ForceScattering")
        ATTRIBUTE_DISPLAYED_IF(minScattEvents, "Level3")

        PROPERTY_DOUBLE(pathLengthBias, "the fraction of path lengths sampled from a stretched distribution")
        ATTRIBUTE_MIN_VALUE(pathLengthBias, "[0")
        ATTRIBUTE_MAX_VALUE(pathLengthBias, "1]")
        ATTRIBUTE_DEFAULT_VALUE(pathLengthBias, "(ForceScattering)&(!Resonance):0.5;0")
        ATTRIBUTE_RELEVANT_IF(pathLengthBias, "(ForceScattering)&(!Resonance)")
        ATTRIBUTE_DISPLAYED_IF(pathLengthBias, "Level3")

    ITEM_END()
};

////////////////////////////////////////////////////////////////////

#endif
