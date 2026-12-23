/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "RadiationFieldWavelengthGridProbe.hpp"
#include "Configuration.hpp"
#include "DisjointWavelengthGrid.hpp"
#include "InstrumentWavelengthGridProbe.hpp"

////////////////////////////////////////////////////////////////////

void RadiationFieldWavelengthGridProbe::probe()
{
    if (find<Configuration>()->hasRadiationField())
    {
        InstrumentWavelengthGridProbe::writeWavelengthGrid(
            this, find<Configuration>()->radiationFieldWLG(), itemName() + "_wavelengths",
            "wavelengths for mean intensity", "Radiation field wavelength grid");
    }
}

////////////////////////////////////////////////////////////////////
