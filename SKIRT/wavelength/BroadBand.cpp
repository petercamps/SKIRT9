/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "BroadBand.hpp"
#include "FilePaths.hpp"
#include "StringUtils.hpp"

////////////////////////////////////////////////////////////////////

BroadBand::BroadBand(SimulationItem* parent, string bandName) : _bandName{std::move(bandName)}
{
    parent->addChild(this);
    setup();
}

////////////////////////////////////////////////////////////////////

void BroadBand::setupSelfBefore()
{
    Band::setupSelfBefore();

    // locate the table (allow underscores, extra spaces, and lower/upper case)
    string bandName = StringUtils::toUpper(StringUtils::squeeze(StringUtils::replace(_bandName, "_", " ")));
    auto segments = StringUtils::split(bandName, " ");
    for (auto& segment : segments) segment += "_";
    string resourceName = FilePaths::resourceName("_BroadBand.stab", segments);

    // open the table
    _table.open(this, resourceName, "lambda(m)", "T(1/m)", false);
}

////////////////////////////////////////////////////////////////////

size_t BroadBand::dataSize() const
{
    return _table.axisSize<0>();
}

////////////////////////////////////////////////////////////////////

const double* BroadBand::wavelengthData() const
{
    return _table.axisData<0>();
}

////////////////////////////////////////////////////////////////////

const double* BroadBand::transmissionData() const
{
    return _table.quantityData();
}

////////////////////////////////////////////////////////////////////
