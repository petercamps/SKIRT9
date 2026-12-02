/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "XRayIonicGasMixFamily.hpp"
#include "FatalError.hpp"
#include "StringUtils.hpp"
#include "XRayIonicGasMix.hpp"

////////////////////////////////////////////////////////////////////

XRayIonicGasMixFamily::~XRayIonicGasMixFamily()
{
    XRayIonicGasMix::destroySharedTables(_sharedTables);
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMixFamily::setupSelfBefore()
{
    MaterialMixFamily::setupSelfBefore();

    // parse the required ion names from the ions property
    string ionString = StringUtils::squeeze(ions());
    if (ionString.empty()) throw FATALERROR("No ions specified");
    _ionNames = StringUtils::split(ionString, ",");
    for (string& ionName : _ionNames) ionName = StringUtils::squeeze(ionName);

    // convert our enum to XRayIonicGasMix's enum
    switch (electronScattering())
    {
        case ElectronScattering::None: _boundElectrons = XRayIonicGasMix::ElectronScattering::None; break;
        case ElectronScattering::Free: _boundElectrons = XRayIonicGasMix::ElectronScattering::Free; break;
        case ElectronScattering::FreeWithPolarization:
            _boundElectrons = XRayIonicGasMix::ElectronScattering::FreeWithPolarization;
            break;
        case ElectronScattering::FreeBound: _boundElectrons = XRayIonicGasMix::ElectronScattering::FreeBound; break;
    }

    // initialize shared resources, cross-section tables, and the default empty mix
    _sharedTables = XRayIonicGasMix::createSharedTables(this, _ionNames, _boundElectrons, resonantScattering());
}

////////////////////////////////////////////////////////////////////

XRayIonicGasMixFamily::Capabilities XRayIonicGasMixFamily::capabilities() const
{
    Capabilities capabilities;
    capabilities.materialType = MaterialType::Gas;
    capabilities.polarizedScattering =
        electronScattering() == ElectronScattering::FreeWithPolarization || resonantScattering();
    capabilities.resonantScattering = resonantScattering();
    capabilities.scatteringDispersion = true;
    capabilities.scatteringEmulatesSecondaryEmission = true;
    return capabilities;
}

////////////////////////////////////////////////////////////////////

vector<SnapshotParameter> XRayIonicGasMixFamily::parameterInfo() const
{
    vector<SnapshotParameter> descriptors;
    descriptors.push_back(SnapshotParameter::temperature());
    for (const string& ionName : _ionNames) descriptors.push_back(SnapshotParameter::custom(ionName));
    return descriptors;
}

////////////////////////////////////////////////////////////////////

const MaterialMix* XRayIonicGasMixFamily::mix(const Array& parameters)
{
    if (!_sharedTables) throw FATALERROR("A mix of an XRayIonicGasMixFamily is requested before setup");
    return XRayIonicGasMix::mixFromSharedTables(_sharedTables, parameters);
}

////////////////////////////////////////////////////////////////////

const MaterialMix* XRayIonicGasMixFamily::mix()
{
    // the default mix is created during setup; the capabilities() function does not need it
    if (!_sharedTables) throw FATALERROR("The default mix of an XRayIonicGasMixFamily is requested before setup");
    return XRayIonicGasMix::defaultMixFromSharedTables(_sharedTables);
}

////////////////////////////////////////////////////////////////////
