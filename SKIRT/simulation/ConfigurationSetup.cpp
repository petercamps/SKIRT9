/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "ConfigurationSetup.hpp"
#include "AllCellsLibrary.hpp"
#include "Constants.hpp"
#include "FatalError.hpp"
#include "InputModelFormProbe.hpp"
#include "MaterialMix.hpp"
#include "MaterialWavelengthRangeInterface.hpp"
#include "MonteCarloSimulation.hpp"
#include "OligoWavelengthDistribution.hpp"
#include "OligoWavelengthGrid.hpp"
#include "ProbeSystem.hpp"
#include "ReferenceWavelengthGrid.hpp"
#include "StringUtils.hpp"
#include "TreeSpatialGrid.hpp"
#include "VoronoiMeshSpatialGrid.hpp"
#include "WavelengthGridPool.hpp"
#include <set>

////////////////////////////////////////////////////////////////////

ConfigurationSetup::ConfigurationSetup(SimulationItem* parent) : Configuration(parent) {}

////////////////////////////////////////////////////////////////////

void ConfigurationSetup::setupSelfBefore()
{
    SimulationItem::setupSelfBefore();

    // Implementation note: this function is NOT allowed to perform setup on any simulation item in the hierarchy;
    //                      in other words, always use find<XXX>(false) and check for a nullptr result.

    // locate objects that we'll need anyway
    auto sim = find<MonteCarloSimulation>(false);
    if (!sim) throw FATALERROR("Cannot locate a MonteCarloSimulation object in the simulation hierarchy");
    auto ss = find<SourceSystem>(false);
    if (!ss) throw FATALERROR("Cannot locate a SourceSystem object in the simulation hierarchy");

    // ---- set configuration relevant for all simulations, even if there are no media ----

    // retrieve simulation mode
    auto simulationMode = sim->simulationMode();
    using SimulationMode = MonteCarloSimulation::SimulationMode;

    // retrieve base number of packets
    _numPrimaryPackets = sim->numPackets();

    // retrieve cosmology parameters
    _redshift = sim->cosmology()->modelRedshift();
    _angularDiameterDistance = sim->cosmology()->angularDiameterDistance();
    _luminosityDistance = sim->cosmology()->luminosityDistance();

    // retrieve wavelength-related options
    _oligochromatic =
        simulationMode == SimulationMode::OligoNoMedium || simulationMode == SimulationMode::OligoExtinctionOnly;
    if (_oligochromatic)
    {
        auto oligoWavelengthGrid = new OligoWavelengthGrid(this, ss->wavelengths());
        _sourceWavelengthRange = oligoWavelengthGrid->wavelengthRange();
        _defaultWavelengthGrid = oligoWavelengthGrid;
        _oligoWavelengthBiasDistribution = new OligoWavelengthDistribution(oligoWavelengthGrid);
    }
    else
    {
        _sourceWavelengthRange.set(ss->minWavelength(), ss->maxWavelength());
        if (auto pool = find<WavelengthGridPool>(false)) _defaultWavelengthGrid = pool->defaultGrid();
    }

    // determine source and (provisional) model dimension based on sources only
    // (we'll redo the model dimension later if there are media)
    _sourceDimension = ss->dimension();
    _modelDimension = _sourceDimension;

    // check for velocities in sources
    for (auto source : ss->sources())
        if (source->hasVelocity()) _hasMovingSources = true;

    // check for input model probes, which require snapshots to build search data structures
    if (auto probesystem = find<ProbeSystem>(false); probesystem && probesystem->find<InputModelFormProbe>(false))
        _snapshotsNeedGetEntities = true;

    // determine the number of media in the simulation hierarchy
    int numMedia = 0;
    auto ms = find<MediumSystem>(false);
    if (ms) numMedia = ms->media().size();  // may be zero
    _hasMedium = (numMedia != 0);

    // verify this with the requirements set by the simulation mode
    bool mustHaveMedium = simulationMode != SimulationMode::OligoNoMedium && simulationMode != SimulationMode::NoMedium;
    if (!mustHaveMedium && _hasMedium) throw FATALERROR("This simulation mode does not allow media to be configured");
    if (mustHaveMedium && !_hasMedium)
        throw FATALERROR("This simulation mode requires at least one medium to be configured");

    // if there are no media, we're done
    if (!_hasMedium) return;

    // ---- set configuration relevant for simulations that have media ----

    // retrieve basic photon life-cycle options
    _explicitAbsorption = ms->photonPacketOptions()->explicitAbsorption();
    _forceScattering = ms->photonPacketOptions()->forceScattering();
    _minWeightReduction = ms->photonPacketOptions()->minWeightReduction();
    _minScattEvents = ms->photonPacketOptions()->minScattEvents();
    _pathLengthBias = ms->photonPacketOptions()->pathLengthBias();

    // check for negative extinction, which requires explicit absorption
    for (auto medium : ms->media())
        if (medium->capabilities().negativeExtinction) _hasNegativeExtinction = true;

    // retrieve resonant line scattering options
    if (simulationMode == SimulationMode::ResonanceExtinction)
    {
        _hasResonantScattering = true;
        switch (ms->resonanceOptions()->accelerationScheme())
        {
            case ResonanceOptions::AccelerationScheme::None:
                _accelerationScheme = Configuration::AccelerationScheme::None;
                break;
            case ResonanceOptions::AccelerationScheme::Constant:
                _accelerationScheme = Configuration::AccelerationScheme::Constant;
                _accelerationStrength = ms->resonanceOptions()->accelerationStrength();
                break;
            case ResonanceOptions::AccelerationScheme::Variable:
                _accelerationScheme = Configuration::AccelerationScheme::Variable;
                _accelerationStrength = ms->resonanceOptions()->accelerationStrength();
                break;
        }
        if (ms->resonanceOptions()->includeHubbleFlow())
            _hubbleExpansionRate = sim->cosmology()->relativeExpansionRate();
    }

    // retrieve the presence of phases and iterations
    if (simulationMode == SimulationMode::ExtinctionOnly)
    {
        _hasPrimaryIterations = sim->iteratePrimaryEmission();
    }
    else if (simulationMode == SimulationMode::DustEmission)
    {
        _hasSecondaryEmission = true;
        _hasDustEmission = true;
        _hasPrimaryIterations = sim->iteratePrimaryEmission();
        _hasSecondaryIterations = sim->iterateSecondaryEmission();
    }
    else if (simulationMode == SimulationMode::GasEmission)
    {
        _hasSecondaryEmission = true;
        _hasGasEmission = true;
        _hasPrimaryIterations = sim->iteratePrimaryEmission();
        _hasSecondaryIterations = sim->iterateSecondaryEmission();
    }
    else if (simulationMode == SimulationMode::DustAndGasEmission)
    {
        _hasSecondaryEmission = true;
        _hasDustEmission = true;
        _hasGasEmission = true;
        _hasPrimaryIterations = sim->iteratePrimaryEmission();
        _hasSecondaryIterations = sim->iterateSecondaryEmission();
    }

    // retrieve secondary emission options
    if (_hasSecondaryEmission)
    {
        _numSecondaryPackets = _numPrimaryPackets * ms->secondaryEmissionOptions()->secondaryPacketsMultiplier();
        _storeEmissionRadiationField = ms->secondaryEmissionOptions()->storeEmissionRadiationField();
        _secondarySpatialBias = ms->secondaryEmissionOptions()->spatialBias();
        _secondarySourceBias = ms->secondaryEmissionOptions()->sourceBias();
    }

    // retrieve secondary iteration options; suppress secondary iteration if no packets are launched
    if (_hasSecondaryIterations)
    {
        _numSecondaryIterationPackets =
            _numPrimaryPackets * ms->iterationOptions()->secondaryIterationPacketsMultiplier();
        if (_numSecondaryIterationPackets >= 1.)
        {
            _minSecondaryIterations = ms->iterationOptions()->minSecondaryIterations();
            _maxSecondaryIterations = max(_minSecondaryIterations, ms->iterationOptions()->maxSecondaryIterations());
            _hasMergedIterations = ms->iterationOptions()->includePrimaryEmission();
        }
        else
            _hasSecondaryIterations = false;
    }

    // retrieve primary iteration options; suppress primary iteration if no packets are launched
    if (_hasPrimaryIterations || _hasMergedIterations)
    {
        _numPrimaryIterationPackets = _numPrimaryPackets * ms->iterationOptions()->primaryIterationPacketsMultiplier();
        if (_numPrimaryIterationPackets >= 1.)
        {
            if (_hasPrimaryIterations)
            {
                _minPrimaryIterations = ms->iterationOptions()->minPrimaryIterations();
                _maxPrimaryIterations = max(_minPrimaryIterations, ms->iterationOptions()->maxPrimaryIterations());
                _primaryIterationInitialPacketsFraction =
                    ms->iterationOptions()->primaryIterationInitialPacketsFraction();
                if (_primaryIterationInitialPacketsFraction < 1.)
                    _primaryIterationPacketsRamp = ms->iterationOptions()->primaryIterationPacketsRamp();
                _primaryIterationPacketsPerCell = ms->iterationOptions()->primaryIterationPacketsPerCell();
            }
        }
        else
        {
            _hasPrimaryIterations = false;
            _hasMergedIterations = false;
        }
    }

    // check for primary dynamic medium state
    if (_hasPrimaryIterations || _hasMergedIterations)
    {
        _hasDynamicStateRecipes = ms->dynamicStateOptions() && !ms->dynamicStateOptions()->recipes().empty();
        for (auto medium : ms->media())
        {
            auto type = medium->capabilities().dynamicMediumState;
            if (type == MaterialMix::DynamicStateType::Primary
                || (_hasMergedIterations && type == MaterialMix::DynamicStateType::PrimaryIfMergedIterations))
                _hasPrimaryDynamicStateMedia = true;
        }
        _hasPrimaryDynamicState = _hasDynamicStateRecipes || _hasPrimaryDynamicStateMedia;
    }

    // when iterating over primary emission, there must be primary dynamic state recipes or media, or dynamic grid
    // refinement, which can refine the grid on the primary radiation field during the primary iterations
    auto treeGrid = dynamic_cast<TreeSpatialGrid*>(ms->grid());
    bool hasDynamicRefinement = treeGrid && treeGrid->dynamicRefinementOptions();
    if (_hasPrimaryIterations && !_hasPrimaryDynamicState && !hasDynamicRefinement)
        throw FATALERROR("At least one dynamic state recipe or medium, or dynamic grid refinement, must be configured "
                         "when iterating over primary emission");

    // check for secondary dynamic medium state
    if (_hasSecondaryEmission)
    {
        for (auto medium : ms->media())
        {
            auto type = medium->capabilities().dynamicMediumState;
            if (type == MaterialMix::DynamicStateType::Secondary
                || (!_hasMergedIterations && type == MaterialMix::DynamicStateType::PrimaryIfMergedIterations))
                _hasSecondaryDynamicStateMedia = true;
        }
        _hasSecondaryDynamicState = _hasSecondaryDynamicStateMedia;
    }

    // retrieve radiation field options
    _hasRadiationField =
        _hasPrimaryIterations || _hasSecondaryEmission || ms->radiationFieldOptions()->storeRadiationField();
    if (_hasRadiationField)
    {
        _hasPanRadiationField = !_oligochromatic;
        _radiationFieldWLG = _oligochromatic ? dynamic_cast<OligoWavelengthGrid*>(_defaultWavelengthGrid)
                                             : ms->radiationFieldOptions()->radiationFieldWLG();
    }
    _hasSecondaryRadiationField = _hasSecondaryIterations || _storeEmissionRadiationField;

    // retrieve dust emission options
    if (_hasDustEmission)
    {
        if (ms->dustEmissionOptions()->dustEmissionType() == DustEmissionOptions::EmissionType::Stochastic)
        {
            // verify that all dust mixes are multi-grain when requesting stochastic heating
            for (auto medium : ms->media())
            {
                auto capabilities = medium->capabilities();
                if (capabilities.materialType == MaterialMix::MaterialType::Dust
                    && !capabilities.stochasticDustEmission)
                    throw FATALERROR("When requesting stochastic heating, all dust mixes must be multi-grain");
            }
            _hasStochasticDustEmission = true;
        }
        _includeHeatingByCMB = ms->dustEmissionOptions()->includeHeatingByCMB();
        _cellLibrary = ms->dustEmissionOptions()->cellLibrary();
        if (!_cellLibrary) _cellLibrary = new AllCellsLibrary(this);
        _dustEmissionWLG = ms->dustEmissionOptions()->dustEmissionWLG();
        if (_hasSecondaryIterations)
        {
            _maxFractionOfPrimary = ms->dustEmissionOptions()->maxFractionOfPrimary();
            _maxLuminosityDeficit = ms->dustEmissionOptions()->maxLuminosityDeficit();
            _maxSecondaryChange = ms->dustEmissionOptions()->maxSecondaryChange();
            _numConvergenceIterations = ms->dustEmissionOptions()->numConvergenceIterations();
            _rebalanceSecondaryEmission = !_hasGasEmission && ms->dustEmissionOptions()->rebalanceSecondaryEmission();
            _numAbsorptionRatioBins = ms->dustEmissionOptions()->numAbsorptionRatioBins();
            _numHeatingRateBins = ms->dustEmissionOptions()->numHeatingRateBins();
        }
        _dustEmissionSourceWeight = ms->dustEmissionOptions()->sourceWeight();
        _dustEmissionWavelengthBias = ms->dustEmissionOptions()->wavelengthBias();
        _dustEmissionWavelengthBiasDistribution = ms->dustEmissionOptions()->wavelengthBiasDistribution();
    }

    // retrieve media sampling options
    _numDensitySamples = ms->samplingOptions()->numDensitySamples();
    _numPropertySamples = ms->samplingOptions()->numPropertySamples();

    // retrieve symmetry dimensions
    _mediaDimension = ms->dimension();
    _gridDimension = ms->gridDimension();

    // primary sources are not discretized onto the spatial grid, so the grid needs to support their
    // symmetry only if the radiation field is being stored; otherwise the media symmetry suffices
    _modelDimension = _hasRadiationField ? max(_sourceDimension, _mediaDimension) : _mediaDimension;
    if (_modelDimension > _gridDimension)
        throw FATALERROR("The grid symmetry (" + std::to_string(_gridDimension)
                         + "D) does not support the model symmetry (" + std::to_string(_modelDimension) + "D)");

    // verify that there is a medium component with resonant line scattering if required, and none if not required
    int numResonantMedia = 0;
    for (auto medium : ms->media())
        if (medium->capabilities().resonantScattering) numResonantMedia++;
    if (_hasResonantScattering && numResonantMedia < 1)
        throw FATALERROR(
            "Simulation mode ResonanceExtinction requires a medium component with resonant line scattering");
    if (!_hasResonantScattering && numResonantMedia > 0)
        throw FATALERROR("Resonant line scattering by a medium component requires simulation mode ResonanceExtinction");

    // determine whether media must support the generatePosition() function
    // currently, that function is called only by the VoronoiMeshSpatialGrid class for certain policies
    if (auto grid = dynamic_cast<VoronoiMeshSpatialGrid*>(ms->grid()))
    {
        auto policy = grid->policy();
        if (policy == VoronoiMeshSpatialGrid::Policy::DustDensity
            || policy == VoronoiMeshSpatialGrid::Policy::ElectronDensity
            || policy == VoronoiMeshSpatialGrid::Policy::GasDensity
            || policy == VoronoiMeshSpatialGrid::Policy::ImportedMesh)
        {
            _mediaNeedGeneratePosition = true;
        }
    }

    // check for velocities in media
    for (auto medium : ms->media())
        if (medium->hasVelocity()) _hasMovingMedia = true;

    // check for variable material mixes
    for (auto medium : ms->media())
        if (medium->hasVariableMix()) _hasVariableMedia = true;

    // check for dependencies on extra specific state variables
    bool hasExtraSpecificState = false;
    for (auto medium : ms->media())
        if (medium->capabilities().extraSpecificState) hasExtraSpecificState = true;

    // set the combined medium criteria
    _hasConstantPerceivedWavelength = !_hasMovingMedia && !_hubbleExpansionRate;
    bool _hasConstantSectionMedium = _hasConstantPerceivedWavelength && !_hasVariableMedia && !hasExtraSpecificState;
    _hasSingleConstantSectionMedium = numMedia == 1 && _hasConstantSectionMedium;
    _hasMultipleConstantSectionMedia = numMedia > 1 && _hasConstantSectionMedium;

    // set the criterion for constant dust absorption cross sections, considering the dust media only
    _hasConstantDustAbsorptionSections = _hasConstantPerceivedWavelength;
    for (auto medium : ms->media())
    {
        auto capabilities = medium->capabilities();
        if (capabilities.materialType == MaterialMix::MaterialType::Dust
            && (medium->hasVariableMix() || capabilities.extraSpecificState || capabilities.polarizedAbsorption))
            _hasConstantDustAbsorptionSections = false;
    }

    // check for scattering dispersion and for emulating secondary emission
    for (auto medium : ms->media())
    {
        auto capabilities = medium->capabilities();
        if (capabilities.scatteringDispersion) _hasScatteringDispersion = true;
        if (capabilities.scatteringEmulatesSecondaryEmission) _scatteringEmulatesSecondaryEmission = true;
    }
    _needIndividualPeelOff = _hasScatteringDispersion | _scatteringEmulatesSecondaryEmission;

    // check for magnetic fields
    for (int h = 0; h != numMedia; ++h)
    {
        if (ms->media()[h]->hasMagneticField())
        {
            if (_magneticFieldMediumIndex >= 0)
                throw FATALERROR("It is not allowed for more than one medium component to define a magnetic field");
            _magneticFieldMediumIndex = h;
        }
    }

    // check for polarization
    int numPolarization = 0;
    for (auto medium : ms->media())
        if (medium->capabilities().polarizedScattering) numPolarization++;
    if (numPolarization != 0 && numPolarization != numMedia)
        throw FATALERROR("All media must consistently support polarization, or not support polarization");
    _hasPolarization = numPolarization != 0;

    // check for polarization by spheroidal particles
    if (_hasPolarization)
        for (auto medium : ms->media())
        {
            auto capabilities = medium->capabilities();
            if (capabilities.polarizedAbsorption || capabilities.polarizedEmission)
                _hasSpheroidalPolarization = true;  // this flag may need to be split over absorption and emission
        }

    // spheroidal particles require a magnetic field
    if (_hasSpheroidalPolarization && _magneticFieldMediumIndex < 0)
        throw FATALERROR("Polarization by spheroidal particles requires a magnetic field to determine alignment");

    // prohibit non-identity-mapping cell libraries in combination with spatially varying material mixes
    if ((_hasVariableMedia || hasExtraSpecificState) && _cellLibrary && !dynamic_cast<AllCellsLibrary*>(_cellLibrary))
        throw FATALERROR("Cannot use spatial cell library in combination with spatially varying material mixes");
}

////////////////////////////////////////////////////////////////////

void ConfigurationSetup::setupSelfAfter()
{
    SimulationItem::setupSelfAfter();

    // Implementation note: this function should perform pure logging and is NOT allowed to perform setup
    //                      on any simulation item in the hierarchy except for the logger.
    auto log = find<Log>();

    // in case emulation mode has been set before our setup() was called, perform the emulation overrides again
    if (emulationMode()) setEmulationMode();

    // --- log wavelength regime, simulation mode, and media characteristics  ---

    string regime = _oligochromatic ? "Oligo" : "Pan";
    log->info("  " + regime + "chromatic wavelength regime");
    string medium = _hasMedium ? "With" : "No";
    log->info("  " + medium + " transfer medium");
    if (_hasResonantScattering) log->info("  Including resonant line scattering");

    if (_hasStochasticDustEmission)
        log->info("  Including dust emission with stochastic heating");
    else if (_hasDustEmission)
        log->info("  Including dust emission with equilibrium heating");
    if (_hasGasEmission) log->info("  Including gas emission");

    if (_hasPolarization) log->info("  Including support for polarization");
    if (_hasMovingMedia) log->info("  Including support for kinematics");

    if (_hasPrimaryIterations && _hasSecondaryIterations)
    {
        if (_hasMergedIterations)
            log->info("  Iterating over primary emission, and then over primary and secondary emission (merged)");
        else
            log->info("  Iterating over primary emission, and then over secondary emission");
    }
    else if (_hasPrimaryIterations)
    {
        log->info("  Iterating over primary emission");
    }
    else if (_hasSecondaryIterations)
    {
        if (_hasMergedIterations)
            log->info("  Iterating over primary and secondary emission (merged)");
        else
            log->info("  Iterating over secondary emission");
    }

    if (_rebalanceSecondaryEmission)
        log->info("  Rebalancing the dust self-heating over at most "
                  + std::to_string(_numAbsorptionRatioBins * _numHeatingRateBins) + " regions");
    else if (_hasSecondaryIterations && _hasDustEmission && _hasGasEmission)
        log->info(
            "  Omitting the dust self-heating rebalance and luminosity deficit criterion because of gas emission");

    if (_hasPrimaryDynamicState && _hasSecondaryDynamicState)
        log->info("  With primary and secondary dynamic medium state");
    else if (_hasPrimaryDynamicState)
        log->info("  With primary dynamic medium state");
    else if (_hasSecondaryDynamicState)
        log->info("  With secondary dynamic medium state");

    // --- log cosmology ---

    if (_redshift)
    {
        log->info("  Redshift: " + StringUtils::toString(_redshift, 'g', 6));
        double dL = _luminosityDistance / Constants::pc() / 1e6;
        log->info("  Luminosity distance: " + StringUtils::toString(dL, 'g', 6) + " Mpc");
    }

    // --- log model symmetries ---

    log->info("  Source symmetry: " + std::to_string(_sourceDimension) + "D");
    if (_hasMedium)
    {
        log->info("  Medium symmetry: " + std::to_string(_mediaDimension) + "D");
        log->info("  Grid   symmetry: " + std::to_string(_gridDimension) + "D");

        // the model symmetry required of the grid depends on whether the radiation field is stored
        // (the case where the grid has insufficient dimension causes a fatal error in setupSelfBefore)
        if (_sourceDimension > _modelDimension)
        {
            log->info("  Because the radiation field is not stored,"
                      " the grid does not need to support the source symmetry");
        }
        if (_gridDimension > _modelDimension)
        {
            log->warning("  Selecting a grid with " + std::to_string(_modelDimension)
                         + "D symmetry might be more efficient");
        }
    }

    // --- log (and possibly adjust) photon cycle options ---

    // enable explicit absorption when we have negative extinction because
    // the photon cycle without explicit absorption does not support negative extinction
    if (_hasNegativeExtinction && !_explicitAbsorption)
    {
        log->warning("  Enabling explicit absorption to allow handling negative extinction cross sections");
        _explicitAbsorption = true;
    }

    // enable forced scattering when we have a radiation field because
    // the photon cycle without forced scattering does not support storing the radiation field
    if (_hasRadiationField && !_forceScattering)
    {
        log->warning("  Enabling forced scattering to allow storing the radiation field");
        _forceScattering = true;
    }

    // log photon cycle variations
    if (_hasMedium)
    {
        string ea = _explicitAbsorption ? "with" : "no";
        string fs = _forceScattering ? "with" : "no";
        log->info("  Photon life cycle: " + ea + " explicit absorption; " + fs + " forced scattering");
    }

    // log path length stretching issues
    if (_forceScattering)
    {
        // disable path length stretching if the wavelength of a photon packet can change during a scattering event
        if (_pathLengthBias > 0. && _hasScatteringDispersion)
        {
            log->warning("  Disabling path length stretching because it is ineffective when scattering can change the "
                         "photon wavelength");
            _pathLengthBias = 0.;
        }

        // disable path length stretching if explicit absorption is enabled
        if (_pathLengthBias > 0. && _explicitAbsorption)
        {
            log->warning("  Disabling path length stretching because it is ineffective with explicit absorption");
            _pathLengthBias = 0.;
        }
    }
    else
    {
        // inform user that path length stretching is not implemented for non-forced scattering
        if (_pathLengthBias > 0.)
        {
            log->warning("  Disabling path length stretching because it is not implemented without forced scattering");
            _pathLengthBias = 0.;
        }
    }

    // --- log bulk velocity issues ---

    // the average velocity in a cell includes the media without a velocity
    if (_hasMovingMedia)
    {
        auto ms = find<MediumSystem>(false);
        bool isAverage = ms->samplingOptions()->aggregateVelocity() == SamplingOptions::AggregatePolicy::Average;
        const auto& media = ms->media();
        if (isAverage
            && std::any_of(media.cbegin(), media.cend(), [](Medium* medium) { return !medium->hasVelocity(); }))
            log->warning("  Media without a velocity count as being at rest when averaging the velocity in each cell "
                         "(see aggregateVelocity)");
    }

    // --- log magnetic field issues ---

    // if there is a magnetic field, there usually should be spheroidal particles
    if (_magneticFieldMediumIndex >= 0 && !_hasSpheroidalPolarization)
        log->warning("  No media have spheroidal particles that could align with the specified magnetic field");
}

////////////////////////////////////////////////////////////////////

namespace
{
    // This function extends the specified wavelength range with the range of the specified wavelength grid
    void extendForWavelengthGrid(Range& range, WavelengthGrid* wavelengthGrid)
    {
        // we explicitly call setup() on wavelength grids before accessing them
        // because this function may be called early during simulation setup
        wavelengthGrid->setup();
        range.extend(wavelengthGrid->wavelengthRange());
    }

    // This function extends the specified wavelength range with the ranges requested by simulation items
    // in the specified hierarchy that implement the MaterialWavelengthRangeInterface.
    // The function calls itself recursively.
    void extendForMaterialWavelengthRange(Range& range, Item* item)
    {
        if (auto interface = dynamic_cast<MaterialWavelengthRangeInterface*>(item))
        {
            Range requested = interface->wavelengthRange();
            if (requested.min() > 0) range.extend(requested);
        }
        for (auto child : item->children()) extendForMaterialWavelengthRange(range, child);
    }
}

////////////////////////////////////////////////////////////////////

Range ConfigurationSetup::simulationWavelengthRange() const
{
    // include primary and secondary source ranges
    Range range = _sourceWavelengthRange;
    if (_dustEmissionWLG) extendForWavelengthGrid(range, _dustEmissionWLG);

    // extend this range with a wide margin for kinematics if needed
    if (_hasMovingSources || _hasMovingMedia) range.extendWithRedshift(1. / 3.);

    // include radiation field wavelength grid (because dust properties are pre-calculated on these wavelengths)
    if (_hasRadiationField)
    {
        extendForWavelengthGrid(range, _radiationFieldWLG);
        // the calculation of the Planck-integrated absorption cross sections needs this wavelength range;
        // see the precalculate() function in EquilibriumDustEmissionCalculator and StochasticDustEmissionCalculator
        range.extend(Range(0.09e-6, 2000e-6));
    }

    // include default wavelength grid for instruments and probes
    if (_defaultWavelengthGrid) extendForWavelengthGrid(range, _defaultWavelengthGrid);

    // include instrument-specific wavelength grids
    auto is = find<InstrumentSystem>(false);
    for (auto ins : is->instruments())
    {
        if (ins->wavelengthGrid()) extendForWavelengthGrid(range, ins->wavelengthGrid());
    }

    // include wavelength ranges requested by simulation items that implement the MaterialWavelengthRangeInterface
    auto sim = find<MonteCarloSimulation>(false);
    extendForMaterialWavelengthRange(range, sim);

    // extend the final range with a narrow margin for round-offs
    range.extendWithRedshift(1. / 100.);
    return range;
}

////////////////////////////////////////////////////////////////////

namespace
{
    // This function adds the characteristic wavelengths of the specified grid to the specified set of wavelengths
    void addForWavelengthGrid(std::set<double>& wavelengths, WavelengthGrid* wavelengthGrid)
    {
        // we explicitly call setup() on wavelength grids before accessing them
        // because this function may be called early during simulation setup
        wavelengthGrid->setup();
        int n = wavelengthGrid->numBins();
        for (int ell = 0; ell != n; ++ell) wavelengths.insert(wavelengthGrid->wavelength(ell));
    }

    // This function adds to the specified set of wavelengths any wavelengths requested by simulation items
    // in the specified hierarchy that implement the MaterialWavelengthRangeInterface.
    // The function calls itself recursively.
    void addForMaterialWavelengthRange(std::set<double>& wavelengths, Item* item)
    {
        if (auto interface = dynamic_cast<MaterialWavelengthRangeInterface*>(item))
        {
            // if the range indicates a single nonzero wavelength, then add that wavelength
            Range range = interface->wavelengthRange();
            if (range.min() > 0 && range.min() == range.max()) wavelengths.insert(range.min());

            // if there is a wavelength grid, add it as well
            auto grid = interface->materialWavelengthGrid();
            if (grid) addForWavelengthGrid(wavelengths, grid);
        }
        for (auto child : item->children()) addForMaterialWavelengthRange(wavelengths, child);
    }
}

////////////////////////////////////////////////////////////////////

vector<double> ConfigurationSetup::simulationWavelengths() const
{
    std::set<double> wavelengths;

    // include radiation field and dust emission wavelength grids
    if (_hasRadiationField) addForWavelengthGrid(wavelengths, _radiationFieldWLG);
    if (_dustEmissionWLG) addForWavelengthGrid(wavelengths, _dustEmissionWLG);

    // include default wavelength grid for instruments and probes
    if (_defaultWavelengthGrid) addForWavelengthGrid(wavelengths, _defaultWavelengthGrid);

    // include instrument-specific wavelength grids
    auto is = find<InstrumentSystem>(false);
    for (auto ins : is->instruments())
    {
        if (ins->wavelengthGrid()) addForWavelengthGrid(wavelengths, ins->wavelengthGrid());
    }

    // include wavelength ranges requested by simulation items that implement the MaterialWavelengthRangeInterface
    auto sim = find<MonteCarloSimulation>(false);
    addForMaterialWavelengthRange(wavelengths, sim);

    return vector<double>(wavelengths.begin(), wavelengths.end());
}

////////////////////////////////////////////////////////////////////

WavelengthGrid* ConfigurationSetup::wavelengthGrid(WavelengthGrid* localWavelengthGrid) const
{
    auto result = localWavelengthGrid && !_oligochromatic ? localWavelengthGrid : _defaultWavelengthGrid;
    if (!result) throw FATALERROR("Cannot find a wavelength grid for instrument or probe");

    // replace a reference to a pool grid by the referenced grid
    if (auto reference = dynamic_cast<ReferenceWavelengthGrid*>(result))
    {
        reference->setup();
        result = reference->referencedGrid();
    }
    return result;
}

////////////////////////////////////////////////////////////////////
