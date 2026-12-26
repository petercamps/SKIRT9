/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "MonteCarloSimulation.hpp"
#include "EscapeInstrument.hpp"
#include "ImportedSource.hpp"
#include "Log.hpp"
#include "Parallel.hpp"
#include "ParallelFactory.hpp"
#include "PhotonPacket.hpp"
#include "ProcessManager.hpp"
#include "SecondarySourceSystem.hpp"
#include "ShortArray.hpp"
#include "SpatialGrid.hpp"
#include "StringUtils.hpp"
#include "TimeLogger.hpp"

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::setupSimulation()
{
    // perform regular setup for the hierarchy and wait for all processes to finish
    {
        TimeLogger logger(log(), "setup");
        _config->setup();  // first of all perform setup for the configuration object
        SimulationItem::setup();
        wait("setup");

        // all processes have now read their input; from here on, only output is written (the I/O cutover)
        filePaths()->cutOver();
    }

    // write setup output
    {
        TimeLogger logger(log(), "setup output");

        // notify the probe system
        probeSystem()->probeSetup();
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::setupSelfAfter()
{
    Simulation::setupSelfAfter();

    // report imported sources with a significant fraction of their luminosity outside the spatial grid
    reportImportedLuminosityOutsideGrid();

    // construct a secondary source system to help launch secondary photon packets if required
    if (_config->hasSecondaryEmission()) _secondarySourceSystem = new SecondarySourceSystem(this);
}

////////////////////////////////////////////////////////////////////

Configuration* MonteCarloSimulation::config() const
{
    return _config;
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::runSimulation()
{
    // run the simulation
    {
        TimeLogger logger(log(), "the run");

        bool hasPrimaryLuminosity = sourceSystem()->luminosity() > 0.;

        // special case of merged primary and secondary iterations
        if (_config->hasMergedIterations() && hasPrimaryLuminosity)
        {
            if (_config->hasPrimaryIterations()) runPrimaryEmissionIterations();
            runMergedEmissionIterations();
            runPrimaryEmission();
            runSecondaryEmission();
        }
        else
        {
            // primary emission phase, possibly with dynamic medium state iterations
            if (_config->hasPrimaryIterations() && hasPrimaryLuminosity) runPrimaryEmissionIterations();
            runPrimaryEmission();

            // optional secondary emission phase, possibly with dynamic secondary emission iterations
            if (_config->hasSecondaryEmission())
            {
                if (_config->hasSecondaryIterations()) runSecondaryEmissionIterations();
                runSecondaryEmission();
            }
        }
    }

    // write final output
    {
        TimeLogger logger(log(), "final output");

        // notify the probe system
        probeSystem()->probeRun();

        // write instrument output
        instrumentSystem()->flush();
        instrumentSystem()->write();
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::runPrimaryEmission()
{
    string segment = "primary emission";
    TimeLogger logger(log(), segment);

    // clear the primary radiation field; the secondary radiation field of merged iterations, if any, remains in place
    if (_config->hasRadiationField()) mediumSystem()->clearRadiationField(true);

    // shoot photons from primary sources, if needed
    size_t Npp = _config->numPrimaryPackets();
    if (!Npp)
    {
        log()->warning("Skipping primary emission because no photon packets were requested");
    }
    else if (!sourceSystem()->luminosity())
    {
        log()->warning("Skipping primary emission because the total luminosity of primary sources is zero");
    }
    else
    {
        initProgress(segment, Npp);
        sourceSystem()->prepareForLaunch(Npp);
        auto parallel = find<ParallelFactory>()->parallelDistributed();
        parallel->call(
            Npp, [this](size_t i, size_t n) { performLifeCycle(i, n, true, true, _config->hasRadiationField()); });
        instrumentSystem()->flush();
    }

    // wait for all processes to finish and synchronize the radiation field
    wait(segment);
    if (_config->hasRadiationField())
    {
        mediumSystem()->communicateRadiationField(true);
        reportDustAbsorptionOutsideGrid(true, false);
    }

    // update secondary dynamic medium state if applicable (in which case we have a medium system)
    if (_config->hasSecondaryDynamicState()) mediumSystem()->updateSecondaryDynamicMediumState();
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::runSecondaryEmission()
{
    string segment = "secondary emission";
    TimeLogger logger(log(), segment);

    // determine whether we need to store the radiation field during secondary emission
    // if so, clear the secondary radiation field
    bool storeRF = _config->storeEmissionRadiationField();
    if (storeRF) mediumSystem()->clearRadiationField(false);

    // shoot photons from secondary sources, if needed
    size_t Npp = _config->numSecondaryPackets();
    if (!Npp)
    {
        log()->warning("Skipping secondary emission because no photon packets were requested");
    }
    else if (!_secondarySourceSystem->prepareForLaunch(Npp))
    {
        log()->warning("Skipping secondary emission because the total luminosity of secondary sources is zero");
    }
    else
    {
        initProgress(segment, Npp);
        auto parallel = find<ParallelFactory>()->parallelDistributed();
        parallel->call(Npp, [this, storeRF](size_t i, size_t n) { performLifeCycle(i, n, false, true, storeRF); });
        instrumentSystem()->flush();
    }

    // wait for all processes to finish and synchronize the radiation field if needed
    wait(segment);
    if (storeRF)
    {
        mediumSystem()->communicateRadiationField(false);
        reportDustAbsorptionOutsideGrid(false, false);
    }
}

////////////////////////////////////////////////////////////////////

namespace
{
    // the ids of the iteration history series kept by the simulation on its own behalf
    enum HistoryId {
        DustAbsorbedPrimary,
        DustAbsorbedSecondary,
        DustEmitted,
        LuminosityDeficit,
        SelfAbsorbedFraction,
        SecondaryChange,
        NumPrimaryPackets,
        NumSecondaryPackets,
        LoopConverged,
        PrimaryOutsideGrid,
        SecondaryOutsideGrid
    };

    // the fraction of the dust-absorbed luminosity outside the radiation field wavelength grid above which a warning
    // is issued
    constexpr double maxFractionOutsideGrid = 0.01;

    // the fractions of the luminosity of an imported source emitted outside the spatial grid above which an
    // informational message or a warning is issued
    constexpr double infoImportedFractionOutsideGrid = 0.01;
    constexpr double warnImportedFractionOutsideGrid = 0.10;

    // returns the sum of the primary and secondary luminosities in the specified pair
    double totalLuminosity(std::pair<double, double> luminosities)
    {
        auto [primary, secondary] = luminosities;
        return primary + secondary;
    }

    // this function logs the convergence status and returns true if the loop should exit, false if it should continue
    // specifically, the loop exits
    //   - if convergence is reached after the minimum number of iterations, with the full number of photon packets
    //     (as indicated by the fullPackets flag, which is false while a ramped packet count is still increasing), or
    //   - if the maximum number of iterations has completed, even if there is no convergence
    bool logLoopConvergence(Log* log, bool converged, int iter, int minIters, int maxIters, bool fullPackets = true)
    {
        // force at least the minimum number of iterations
        if (converged && iter < minIters)
        {
            log->info("Convergence reached but continuing until " + std::to_string(minIters)
                      + " iterations have been performed");
            return false;
        }
        // force the full number of photon packets, because the iterations with fewer packets are noisier
        if (converged && !fullPackets)
        {
            if (iter < maxIters)
            {
                log->info("Convergence reached but continuing until the number of photon packets"
                          " has ramped up to the full number");
                return false;
            }
            log->error("Convergence not yet reached after " + std::to_string(iter)
                       + " iterations, because the number of photon packets has not ramped up to the full number");
            return true;
        }
        // exit the loop if convergence has been reached after at least the minimum number of iterations
        if (converged && iter >= minIters)
        {
            log->info("Convergence reached after " + std::to_string(iter) + " iterations");
            return true;
        }
        // continue if convergence has not been reached after fewer than the maximum number of iterations
        if (!converged && iter < maxIters)
        {
            log->info("Convergence not yet reached after " + std::to_string(iter) + " iterations");
            return false;
        }
        // exit the loop if convergence has not been reached after the maximum number of iterations
        if (!converged && iter >= maxIters)
        {
            log->error("Convergence not yet reached after " + std::to_string(iter) + " iterations");
            return true;
        }
        return true;  // the logic can never get here
    }
}

////////////////////////////////////////////////////////////////////

bool MonteCarloSimulation::isDustEmissionConverged(double Lemitted)
{
    int w = _config->numConvergenceIterations();
    bool dustOnly = _config->hasDustOnlySecondaryEmission();
    auto [Lp, Ls] = mediumSystem()->totalDustAbsorbedLuminosity();

    // record the convergence quantities in the iteration history; the series are cleared at the start of each loop
    auto lifetime = IterationHistory::Lifetime::Loop;
    auto& primary = _history->scalarSeries(this, DustAbsorbedPrimary, 1, lifetime, "dust-absorbed primary luminosity",
                                           "bolluminosity");
    auto& secondary = _history->scalarSeries(this, DustAbsorbedSecondary, w + 1, lifetime,
                                             "dust-absorbed secondary luminosity", "bolluminosity");
    auto& emitted = _history->scalarSeries(this, DustEmitted, 1, lifetime, "dust-emitted luminosity", "bolluminosity");
    auto& deficit = _history->scalarSeries(this, LuminosityDeficit, w, lifetime, "luminosity deficit");
    auto& fraction = _history->scalarSeries(this, SelfAbsorbedFraction, 1, lifetime, "self-absorbed fraction");
    auto& change = _history->scalarSeries(this, SecondaryChange, 1, lifetime, "secondary change");
    primary.set(Lp);
    secondary.set(Ls);
    emitted.set(Lemitted);

    // the escaping fraction is taken from the rebalance tallies if possible, because it may be much smaller than the
    // noise on the difference between the emitted and absorbed secondary luminosity
    double escaping = mediumSystem()->escapingDustEmissionFraction();
    if (escaping < 0.) escaping = Lemitted > 0. ? 1. - Ls / Lemitted : 0.;
    if (dustOnly && Lp > 0.) deficit.set(1. - escaping * Lemitted / Lp);
    if (Lemitted > 0.) fraction.set(1. - escaping);

    // the secondary change is the mean relative change per iteration of the absorbed secondary luminosity over the
    // last w iterations, excluding the first iteration of the loop, which lacks dust self-heating; it is available
    // once at least w+1 iterations, and at least 3 iterations, have been performed
    int n = _history->iteration();
    int lag = min(w, n - 2);  // the number of iterations back to the reference iteration, which is not the first one
    if (Ls > 0. && n > w && lag > 0) change.set(abs(Ls - secondary.value(lag)) / (lag * Ls));

    // helper functions for formatting luminosities, percentages, and numbers of iterations
    auto luminosity = [this](double L) {
        return StringUtils::toString(units()->obolluminosity(L), 'e', 3) + " " + units()->ubolluminosity();
    };
    auto percentage = [](double x) { return StringUtils::toString(x * 100., 'f', 2) + "%"; };
    auto iterations = [](int n) { return std::to_string(n) + (n == 1 ? " iteration" : " iterations"); };

    // log the luminosities
    string message = "  Dust-absorbed luminosity: primary " + luminosity(Lp) + ", secondary " + luminosity(Ls);
    if (Lp > 0.)
        message += Ls >= Lp ? " (" + StringUtils::toString(Ls / Lp, 'f', 2) + " x primary)"
                            : " (" + percentage(Ls / Lp) + " of primary)";
    log()->info(message);
    if (fraction.has())
    {
        message = "  Dust-emitted luminosity: " + luminosity(Lemitted) + ", self-absorbed fraction "
                  + percentage(fraction.value());
        if (deficit.has()) message += ", luminosity deficit " + percentage(deficit.value());
        log()->info(message);
    }

    // dust emission has converged if the absorbed primary or secondary luminosity is zero,
    if (Lp <= 0. || Ls <= 0.) return true;

    // or if the absorbed secondary luminosity is less than a given fraction of the absorbed primary luminosity,
    double maxFractionOfPrimary = _config->maxFractionOfPrimary();
    if (Ls / Lp < maxFractionOfPrimary)
    {
        log()->info("  --> absorbed secondary luminosity is " + percentage(Ls / Lp)
                    + " of absorbed primary luminosity (criterion " + percentage(maxFractionOfPrimary) + ")");
        return true;
    }

    // or, once the secondary change is available, if the mean luminosity deficit over the last w iterations
    // (if applicable) and the secondary change are sufficiently small
    if (!change.has())
    {
        int numMore = max(w + 1, 3) - n;
        log()->info("  --> the convergence criteria apply after " + std::to_string(numMore) + " more "
                    + (numMore == 1 ? "iteration" : "iterations"));
        return false;
    }
    bool converged = true;
    if (dustOnly)
    {
        // a missing value (which is unlikely) results in NaN, which fails the criterion
        double meanDeficit = 0.;
        for (int lag = 0; lag != w; ++lag) meanDeficit += deficit.value(lag);
        meanDeficit /= w;
        double maxDeficit = _config->maxLuminosityDeficit();
        log()->info("  --> mean luminosity deficit over " + iterations(w) + ": " + percentage(meanDeficit)
                    + " (criterion " + percentage(maxDeficit) + ")");
        converged &= abs(meanDeficit) <= maxDeficit;
    }
    double maxChange = _config->maxSecondaryChange();
    log()->info("  --> mean change of secondary luminosity over " + iterations(lag) + ": " + percentage(change.value())
                + " (criterion " + percentage(maxChange) + ")");
    converged &= change.value() <= maxChange;
    return converged;
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::reportImportedLuminosityOutsideGrid()
{
    if (!_config->hasMedium()) return;

    Box box = mediumSystem()->grid()->boundingBox();
    for (auto source : sourceSystem()->sources())
    {
        auto importedSource = dynamic_cast<const ImportedSource*>(source);
        if (!importedSource) continue;

        double fraction = importedSource->luminosityFractionOutside(box);
        if (fraction > infoImportedFractionOutsideGrid)
        {
            string message = StringUtils::toString(fraction * 100., 'f', 1) + "% of the luminosity of the "
                             + importedSource->type() + " imported from " + importedSource->filename()
                             + " is emitted by entities outside the bounding box of the spatial grid";
            if (fraction > warnImportedFractionOutsideGrid)
                log()->warning(message + "; check the positions and their units in the imported data");
            else
                log()->info(message);
        }
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::reportDustAbsorptionOutsideGrid(bool primary, bool record)
{
    if (!mediumSystem()->hasExactDustAbsorption()) return;

    double fraction = mediumSystem()->dustAbsorbedFractionOutsideGrid(primary);
    bool warn = fraction > maxFractionOutsideGrid;

    // in an iteration loop, record the fraction and warn only if the previous iteration did not
    if (record)
    {
        string description = string("fraction of absorbed ") + (primary ? "primary" : "secondary")
                             + " luminosity outside the radiation field grid";
        auto& series = _history->scalarSeries(this, primary ? PrimaryOutsideGrid : SecondaryOutsideGrid, 2,
                                              IterationHistory::Lifetime::Loop, description);
        if (series.has(1) && series.value(1) > maxFractionOutsideGrid) warn = false;
        series.set(fraction);
    }

    string message = string("Fraction of the dust-absorbed ") + (primary ? "primary" : "secondary")
                     + " luminosity outside the radiation field wavelength grid: "
                     + StringUtils::toString(fraction * 100., 'f', 2) + "%";
    if (warn)
        log()->warning(message + "; consider extending the radiation field wavelength grid");
    else
        log()->info(message);
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::runPrimaryEmissionIterations()
{
    // when this function is called
    //  - the number of photon packets and the primary source luminosity are guaranteed to be nonzero
    //  - the data structures to store the radiation field are guaranteed to exist

    // get the parallel engine
    auto parallel = find<ParallelFactory>()->parallelDistributed();

    // get the parameters controlling the dynamic state iteration
    double minNpp = max(1., _config->numPrimaryIterationPackets() * _config->primaryIterationInitialPacketsFraction());
    double maxNpp = max(1., _config->numPrimaryIterationPackets());
    double ramp = _config->primaryIterationPacketsRamp();
    double perCell = _config->primaryIterationPacketsPerCell();
    int minIters = _config->minPrimaryIterations();
    int maxIters = _config->maxPrimaryIterations();

    // track the previous iteration packet count to avoid redundant prepareForLaunch calls
    size_t prevNpp = 0;

    // loop over the dynamic state iterations
    _history->beginLoop(IterationHistory::Loop::Primary);
    int iter = 0;
    while (true)
    {
        ++iter;
        _history->beginIteration();

        // compute the ramped packet count, or the count scaled with the number of cells, and record it in the
        // iteration history; a ramped count must reach the full number before the loop can converge
        double rampedNpp = minNpp * std::pow(ramp, iter - 1);
        bool fullPackets = perCell > 0. || rampedNpp >= maxNpp;
        size_t Npp =
            perCell > 0. ? std::clamp(perCell * mediumSystem()->numCells(), minNpp, maxNpp) : min(maxNpp, rampedNpp);
        _history
            ->scalarSeries(this, NumPrimaryPackets, 1, IterationHistory::Lifetime::Loop,
                           "number of primary photon packets")
            .set(Npp);

        // prepare the source system for the appropriate number of packets
        if (Npp != prevNpp)
        {
            sourceSystem()->prepareForLaunch(Npp);
            prevNpp = Npp;
        }

        // perform the segment
        bool converged = true;
        {
            string segment = "primary emission iteration " + std::to_string(iter);
            TimeLogger logger(log(), segment);

            // clear the radiation field
            mediumSystem()->clearRadiationField(true);

            // launch photon packets
            initProgress(segment, Npp);
            parallel->call(Npp, [this](size_t i, size_t n) { performLifeCycle(i, n, true, false, true); });
            instrumentSystem()->flush();

            // wait for all processes to finish and synchronize the radiation field
            wait(segment);
            mediumSystem()->communicateRadiationField(true);
            reportDustAbsorptionOutsideGrid(true, true);

            // update the primary dynamic medium state and log convergence info
            converged = mediumSystem()->updatePrimaryDynamicMediumState();

            // perform the dynamic grid refinement step, if applicable
            converged &= mediumSystem()->updateDynamicRefinement(Npp);
        }

        // record the convergence status in the iteration history and notify the probe system
        _history->scalarSeries(this, LoopConverged, 1, IterationHistory::Lifetime::Loop, "loop converged")
            .set(converged ? 1. : 0.);
        probeSystem()->probePrimary(iter);

        // verify and log loop convergence
        if (logLoopConvergence(log(), converged, iter, minIters, maxIters, fullPackets)) break;
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::runSecondaryEmissionIterations()
{
    // when this function is called
    //  - the number of photon packets is guaranteed to be nonzero
    //  - the total luminosity of secondary sources may still be zero
    //  - the data structures to store the radiation field are guaranteed to exist

    // get the parallel engine
    auto parallel = find<ParallelFactory>()->parallelDistributed();

    // get the parameters controlling the dynamic secondary emission iteration
    size_t Npp = _config->numSecondaryIterationPackets();
    int minIters = _config->minSecondaryIterations();
    int maxIters = _config->maxSecondaryIterations();

    // determine whether the simulation has dust emission, in which case the medium system accumulates the
    // dust-absorbed luminosity per cell
    bool hasDustEmission = mediumSystem()->hasExactDustAbsorption();

    // loop over the secondary emission iterations
    _history->beginLoop(IterationHistory::Loop::Secondary);
    int iter = 0;
    while (true)
    {
        ++iter;
        _history->beginIteration();
        _history
            ->scalarSeries(this, NumSecondaryPackets, 1, IterationHistory::Lifetime::Loop,
                           "number of secondary photon packets")
            .set(Npp);

        bool converged = true;
        {
            string segment = "secondary emission iteration " + std::to_string(iter);
            TimeLogger logger(log(), segment);

            // clear the secondary radiation field
            mediumSystem()->clearRadiationField(false);

            // prepare the source system; terminate if secondary luminosity is zero (which would be very unusual)
            if (!_secondarySourceSystem->prepareForLaunch(Npp))
            {
                log()->warning(
                    "Skipping secondary emission iterations because the total luminosity of secondary sources is zero");
                return;
            }

            // record the dust luminosity about to be emitted, and partition the cells for the rebalance if needed
            // (in the first iteration, there is no secondary radiation field yet, so that nothing is rebalanced)
            double Lemitted = hasDustEmission ? totalLuminosity(mediumSystem()->totalDustAbsorbedLuminosity()) : 0.;
            bool rebalance = mediumSystem()->hasRebalancer();
            if (rebalance) mediumSystem()->beginRebalance();

            // launch photon packets
            initProgress(segment, Npp);
            parallel->call(Npp, [this](size_t i, size_t n) { performLifeCycle(i, n, false, false, true); });
            instrumentSystem()->flush();

            // wait for all processes to finish and synchronize the radiation field
            wait(segment);
            mediumSystem()->communicateRadiationField(false);
            reportDustAbsorptionOutsideGrid(false, true);

            // update secondary dynamic medium state and log convergence info
            converged &= mediumSystem()->updateSecondaryDynamicMediumState();

            // log dust emission convergence info, and rebalance the secondary radiation field if needed
            if (hasDustEmission) converged &= isDustEmissionConverged(Lemitted);
            if (rebalance) mediumSystem()->endRebalance();

            // perform the dynamic grid refinement step, if applicable
            converged &= mediumSystem()->updateDynamicRefinement(Npp);
        }

        // record the convergence status in the iteration history and notify the probe system
        _history->scalarSeries(this, LoopConverged, 1, IterationHistory::Lifetime::Loop, "loop converged")
            .set(converged ? 1. : 0.);
        probeSystem()->probeSecondary(iter);

        // verify and log loop convergence
        if (logLoopConvergence(log(), converged, iter, minIters, maxIters)) break;
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::runMergedEmissionIterations()
{
    // when this function is called
    //  - the number of photon packets and the primary source luminosity are guaranteed to be nonzero
    //  - the total luminosity of secondary sources may still be zero
    //  - the data structures to store the radiation field are guaranteed to exist

    // get the parallel engine
    auto parallel = find<ParallelFactory>()->parallelDistributed();

    // get the parameters controlling the merged iteration
    size_t Npp1 = _config->numPrimaryIterationPackets();
    size_t Npp2 = _config->numSecondaryIterationPackets();
    int minIters = _config->minSecondaryIterations();
    int maxIters = _config->maxSecondaryIterations();

    // determine whether the simulation has dust emission, in which case the medium system accumulates the
    // dust-absorbed luminosity per cell
    bool hasDustEmission = mediumSystem()->hasExactDustAbsorption();

    // prepare the primary source system for the appropriate number of packets
    sourceSystem()->prepareForLaunch(Npp1);

    // loop over the merged iterations
    _history->beginLoop(IterationHistory::Loop::Merged);
    int iter = 0;
    while (true)
    {
        ++iter;
        _history->beginIteration();
        _history
            ->scalarSeries(this, NumPrimaryPackets, 1, IterationHistory::Lifetime::Loop,
                           "number of primary photon packets")
            .set(Npp1);
        _history
            ->scalarSeries(this, NumSecondaryPackets, 1, IterationHistory::Lifetime::Loop,
                           "number of secondary photon packets")
            .set(Npp2);

        bool converged = true;
        {
            string segment = "merged primary and secondary emission iteration " + std::to_string(iter);
            string segment1 = "merged primary emission iteration " + std::to_string(iter);
            string segment2 = "merged secondary emission iteration " + std::to_string(iter);
            TimeLogger logger(log(), segment);

            // clear the primary radiation field; the secondary radiation field of the previous iteration remains in place
            mediumSystem()->clearRadiationField(true);

            // launch photon packets
            initProgress(segment1, Npp1);
            parallel->call(Npp1, [this](size_t i, size_t n) { performLifeCycle(i, n, true, false, true); });
            instrumentSystem()->flush();

            // wait for all processes to finish and synchronize the radiation field
            wait(segment1);
            mediumSystem()->communicateRadiationField(true);
            reportDustAbsorptionOutsideGrid(true, true);

            // update secondary dynamic medium state and log convergence info
            converged &= mediumSystem()->updateSecondaryDynamicMediumState();

            // clear the secondary radiation field
            mediumSystem()->clearRadiationField(false);

            // prepare the source system; terminate if secondary luminosity is zero (which would be very unusual)
            if (!_secondarySourceSystem->prepareForLaunch(Npp2))
            {
                log()->warning(
                    "Skipping merged emission iterations because the total luminosity of secondary sources is zero");
                return;
            }

            // record the dust luminosity about to be emitted, and partition the cells for the rebalance if needed
            // (in the first iteration, there is no secondary radiation field yet, so that nothing is rebalanced)
            double Lemitted = hasDustEmission ? totalLuminosity(mediumSystem()->totalDustAbsorbedLuminosity()) : 0.;
            bool rebalance = mediumSystem()->hasRebalancer();
            if (rebalance) mediumSystem()->beginRebalance();

            // launch photon packets
            initProgress(segment2, Npp2);
            parallel->call(Npp2, [this](size_t i, size_t n) { performLifeCycle(i, n, false, false, true); });
            instrumentSystem()->flush();

            // wait for all processes to finish and synchronize the radiation field
            wait(segment2);
            mediumSystem()->communicateRadiationField(false);
            reportDustAbsorptionOutsideGrid(false, true);

            // update the primary dynamic medium state and log convergence info
            converged &= mediumSystem()->updatePrimaryDynamicMediumState();

            // log dust emission convergence info, and rebalance the secondary radiation field if needed
            if (hasDustEmission) converged &= isDustEmissionConverged(Lemitted);
            if (rebalance) mediumSystem()->endRebalance();

            // perform the dynamic grid refinement step, if applicable
            converged &= mediumSystem()->updateDynamicRefinement(static_cast<double>(Npp1) + Npp2);
        }

        // record the convergence status in the iteration history and notify the probe system
        _history->scalarSeries(this, LoopConverged, 1, IterationHistory::Lifetime::Loop, "loop converged")
            .set(converged ? 1. : 0.);
        probeSystem()->probeSecondary(iter);

        // verify and log loop convergence
        if (logLoopConvergence(log(), converged, iter, minIters, maxIters)) break;
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::wait(const std::string& scope)
{
    if (ProcessManager::isMultiProc())
    {
        log()->info("Waiting for other processes to finish " + scope + "...");
        ProcessManager::wait();
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::initProgress(const string& segment, size_t numTotal)
{
    _segment = segment;

    log()->info("Launching " + StringUtils::toString(static_cast<double>(numTotal)) + " " + _segment
                + " photon packets");
    log()->infoSetElapsed(numTotal);
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::logProgress(size_t numDone)
{
    // log message if the minimum time has elapsed
    log()->infoIfElapsed("Launched " + _segment + " photon packets: ", numDone);
}

////////////////////////////////////////////////////////////////////

namespace
{
    // maximum number of photon packets processed between two invocations of infoIfElapsed()
    constexpr size_t logProgressChunkSize = 1000;
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::performLifeCycle(size_t firstIndex, size_t numIndices, bool primary, bool peel, bool store)
{
    PhotonPacket pp, ppp;

    // scratch space for the detection information of the instruments in a sight-line group during peel-off
    vector<PeelOffInstrument::Detection> detections(peel ? _instrumentSystem->instruments().size() : 0);

    // serve the escape instruments, if any, during the peel-off segments
    bool escape = peel && !_instrumentSystem->escapeInstruments().empty();

    // loop over the history indices, with interruptions for progress logging
    while (numIndices)
    {
        size_t currentChunkSize = min(logProgressChunkSize, numIndices);
        for (size_t historyIndex = firstIndex; historyIndex != firstIndex + currentChunkSize; ++historyIndex)
        {
            // launch a photon packet from the requested source
            if (primary)
                sourceSystem()->launch(&pp, historyIndex);
            else
                _secondarySourceSystem->launch(&pp, historyIndex);
            if (pp.luminosity() > 0)
            {
                if (peel) peelOffEmission(&pp, &ppp, detections);

                // without media, the packet escapes unattenuated; without forced scattering,
                // record the transparent contribution now because it cannot be recorded at escape
                if (escape)
                {
                    if (!_config->hasMedium())
                        detectEscape(&pp, 1., true);
                    else if (!_config->forceScattering())
                        detectEscape(&pp, 0., true);
                }

                // trace the packet through the media, if any
                if (_config->hasMedium())
                {
                    // --- forced scattering ---
                    if (_config->forceScattering())
                    {
                        double Lthreshold = pp.luminosity() / _config->minWeightReduction();
                        int minScattEvents = _config->minScattEvents();
                        while (true)
                        {
                            // calculate segments and optical depths for the complete path
                            if (_config->explicitAbsorption())
                                mediumSystem()->setScatteringAndAbsorptionOpticalDepths(&pp);
                            else
                                mediumSystem()->setExtinctionOpticalDepths(&pp);

                            // record the luminosity escaping along the complete path before the weight is adjusted
                            if (escape) detectEscape(&pp, exp(-pp.totalExtinctionOpticalDepth()), true);

                            // advance the packet
                            if (store) mediumSystem()->storeRadiationField(primary, &pp);
                            simulateForcedPropagation(&pp);

                            // if the packet's weight drops below the threshold, terminate it
                            if (pp.luminosity() <= 0
                                || (pp.luminosity() <= Lthreshold && pp.numScatt() >= minScattEvents))
                                break;

                            // process the scattering event
                            if (peel) peelOffScattering(&pp, &ppp, detections);
                            mediumSystem()->simulateScattering(random(), &pp);
                        }
                    }
                    // --- non-forced scattering ---
                    else
                    {
                        while (true)
                        {
                            // advance the packet (without storing the radiation field)
                            // if the interaction point is outside of the path, record its escape and terminate it
                            if (!simulateNonForcedPropagation(&pp))
                            {
                                if (escape)
                                {
                                    double escapeFraction =
                                        _config->explicitAbsorption() ? exp(-pp.interactionOpticalDepth()) : 1.;
                                    detectEscape(&pp, escapeFraction, false);
                                }
                                break;
                            }

                            // if the packet's weight drops to zero, terminate it
                            if (pp.luminosity() <= 0) break;

                            // process the scattering event
                            if (peel) peelOffScattering(&pp, &ppp, detections);
                            mediumSystem()->simulateScattering(random(), &pp);
                        }
                    }
                }
            }
        }

        // log progress
        logProgress(currentChunkSize);
        firstIndex += currentChunkSize;
        numIndices -= currentChunkSize;
    }
}

////////////////////////////////////////////////////////////////////

namespace
{
    // determines where each instrument in the specified group would detect a peel-off photon packet launched
    // from the specified position, stores the results in the specified array (in the order of the instruments
    // in the group), and returns true if at least one of the instruments would detect the photon packet
    bool locateForGroup(const vector<PeelOffInstrument*>& group, Position bfr,
                        vector<PeelOffInstrument::Detection>& detections)
    {
        bool detected = false;
        int numInstruments = group.size();
        for (int i = 0; i != numInstruments; ++i)
        {
            detections[i] = group[i]->locate(bfr);
            if (detections[i].pixel >= 0) detected = true;
        }
        return detected;
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::peelOffEmission(const PhotonPacket* pp, PhotonPacket* ppp,
                                           vector<PeelOffInstrument::Detection>& detections)
{
    Position bfr = pp->position();
    for (const auto& group : _instrumentSystem->peelOffGroups())
    {
        // skip the group if none of its instruments would detect a peel-off photon packet from this position
        if (!locateForGroup(group, bfr, detections)) continue;

        // launch the peel-off photon packet along the sight line of the group
        const PeelOffInstrument* instrument = group.front();
        const Direction bfkobs = instrument->bfkobs(bfr);
        ppp->launchEmissionPeelOff(pp, bfkobs);

        // if the photon packet is polarized, we have to rotate the Stokes vector into the frame of the instrument
        if (ppp->isPolarized())
        {
            ppp->rotateIntoPlane(bfkobs, instrument->bfky(bfr));
        }

        // have the peel-off photon packet detected by the instruments in the group
        detectPeelOff(group, detections, ppp);
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::detectEscape(const PhotonPacket* pp, double escapeFraction, bool includeTransparent)
{
    for (EscapeInstrument* instrument : _instrumentSystem->escapeInstruments())
        instrument->detectEscape(pp, escapeFraction, includeTransparent);
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::simulateForcedPropagation(PhotonPacket* pp)
{
    // get the total optical depth
    double taupath = pp->totalOpticalDepth();

    // if there is no extinction along the path, this photon packet cannot scatter, so terminate it right away
    if (taupath <= 0.)
    {
        pp->applyBias(0.);
        return;
    }

    // generate a random optical depth
    double xi = _config->pathLengthBias();
    double tau = 0.;
    if (xi == 0.)
    {
        tau = random()->exponCutoff(taupath);
    }
    else
    {
        tau = random()->uniform() < xi ? random()->uniform() * taupath : random()->exponCutoff(taupath);
        double p = -exp(-tau) / expm1(-taupath);
        double q = (1.0 - xi) * p + xi / taupath;
        double weight = p / q;
        pp->applyBias(weight);
    }

    // determine the physical position of the interaction point
    pp->findInteractionPoint(tau);

    // adjust the photon packet weight with the escape fraction and, depending on the type of photon cycle,
    // with either the scattered fraction or the cumulative absorption optical depth at the interaction point
    if (_config->explicitAbsorption())
    {
        double tauAbs = pp->interactionOpticalDepth();
        pp->applyBias(-expm1(-taupath) * exp(-tauAbs));
    }
    else
    {
        double albedo = mediumSystem()->albedoForScattering(pp);
        pp->applyBias(-expm1(-taupath) * albedo);
    }

    // advance the photon packet position to the interaction point, remembering the cell containing it
    pp->propagateToInteractionPoint();
}

////////////////////////////////////////////////////////////////////

bool MonteCarloSimulation::simulateNonForcedPropagation(PhotonPacket* pp)
{
    // generate a random interaction optical depth
    double tauinteract = random()->expon();

    if (_config->explicitAbsorption())
    {
        // find the physical interaction point corresponding to this scattering optical depth
        // and calculate the absorption optical depth at the interaction point;
        // if the interaction point is outside of the path, terminate the photon packet
        if (!mediumSystem()->setInteractionPointUsingScatteringAndAbsorption(pp, tauinteract)) return false;

        // get the cumulative absorption optical depth at the interaction point
        double tauAbs = pp->interactionOpticalDepth();

        // adjust the photon packet weight by the corresponding extinction (or stimulation, for negative optical depth)
        pp->applyBias(exp(-tauAbs));
    }
    else
    {
        // find the physical interaction point corresponding to this optical depth
        // if the interaction point is outside of the path, terminate the photon packet
        if (!mediumSystem()->setInteractionPointUsingExtinction(pp, tauinteract)) return false;

        // calculate the albedo for the cell containing the interaction point
        double albedo = mediumSystem()->albedoForScattering(pp);

        // adjust the photon packet weight by the albedo
        pp->applyBias(albedo);
    }

    // advance the photon packet position to the interaction point, remembering the cell containing it
    pp->propagateToInteractionPoint();
    return true;
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::peelOffScattering(PhotonPacket* pp, PhotonPacket* ppp,
                                             vector<PeelOffInstrument::Detection>& detections)
{
    // determine the perceived wavelength at the scattering location
    double lambda = mediumSystem()->perceivedWavelengthForScattering(pp);

    // determine the scattering opacity weight for each medium component;
    // abort if none of the media scatter this photon packet
    ShortArray wv;
    if (!mediumSystem()->weightsForScattering(wv, lambda, pp)) return;

    // now do the actual peel-off for each group of instruments with the same sight line
    Position bfr = pp->position();
    for (const auto& group : _instrumentSystem->peelOffGroups())
    {
        // skip the group if none of its instruments would detect a peel-off photon packet from this position
        if (!locateForGroup(group, bfr, detections)) continue;

        // get the direction towards the instruments and (for polarization only) their Y-axis orientation
        const PeelOffInstrument* instr = group.front();
        Direction bfkobs = instr->bfkobs(bfr);
        Direction bfky = _config->hasPolarization() ? instr->bfky(bfr) : Direction();

        if (_config->needIndividualPeelOff())
        {
            // if wavelengths may change, send a peel-off photon packet for each medium component
            int numMedia = wv.size();
            for (int h = 0; h != numMedia; ++h)
            {
                // skip media that don't scatter this photon packet
                if (wv[h] > 0.)
                {
                    // calculate peel-off for the current component and launch the peel-off photon packet
                    mediumSystem()->peelOffScattering(h, wv[h], lambda, bfkobs, bfky, pp, ppp);

                    // have the peel-off photon packet detected by the instruments in the group
                    detectPeelOff(group, detections, ppp);
                }
            }
        }
        else
        {
            // if wavelengths cannot change, send a consolidated peel-off photon packet for all medium components
            // (all media must either support polarization or not; combining these support levels is not allowed)
            mediumSystem()->peelOffScattering(wv, lambda, bfkobs, bfky, pp, ppp);

            // have the peel-off photon packet detected by the instruments in the group
            detectPeelOff(group, detections, ppp);
        }
    }
}

////////////////////////////////////////////////////////////////////

void MonteCarloSimulation::detectPeelOff(const vector<PeelOffInstrument*>& group,
                                         const vector<PeelOffInstrument::Detection>& detections,
                                         const PhotonPacket* ppp)
{
    // the extinction factor along the sight line, calculated only when needed (a negative value means not yet)
    double extinction = -1.;

    int numInstruments = group.size();
    for (int i = 0; i != numInstruments; ++i)
    {
        // skip the instrument if it does not record the photon packet's position or wavelength
        PeelOffInstrument* instrument = group[i];
        PeelOffInstrument::Detection detection = detections[i];
        if (detection.pixel < 0 || !instrument->recordsWavelength(ppp->wavelength())) continue;

        // calculate the extinction factor if this has not yet been done for this sight line;
        // the instruments in the group share the sight line, including the distance to the observer
        if (extinction < 0.)
        {
            extinction =
                _config->hasMedium() ? exp(-mediumSystem()->getExtinctionOpticalDepth(ppp, detection.distance)) : 1.;
        }

        // have the peel-off photon packet detected
        instrument->detect(ppp, detection, extinction);
    }
}

////////////////////////////////////////////////////////////////////
