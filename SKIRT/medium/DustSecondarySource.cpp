/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "DustSecondarySource.hpp"
#include "AngularDistributionInterface.hpp"
#include "Configuration.hpp"
#include "DisjointWavelengthGrid.hpp"
#include "Log.hpp"
#include "MediumSystem.hpp"
#include "NR.hpp"
#include "Parallel.hpp"
#include "ParallelFactory.hpp"
#include "PhotonPacket.hpp"
#include "PolarizationProfileInterface.hpp"
#include "ProcessManager.hpp"
#include "Random.hpp"
#include "StringUtils.hpp"
#include "Units.hpp"
#include "VelocityInterface.hpp"
#include "WavelengthDistribution.hpp"

////////////////////////////////////////////////////////////////////

double DustSecondarySource::prepareLuminosities()
{
    // start a new launch preparation, so that the per-thread caches discard any outdated information
    beginPreparation();

    // cache some pointers for later use
    _config = find<Configuration>();
    _ms = find<MediumSystem>();
    _random = find<Random>();

    int numCells = _ms->numCells();

    // --------- luminosities 1 ---------

    // obtain the absorbed (and thus to be emitted) dust luminosity for each spatial cell; the medium system
    // accumulates these values while tracing photon packets, and they are identical on all processes
    _Lv.resize(numCells);
    for (int m = 0; m != numCells; ++m) _Lv[m] = _ms->dustLuminosity(m);

    // --------- library mapping ---------

    // obtain the spatial cell library mapping (from cell indices to library entry indices);
    // pass the cell luminosities to the library so it can avoid mapping zero-luminosity cells
    _nv = _config->cellLibrary()->mapping(_Lv);

    // construct a list of spatial cell indices sorted so that cells belonging to the same entry are consecutive
    _mv.resize(numCells);
    for (int m = 0; m != numCells; ++m) _mv[m] = m;
    std::sort(begin(_mv), end(_mv), [this](int m1, int m2) { return _nv[m1] < _nv[m2]; });

    // --------- luminosities 2 ---------

    // force cells that have not been mapped by the library to zero luminosity
    // so that we won't launch photon packets for these cells
    for (int m = 0; m != numCells; ++m)
        if (_nv[m] < 0) _Lv[m] = 0.;

    // calculate  the total luminosity, and normalize the individual luminosities to unity
    // (if the total luminosity is zero, leave the individual luminosities at zero as well)
    double L = _Lv.sum();
    if (L > 0.) _Lv /= L;

    // --------- logging ---------

    auto log = find<Log>();
    auto units = find<Units>();

    // luminosity and spatial cells
    int emittingCells = 0;  // number of nonzero luminosity cells
    for (int m = 0; m != numCells; ++m)
        if (_Lv[m] > 0.) emittingCells++;
    log->info("Dust luminosity: " + StringUtils::toString(units->obolluminosity(L), 'g') + " "
              + units->ubolluminosity());
    log->info("  Emitting from " + std::to_string(emittingCells) + " out of " + std::to_string(numCells)
              + " spatial cells");

    // library entries
    int numEntries = _config->cellLibrary()->numEntries();
    vector<int> mapped(numEntries);  // number of cells mapped to each library entry
    for (int m = 0; m != numCells; ++m)
        if (_nv[m] >= 0) mapped[_nv[m]]++;

    // determine the range of consecutive cells for each library entry; any cells that have not been mapped come first
    _pv.resize(numEntries + 1);
    _pv[0] = numCells - std::accumulate(mapped.cbegin(), mapped.cend(), 0);
    for (int n = 0; n != numEntries; ++n) _pv[n + 1] = _pv[n] + mapped[n];

    int usedEntries = 0;     // number of library entries that have at least one mapped cell
    int maxMappedCells = 0;  // largest number of cells mapped to a library entry
    int totMappedCells = 0;  // total number of cells mapped to a library entry
    for (int n = 0; n != numEntries; ++n)
    {
        if (mapped[n] > 0)
        {
            usedEntries++;
            maxMappedCells = max(mapped[n], maxMappedCells);
            totMappedCells += mapped[n];
        }
    }

    if (numEntries != numCells || totMappedCells != numCells || numEntries != usedEntries || maxMappedCells != 1)
    {
        log->info("  Using " + std::to_string(usedEntries) + " out of " + std::to_string(numEntries)
                  + " library entries");
        log->info("  Largest number of cells per library entry: " + std::to_string(maxMappedCells));
        log->info("  Average number of cells per (used) library entry: "
                  + StringUtils::toString(static_cast<double>(totMappedCells) / usedEntries, 'f', 1));
    }

    // return the total luminosity
    return L;
}

////////////////////////////////////////////////////////////////////

void DustSecondarySource::preparePacketMap(size_t firstIndex, size_t numIndices)
{
    int numCells = _ms->numCells();

    // --------- weights ---------

    // determine a uniform weight for each cell with non-negligible emission, and normalize to unity
    // (if no cell has any emission, leave the weights at zero as well)
    Array wv(numCells);
    for (int m = 0; m != numCells; ++m) wv[m] = _Lv[m] > 0 ? 1. : 0.;
    double wvsum = wv.sum();
    if (wvsum > 0.) wv /= wvsum;

    // calculate the final, composite-biased launch weight for each cell, normalized to unity
    double xi = _config->secondarySpatialBias();
    _Wv = (1 - xi) * _Lv + xi * wv;

    // determine the first history index for each cell, using the adjusted cell ordering so that
    // all photon packets for a given library entry are launched consecutively
    _Iv.resize(numCells + 1);
    _Iv[0] = firstIndex;
    double W = 0.;
    for (int p = 1; p != numCells; ++p)
    {
        // track the cumulative normalized weight as a floating point number
        // and limit the index to firstIndex+numIndices to avoid issues with rounding errors
        W += _Wv[_mv[p - 1]];
        _Iv[p] = firstIndex + min(numIndices, static_cast<size_t>(std::round(W * numIndices)));
    }
    _Iv[numCells] = firstIndex + numIndices;

    // --------- spectra ---------

    precalculateEmissivitySpectra();
}

////////////////////////////////////////////////////////////////////

vector<Array> DustSecondarySource::emissivitySpectra(int n) const
{
    // if the spectra have not been calculated in advance, do it now
    if (_sv.empty() || _sv[n] < 0) return calculateEmissivitySpectra(n);

    // otherwise copy the spectra from the table; there is a single spectrum if there is a single cell
    size_t numWavelengths = _evv.size(1);
    size_t numSpectra = _pv[n + 1] - _pv[n] == 1 ? 1 : _ms->dustMediumIndices().size();
    vector<Array> evv(numSpectra, Array(numWavelengths));
    for (size_t s = 0; s != numSpectra; ++s)
        for (size_t ell = 0; ell != numWavelengths; ++ell) evv[s][ell] = _evv(_sv[n] + s, ell);
    return evv;
}

////////////////////////////////////////////////////////////////////

vector<Array> DustSecondarySource::calculateEmissivitySpectra(int n) const
{
    // get the range of cells mapped to this library entry; the entry has at least one cell
    int firstp = _pv[n];
    int numMappedCells = _pv[n + 1] - firstp;
    int m = _mv[firstp];

    // if only a single cell maps to the library entry, we can simply calculate its emission
    if (numMappedCells == 1) return {_ms->dustEmissionSpectrum(m)};

    // if multiple cells map to the library entry, we use the average radiation field for these cells
    Array Jv = _ms->meanIntensity(m);
    for (int i = 1; i != numMappedCells; ++i) Jv += _ms->meanIntensity(_mv[firstp + i]);
    Jv /= numMappedCells;

    // calculate the emissivity spectrum for each dust medium, assuming that there are no variable dust mixes
    vector<Array> evv;
    for (int h : _ms->dustMediumIndices()) evv.push_back(_ms->mix(m, h)->emissivity(Jv));
    return evv;
}

////////////////////////////////////////////////////////////////////

namespace
{
    // the maximum number of emissivity values to be calculated in advance, corresponding to 80 MB of memory
    constexpr size_t maxStoredValues = 10 * 1000 * 1000;

    // the maximum number of library entries processed between two invocations of infoIfElapsed()
    constexpr size_t logProgressChunkSize = 10;
}

////////////////////////////////////////////////////////////////////

void DustSecondarySource::precalculateEmissivitySpectra()
{
    // forget the spectra for an earlier launch preparation
    _sv.clear();
    _evv.resize(0, 0);

    // determine the library entries for which photon packets will be launched, and the number of spectra needed
    int numEntries = static_cast<int>(_pv.size()) - 1;
    size_t numDustMedia = _ms->dustMediumIndices().size();
    vector<int> nv;
    size_t numSpectra = 0;
    for (int n = 0; n != numEntries; ++n)
    {
        if (_Iv[_pv[n + 1]] != _Iv[_pv[n]])
        {
            nv.push_back(n);
            numSpectra += _pv[n + 1] - _pv[n] == 1 ? 1 : numDustMedia;
        }
    }

    // if there are no spectra, or if storing them would require too much memory, we're done
    size_t numWavelengths = _config->dustEmissionWLG()->extlambdav().size();
    if (!numSpectra || numSpectra * numWavelengths > maxStoredValues) return;

    // assign an index range in the table of spectra to each library entry
    _evv.resize(numSpectra, numWavelengths);
    _sv.assign(numEntries, -1);
    int nextSpectrum = 0;
    for (int n : nv)
    {
        _sv[n] = nextSpectrum;
        nextSpectrum += _pv[n + 1] - _pv[n] == 1 ? 1 : numDustMedia;
    }

    // calculate the spectra
    auto log = find<Log>();
    log->info("  Calculating emission spectra for " + std::to_string(nv.size()) + " library entries...");
    log->infoSetElapsed(nv.size());
    find<ParallelFactory>()->parallelDistributed()->call(
        nv.size(), [this, log, numWavelengths, &nv](size_t firstIndex, size_t numIndices) {
            while (numIndices)
            {
                size_t currentChunkSize = min(logProgressChunkSize, numIndices);
                for (size_t i = firstIndex; i != firstIndex + currentChunkSize; ++i)
                {
                    int s = _sv[nv[i]];
                    for (const Array& ev : calculateEmissivitySpectra(nv[i]))
                    {
                        for (size_t ell = 0; ell != numWavelengths; ++ell) _evv(s, ell) = ev[ell];
                        s++;
                    }
                }
                log->infoIfElapsed("  Calculated emission spectra: ", currentChunkSize);
                firstIndex += currentChunkSize;
                numIndices -= currentChunkSize;
            }
        });
    ProcessManager::sumToAll(_evv.data());
}

////////////////////////////////////////////////////////////////////

namespace
{
    // An instance of this class obtains and/or calculates the information needed to launch photon packets
    // from the dust in a given cell in the spatial grid, and remembers the information for fast retrieval.
    // This information includes the normalized regular and cumulative dust emission spectra, calculated from
    // the emissivity spectra for the corresponding library entry as provided by the secondary source, and
    // the average bulk velocity of the material in the cell, obtained from the medium system.
    class DustCellEmission : public VelocityInterface
    {
    private:
        // information initialized during the first call to calculateIfNeeded() for a given launch preparation
        size_t _preparation{0};      // the launch preparation number of the source
        MediumSystem* _ms{nullptr};  // the medium system
        Array _wavelengthGrid;       // the dust emission wavelength grid
        Range _wavelengthRange;      // the range of the dust emission wavelength grid
        vector<int> _hv;             // a list of the media indices for the media containing dust

        // information on a particular spatial cell, initialized by calculateIfNeeded()
        int _m{-1};                // spatial cell index
        int _n{-1};                // library entry index
        vector<Array> _evv;        // emissivity spectra for the library entry
        Array _lambdav, _pv, _Pv;  // normalized emission spectrum
        Vec _bfv;                  // bulk velocity

    public:
        // instances of this class are allocated in thread-local storage, which means that the constructor is
        // invoked under the hood for each new execution thread; hence it does trivial initialization only
        DustCellEmission() {}

        // calculates the emission information for the given cell if it is different from what's already stored
        //   m:  spatial cell index
        //   n:  library entry index
        //   source: the secondary source, which provides the emissivity spectra for the library entry
        //   ms: medium system
        //   config: configuration object
        //   preparation: the launch preparation number of the source
        void calculateIfNeeded(int m, int n, const DustSecondarySource* source, MediumSystem* ms, Configuration* config,
                               size_t preparation)
        {
            // when called for the first time for a given launch preparation, cache some info; the information on
            // the cells is never reused from an earlier preparation, because the radiation field or even the number
            // of cells may have changed since
            if (_preparation != preparation)
            {
                _preparation = preparation;
                _m = -1;
                _n = -1;
                _ms = ms;
                auto wavelengthGrid = config->dustEmissionWLG();
                _wavelengthGrid = wavelengthGrid->extlambdav();
                _wavelengthRange = wavelengthGrid->wavelengthRange();
                _hv = ms->dustMediumIndices();
            }

            // if this photon packet is launched from the same cell as the previous one, we don't need to do anything
            if (m == _m) return;

            // remember the new cell index
            _m = m;

            // if this new cell maps to a new library entry, get the emissivity spectra for the entry
            bool newEntry = n != _n;
            if (newEntry)
            {
                _n = n;
                _evv = source->emissivitySpectra(n);
            }

            // if there is a single emissivity spectrum, either because a single cell maps to the library entry or
            // because there is a single dust medium, we can use the same emission spectrum for all cells mapped to the
            // entry; in the latter case, the cells differ only in dust density, which is irrelevant because the
            // emission spectrum is normalized anyway
            if (_evv.size() == 1)
            {
                if (newEntry) calculateNormalizedSpectrum(_evv[0]);
            }

            // otherwise, we need to accumulate the emissivity spectra for all dust media, weighted by the densities in
            // this cell
            else
            {
                Array ev(_wavelengthGrid.size());
                for (size_t i = 0; i != _hv.size(); ++i) ev += _ms->numberDensity(m, _hv[i]) * _evv[i];
                calculateNormalizedSpectrum(ev);
            }

            // remember the average bulk velocity for this cell
            _bfv = ms->bulkVelocity(m);
        }

    private:
        // calculate the normalized plain and cumulative distributions for the specified emissivity spectrum,
        // and store the result in the data members _lambdav, _pv, _Pv
        void calculateNormalizedSpectrum(const Array& ev)
        {
            NR::cdf<NR::interpolateLogLog>(_lambdav, _pv, _Pv, _wavelengthGrid, ev, _wavelengthRange);
        }

    public:
        // returns a random wavelength generated from the spectral distribution
        double generateWavelength(Random* random) const { return random->cdfLogLog(_lambdav, _pv, _Pv); }

        // returns the normalized specific luminosity for the given wavelength
        double specificLuminosity(double lambda) const
        {
            return NR::value<NR::interpolateLogLog>(lambda, _lambdav, _pv);
        }

        Vec velocity() const override { return _bfv; }
    };

    // An instance of this class obtains the information needed to determine angular distribution probabilities
    // and polarization components for photon packets emitted from the dust in a given cell in the spatial grid,
    // and remembers some information for fast retrieval. It is actually used only when there are spheroidal
    // dust grains in the simulation.
    class DustCellPolarizedEmission : public AngularDistributionInterface, public PolarizationProfileInterface
    {
    private:
        // information initialized during the first call to calculateIfNeeded() for a given launch preparation
        size_t _preparation{0};      // the launch preparation number of the source
        MediumSystem* _ms{nullptr};  // the medium system
        vector<int> _hv;             // a list of the media indices for the media containing dust

        // information on a particular spatial cell, initialized by calculateIfNeeded()
        int _m{-1};              // spatial cell index
        Direction _B_direction;  // direction of the magnetic field

        // information on a particular photon packet, initialized by calculateIfNeeded()
        double _lambda{-1.};  // wavelength of the photon packet

    public:
        // instances of this class are allocated in thread-local storage, which means that the constructor is
        // invoked under the hood for each new execution thread; hence it does trivial initialization only
        DustCellPolarizedEmission() {}

        // calculates the emission information for the given cell and photon packet wavelength
        // if it is different from what's already stored
        void calculateIfNeeded(int m, MediumSystem* ms, double lambda, size_t preparation)
        {
            // always remember the photon packet wavelength
            _lambda = lambda;

            // when called for the first time for a given launch preparation, cache some info
            if (_preparation != preparation)
            {
                _preparation = preparation;
                _m = -1;
                _ms = ms;
                _hv = ms->dustMediumIndices();
            }

            // if this packet is launched from the same cell as the previous one, we don't need to do anything else
            if (m == _m) return;

            // remember the new cell index and map to the other indices
            _m = m;

            // normalize the magnetic field direction
            _B_direction.set(_ms->magneticField(_m), true);
        }

        // this AngularDistributionInterface implementation returns the probability for the given direction
        double probabilityForDirection(Direction bfk) const override
        {
            // get the zenith angle of the direction
            // this is the angle between the magnetic field direction (z axis of the reference frame)
            // and the direction
            const double theta = std::acos(Vec::dot(_B_direction, bfk));

            // compute
            //   - Qabstheta: the absorption coefficient for the direction
            //   - Qabstot: the angular averaged absorption coefficient
            double Qabstheta = 0.;
            double Qabstot = 0.;
            // we need to sum over all dust species
            for (int h : _hv)
            {
                const Array& thetas = _ms->mix(_m, h)->thetaGrid();
                const Array& Qabs = _ms->mix(_m, h)->sectionsAbs(_lambda);
                Qabstheta += _ms->numberDensity(_m, h) * NR::value<NR::interpolateLinLin>(theta, thetas, Qabs);
                Qabstot += _ms->numberDensity(_m, h) * _ms->mix(_m, h)->sectionAbs(_lambda);
            }
            // the probability for this direction is the ratio of the two values
            return Qabstheta / Qabstot;
        }

        // generate a random direction based on the anisotropic emission profile
        Direction generateDirection(Random* random) const
        {
            // first generate a random azimuth angle
            const double phi = 2. * M_PI * random->uniform();

            // now generate a random zenith angle
            // first, compute the cumulative distribution for a photon at the given wavelength
            // create empty PDF and CDF arrays with the same size as the zenith angle grid
            const Array& thetas = _ms->mix(_m, _hv[0])->thetaGrid();
            Array pdf(thetas.size()), cdf(thetas.size());
            // add the distributions for the different components
            for (int h : _hv)
            {
                const Array& Qabs = _ms->mix(_m, h)->sectionsAbs(_lambda);
                pdf += _ms->numberDensity(_m, h) * Qabs;
            }
            // the CDF is computed from the PDF by integration
            // since this is an integration is spherical coordinates, we need to
            // multiply the PDF with the volume element sin(theta)
            for (size_t i = 0; i < thetas.size(); ++i)
            {
                pdf[i] *= std::sin(thetas[i]);
            }
            // convert to the CDF
            // note that we use the midpoint of each bin as integration point
            // and omit the common factors from the integration
            for (size_t i = 1; i < thetas.size(); ++i)
            {
                cdf[i] = cdf[i - 1] + pdf[i - 1] + pdf[i];
            }
            // normalize the CDF
            for (size_t i = 0; i < thetas.size(); ++i)
            {
                cdf[i] /= cdf[thetas.size() - 1];
            }
            // draw a random zenith angle from the CDF
            const double theta = random->cdfLinLin(thetas, cdf);

            // generate a random direction
            const Direction krand(theta, phi);

            // The random direction is defined in a frame that has the B direction
            // as z-axis (the x and y axis can be chosen arbitrarily because of the
            // symmetry in phi)
            // We need to (passively) rotate the random direction to the lab frame
            // where the z-axis is the actual z-axis
            // This corresponds to a rotation over -beta degrees along an axis
            // that is perpendicular to the plane through the B direction and the
            // z-axis, where beta is the angle between the B direction and the
            // z-axis
            // Note that in this case, it does not matter whether we rotate over
            // beta or -beta degrees, since the difference between these two is
            // simply a rotation over 180 degrees in phi, and we still sample a
            // uniform distribution in phi.
            // If the angle is small enough, we simply assume that B already lies
            // along the z-axis and return immediately.
            const double cosbeta = _B_direction.z();
            if (fabs(cosbeta) < 0.99999)
            {
                // B is not the z-axis. Compute beta and sin(beta)
                const double beta = std::acos(cosbeta);
                const double sinbeta = std::sin(beta);
                // compute the direction of the rotation axis, z x B
                const Direction n(Vec::cross(Vec(0., 0., 1.), _B_direction), true);
                // now use Rodrigues' rotation formula to carry out the rotation
                return Direction(
                    krand * cosbeta + Vec::cross(n, krand) * sinbeta + n * Vec::dot(n, krand) * (1. - cosbeta), false);
            }
            else
            {
                return krand;
            }
        }

        // this PolarizationProfileInterface implementation returns the Stokes vector for the given emission direction
        StokesVector polarizationForDirection(Direction bfk) const override
        {
            // get the zenith angle of the direction
            // this is the angle between the magnetic field direction (z axis of the reference frame)
            // and the direction
            const double theta = std::acos(Vec::dot(_B_direction, bfk));

            // we sum over all dust species
            double Qabsval = 0.;
            double Qabspolval = 0.;
            for (int h : _hv)
            {
                const Array& thetas = _ms->mix(_m, h)->thetaGrid();
                const Array& Qabs = _ms->mix(_m, h)->sectionsAbs(_lambda);
                const Array& Qabspol = _ms->mix(_m, h)->sectionsAbspol(_lambda);
                Qabsval += _ms->numberDensity(_m, h) * NR::value<NR::interpolateLinLin>(theta, thetas, Qabs);
                Qabspolval += _ms->numberDensity(_m, h) * NR::value<NR::interpolateLinLin>(theta, thetas, Qabspol);
            }
            // the reference direction is any direction perpendicular to the
            // propagation direction and the magnetic field direction
            return StokesVector(Qabsval, Qabspolval, 0., 0., Direction(Vec::cross(bfk, _B_direction), true));
        }
    };

    // setup instances of the above classes to cache dust emission information for each parallel execution thread
    thread_local DustCellEmission t_dustcell;
    thread_local DustCellPolarizedEmission t_dustcellpol;
}

////////////////////////////////////////////////////////////////////

void DustSecondarySource::launch(PhotonPacket* pp, size_t historyIndex, double L) const
{
    // select the spatial cell from which to launch based on the history index of this photon packet
    auto p = std::upper_bound(_Iv.cbegin(), _Iv.cend(), historyIndex) - _Iv.cbegin() - 1;
    int m = _mv[p];

    // calculate the weight related to biased source selection
    // (if the cell has zero launch weight, its luminosity must be zero as well, so the result is zero)
    double ws = _Wv[m] > 0. ? _Lv[m] / _Wv[m] : 0.;

    // calculate the emission spectrum and bulk velocity for this cell, if not already available
    t_dustcell.calculateIfNeeded(m, _nv[m], this, _ms, _config, preparation());

    // generate a random wavelength from the emission spectrum for the cell and/or from the bias distribution
    double lambda, w;
    {
        double xi = _config->dustEmissionWavelengthBias();
        if (!xi)
        {
            // no biasing -- simply use the intrinsic spectral distribution
            lambda = t_dustcell.generateWavelength(_random);
            w = 1.;
        }
        else
        {
            // biasing -- use one or the other distribution
            if (_random->uniform() > xi)
                lambda = t_dustcell.generateWavelength(_random);
            else
                lambda = _config->dustEmissionWavelengthBiasDistribution()->generateWavelength();

            // calculate the compensating weight factor
            double s = t_dustcell.specificLuminosity(lambda);
            if (!s)
            {
                // if the wavelength can't occur in the intrinsic distribution,
                // the weight factor is zero regardless of the probability in the bias distribution
                // (handling this separately also avoids NaNs in the pathological case s=b=0)
                w = 0.;
            }
            else
            {
                // regular composite bias weight
                double b = _config->dustEmissionWavelengthBiasDistribution()->probability(lambda);
                w = s / ((1 - xi) * s + xi * b);
            }
        }
    }

    // generate a random position in this spatial cell
    Position bfr = _ms->grid()->randomPositionInCell(m);

    // provide a redshift interface for the appropriate velocity, if it is nonzero
    VelocityInterface* bvi = t_dustcell.velocity().isNull() ? nullptr : &t_dustcell;

    // provide a polarization interface for polarized emission, if applicable
    // generate a random emission direction
    DustCellPolarizedEmission* dpe = nullptr;
    Direction bfk;
    if (_config->hasSpheroidalPolarization())
    {
        t_dustcellpol.calculateIfNeeded(m, _ms, lambda, preparation());
        dpe = &t_dustcellpol;
        bfk = t_dustcellpol.generateDirection(_random);
    }
    else
    {
        bfk = _random->direction();
    }

    // launch the photon packet
    pp->launch(historyIndex, lambda, L * ws * w, bfr, bfk, bvi, dpe, dpe);

    // remember the spatial cell containing the launch position, so that the path need not search for it
    pp->setInitialCellIndex(m);

    // remember the emission cell for the self-heating rebalance, if any
    pp->setEmissionCell(m);
}

////////////////////////////////////////////////////////////////////
