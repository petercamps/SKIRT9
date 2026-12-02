/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "XRayIonicGasMix.hpp"
#include "AtomUtils.hpp"
#include "ComptonPhaseFunction.hpp"
#include "Configuration.hpp"
#include "Constants.hpp"
#include "DipolePhaseFunction.hpp"
#include "ElectronScatteringHelper.hpp"
#include "FatalError.hpp"
#include "FilePaths.hpp"
#include "Log.hpp"
#include "LyUtils.hpp"
#include "MaterialState.hpp"
#include "NR.hpp"
#include "PhotonPacket.hpp"
#include "Random.hpp"
#include "Range.hpp"
#include "StoredTable.hpp"
#include "StringUtils.hpp"
#include "TextInFile.hpp"
#include "VoigtProfile.hpp"
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

////////////////////////////////////////////////////////////////////

namespace
{
    // ---- hardcoded configuration constants ----

    constexpr int numAtoms = 30;  // maximum atomic number used in this class

    // ---- common helper resources----

    // convert photon energy in eV to and from wavelength in m (same conversion in both directions)
    constexpr double wavelengthToFromEnergy(double x)
    {
        constexpr double front = Constants::h() * Constants::c() / Constants::Qelectron();
        return front / x;
    }

    // calculate the Voigt a parameter
    constexpr double voigtA(double lamGamma, double vth)
    {
        return lamGamma / (4. * M_PI * vth * M_SQRT2);
    }

    // wavelength range over which our cross sections may be nonzero
    constexpr Range nonZeroRange(wavelengthToFromEnergy(500e3), wavelengthToFromEnergy(4.3));

    // number of wavelengths per dex in high-resolution grid
    constexpr size_t numWavelengthsPerDex = 2500;

    // Return the dipole fraction of the angular redistribution matrix for an
    // electric-dipole transition J_l -> J_u.
    //
    // Following Hamilton (1947), the E1 redistribution matrix is written as a
    // weighted sum of the monopole and dipole terms. Here E1 and E2
    // denote the corresponding Hamilton coefficients for the given Delta J.
    // The returned value, E2 / (E1 + E2), is therefore the fraction of the
    // dipole component.
    constexpr double dipoleFractionFromJ(double lowerJ, double upperJ)
    {
        const double j = lowerJ;
        const double deltaJ = upperJ - lowerJ;

        double E1 = 0.0;
        double E2 = 0.0;

        if (deltaJ == 1)  // 1
        {
            E1 = 0.1 * 3.0 * j * (6.0 * j + 7.0) / ((j + 1.0) * (2.0 * j + 1.0));
            E2 = 0.1 * (2.0 * j + 5.0) * (j + 2.0) / ((j + 1.0) * (2.0 * j + 1.0));
        }
        else if (deltaJ == 0)  // 0
        {
            E1 = 0.1 * 3.0 * (2.0 * j * j + 2.0 * j + 1.0) / (j * (j + 1.0));
            E2 = 0.1 * (2.0 * j - 1.0) * (2.0 * j + 3.0) / (j * (j + 1.0));
        }
        else if (deltaJ == -1)  // -1
        {
            E1 = 0.1 * 3.0 * (j + 1.0) * (6.0 * j - 1.0) / (j * (2.0 * j + 1.0));
            E2 = 0.1 * (2.0 * j - 3.0) * (j - 1.0) / (j * (2.0 * j + 1.0));
        }
        else
        {
            E1 = 1.0;
            E2 = 0.0;
        }

        double sum = E1 + E2;
        if (sum <= 0.0) throw FATALERROR("Invalid monopole/dipole weights");

        double f = E2 / sum;
        if (f < 0.0 || f > 1.0) throw FATALERROR("Invalid dipole fraction");

        return f;
    }

    // resource data for photo-absorption
    struct PhotoAbsorbResource
    {
        PhotoAbsorbResource(const Array& a)
            : Z(a[0]), N(a[1]), n(a[2]), l(a[3]), Eth(a[4]), E0(a[5]), sigma0(a[6]), ya(a[7]), P(a[8]), yw(a[9])
        {}

        int ionIndex{-1};                    // index of the ion in the user-specified ion list
        int Z;                               // atomic number
        int N;                               // number of electrons
        int n;                               // principal quantum number of the shell
        int l;                               // orbital quantum number of the subshell
        double Eth;                          // subshell ionization threshold energy (eV)
        double E0;                           // fit parameter (eV)
        double sigma0;                       // fit parameter (Mb = 10^-22 m^2)
        double ya;                           // fit parameter (1)
        double P;                            // fit parameter (1)
        double yw;                           // fit parameter (1)
        static constexpr double Emax = 5e5;  // maximum energy for validity of the formula (eV)

        double Es{0.};        // thermal energy dispersion at the threshold energy (eV); set after construction
        double sigmamax{0.};  // cross section at the threshold energy plus 2*Es (m2); set after construction

        // return photo-absorption cross section in m2 for given energy in eV and cross section parameters,
        // without taking into account thermal dispersion
        double photoAbsorbSection(double E) const
        {
            if (E < Eth || E >= Emax) return 0.;

            double x = E / E0;
            double y = x;
            double xm1 = x - 1.;
            double Q = 5.5 + l - 0.5 * P;
            double F = (xm1 * xm1 + yw * yw) * std::pow(y, -Q) * std::pow(1. + std::sqrt(y / ya), -P);
            return 1e-22 * sigma0 * F;  // from Mb to m2
        }

        // return photo-absorption cross section in m2 for given energy in eV and cross section parameters,
        // approximating thermal dispersion by replacing the steep threshold transition by a sigmoid
        // error function with given parameters (dispersion and maximum value)
        double photoAbsorbThermalSection(double E) const
        {
            if (E <= Eth - 2. * Es) return 0.;
            if (E >= Eth + 2. * Es) return photoAbsorbSection(E);
            return sigmamax * (0.5 + 0.5 * std::erf((E - Eth) / Es));
        }
    };

    // resource data for fluorescence
    struct FluorescenceResource
    {
        FluorescenceResource(const Array& a) : Z(a[0]), N(a[1]), n(a[2]), l(a[3]), omega(a[4]), E(a[5]), W(a[6]) {}

        int paIndex{-1};  // index of the photo-absorption transition
        int Z;            // atomic number
        int N;            // number of electrons
        int n;            // principal quantum number of the shell with the hole
        int l;            // orbital quantum number of the subshell with the hole
        double omega;     // fluorescence yield (1)
        double E;         // (central) energy of the emitted photon (eV)
        double W;         // FWHM of the Lorentz shape for the emitted photon (eV), or zero
    };

    // resource data for line transitions
    struct LineResource
    {
        LineResource(const Array& a)
            : Z(a[0]), N(a[1]), lineIndex(a[2]), lowerJ(a[3]), upperJ(a[4]), lam(a[5]), A(a[6]), lamGamma(a[7])
        {}

        int ionIndex{-1};        // index of the corresponding ion in the user-specified ion list
        double scatterProb{-1};  // total probability that resonant absorption leads to re-emission

        int Z;            // atomic number
        int N;            // number of electrons
        int lineIndex;    // line index used to identify this transition
        double lowerJ;    // total angular momentum of the lower level
        double upperJ;    // total angular momentum of the upper level
        double lam;       // transition wavelength (m)
        double A;         // Einstein A coefficient (1/s)
        double lamGamma;  // lambda times natural line width (m)

        double section(double lambda, double vth) const
        {
            double a = voigtA(lamGamma, vth);
            double g = (2.0 * upperJ + 1.0) / (2.0 * lowerJ + 1.0);
            return LyUtils::section(lambda, lam, vth * M_SQRT2, A, a, g);
        }
    };

    // resource data for resonant-scattering branching probabilities
    struct BranchResource
    {
        BranchResource(const Array& a) : Z(a[0]), N(a[1]), upperIndex(a[2]), lowerIndex(a[3]), prob(a[4]) {}

        int ionIndex{-1};  // index of the corresponding ion in the user-specified ion list

        int Z;           // atomic number
        int N;           // number of electrons
        int upperIndex;  // index of the absorbed transition
        int lowerIndex;  // index of the emitted transition after branching
        double prob;     // branching probability from the upper transition to the lower transition
    };

    // This function loads data from a resource file, only keeping the required data for the present ions.
    // The data is loaded into a vector of structs of type S that can be constructed from an array with C elements,
    // i.e. C columns.
    // The first two columns of the data must always be the ion parameters Z and N.
    // The function uses an set of unique ion indices to quickly check if an ion is present.
    // These indices must be calculated from the AtomUtils::ionIndex() function.
    template<class S, int C>
    vector<S> loadPresent(SimulationItem* item, string filename, string description,
                          const std::unordered_set<int>& ionSet)
    {
        vector<S> result;
        TextInFile infile(item, filename, description, true);
        infile.addColumn("Z");
        infile.addColumn("N");
        for (int i = 2; i < C; i++) infile.addColumn(string());

        Array row;
        while (infile.readRow(row))
        {
            int Z = row[0];
            int N = row[1];
            int index = AtomUtils::ionIndex(Z, N);

            // only keep ions that are present
            if (ionSet.count(index)) result.emplace_back(row);
        }
        return result;
    }

    // return the resource filename for radiative recombination branching probabilities with a given number of electrons
    string branchRrFilename(int N)
    {
        return "Ionic_RR_N" + std::to_string(N) + ".stab";
    }

    // logarithmic spacing (dex) of shared temperature slices (~1.15% max half-bin thermal velocity difference)
    constexpr double dLogT = 0.02;

    // combine a 64-bit hash seed with a new hash value
    size_t combineHash(size_t seed, size_t value)
    {
        return seed ^ (value + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2));
    }
}

////////////////////////////////////////////////////////////////////

class XRayIonicGasMix::SharedTables
{
public:
    enum class ChannelKind { Compton, FluorescenceSubshell, ResonantLine };

    struct FluoEmissionLine
    {
        double lambda{0.};  // central rest wavelength (m)
        double width{0.};   // Lorentzian HWHM (eV), or zero
    };

    struct IonChannel
    {
        ChannelKind kind{ChannelKind::Compton};
        size_t index{0};  // subshell index (for FluorescenceSubshell) or resonant line index in ion (for ResonantLine)
        double totalFluoYield{0.};
        vector<FluoEmissionLine> fluoLines;
        vector<double> fluoInteriorCdf;  // size = max(0, fluoLines.size() - 1)

        const FluoEmissionLine& sampleFluoLine(double u) const
        {
            if (fluoInteriorCdf.empty()) return fluoLines[0];
            size_t k = static_cast<size_t>(std::upper_bound(fluoInteriorCdf.cbegin(), fluoInteriorCdf.cend(), u)
                                           - fluoInteriorCdf.cbegin());
            return fluoLines[k];
        }
    };

    struct ResonantLineInfo
    {
        int Z{0};
        int N{0};
        int lineIndex{0};
        double lowerJ{0.};
        double upperJ{0.};
        double lambda{0.};
        double A{0.};
        double lamGamma{0.};
        double scatterProb{0.};
        double dipoleFraction{0.};
        Array cumBranchingv;

        double calculateSection(double wl, double vth) const
        {
            double a = voigtA(lamGamma, vth);
            double g = (2.0 * upperJ + 1.0) / (2.0 * lowerJ + 1.0);
            return LyUtils::section(wl, lambda, vth * M_SQRT2, A, a, g);
        }
    };

private:
    struct StaticFluoLine
    {
        double omega{0.};
        double lambda{0.};
        double width{0.};
    };

    struct DynamicRrLine
    {
        int Z{0};
        int N{0};
        int lineIndex{0};
        double lambda{0.};
    };

    struct SubshellInfo
    {
        PhotoAbsorbResource pa;
        vector<StaticFluoLine> staticFluo;
        vector<DynamicRrLine> rrLines;
    };

    struct IonData
    {
        vector<SubshellInfo> subshells;
        vector<ResonantLineInfo> resonantLines;
    };

    struct TemperatureSlice
    {
        Array lookupLambdav;
        vector<double> sigmaExt;  // [ell * numIons + u]
        vector<double> sigmaSca;  // [ell * numIons + u]
        vector<vector<IonChannel>> ionChannels;
        vector<size_t> cdfColOffset;
        vector<size_t> cdfWidth;
        size_t totalInteriorCols{0};
        vector<double> channelInteriorCdf;  // [ell * totalInteriorCols + cdfColOffset[u] + c]
    };

    Configuration* _config{nullptr};
    Random* _random{nullptr};
    ElectronScattering _electronScattering{ElectronScattering::None};
    bool _resonantScattering{false};
    bool _hasElec{false};
    bool _hasDuplicateColumns{false};

    size_t _numIons{0};
    vector<IonParam> _ions;
    vector<size_t> _columnToIon;
    vector<IonData> _ionData;
    std::map<int, StoredTable<3>> _recoResources;

    std::unique_ptr<ElectronScatteringHelper::Helper> _com;
    std::unique_ptr<DipolePhaseFunction> _dpf;

    Range _wavelengthRange;
    vector<double> _baseLambdav;

    vector<TemperatureSlice> _slices;
    std::unordered_map<int, int> _tempBinToSlice;

    vector<std::unique_ptr<XRayIonicGasMix>> _mixes;
    std::unordered_map<size_t, vector<size_t>> _mixLookup;
    const XRayIonicGasMix* _defaultMix{nullptr};

public:
    SharedTables(SimulationItem* owner, const vector<string>& ionNames, ElectronScattering electronScattering,
                 bool resonantScattering)
        : _config(owner->find<Configuration>()), _random(owner->find<Random>()),
          _electronScattering(electronScattering), _resonantScattering(resonantScattering),
          _hasElec(electronScattering != ElectronScattering::None)
    {
        // parse and deduplicate configured ions in first-appearance order
        std::unordered_map<int, size_t> ionIndexMap;
        std::set<int> usedN;
        std::unordered_set<int> ionSet;
        _columnToIon.reserve(ionNames.size());
        for (const string& name : ionNames)
        {
            auto [Z, N] = AtomUtils::parseIon(name);
            int key = AtomUtils::ionIndex(Z, N);
            auto [it, inserted] = ionIndexMap.emplace(key, _ions.size());
            if (inserted)
            {
                _ions.push_back({Z, N});
                usedN.insert(N);
                ionSet.insert(key);
            }
            else
            {
                _hasDuplicateColumns = true;
            }
            _columnToIon.push_back(it->second);
        }
        _numIons = _ions.size();
        _ionData.resize(_numIons);

        // create shared scattering helpers once per family
        using namespace ElectronScatteringHelper;
        switch (_electronScattering)
        {
            case ElectronScattering::None: _com = std::make_unique<NoScatteringHelper>(owner); break;
            case ElectronScattering::Free: _com = std::make_unique<FreeComptonHelper>(owner); break;
            case ElectronScattering::FreeWithPolarization:
                _com = std::make_unique<FreeComptonWithPolarizationHelper>(owner);
                break;
            case ElectronScattering::FreeBound: _com = std::make_unique<FreeBoundComptonHelper>(owner); break;
        }
        if (_resonantScattering)
        {
            _dpf = std::make_unique<DipolePhaseFunction>();
            _dpf->initialize(_random, true);
        }

        // load required atomic/ionic resources once for all configured ions
        auto paResources = loadPresent<PhotoAbsorbResource, 10>(owner, "Ionic_PA.txt", "photo-absorption data", ionSet);
        auto fluoResources = loadPresent<FluorescenceResource, 7>(owner, "Ionic_FL.txt", "fluorescence data", ionSet);
        auto lineResources = loadPresent<LineResource, 8>(owner, "Ionic_LN.txt", "resonant line data", ionSet);

        vector<BranchResource> branchResources;
        if (_resonantScattering)
            branchResources =
                loadPresent<BranchResource, 5>(owner, "Ionic_BR.txt", "resonant branching probabilities", ionSet);

        for (int N : usedN)
        {
            string rrFilename = branchRrFilename(N);
            if (FilePaths::hasResource(rrFilename))
                _recoResources.emplace(N, StoredTable<3>(owner, rrFilename, "Z(1),Index(1),T(K)", "Y(1)"));
        }
        if (_recoResources.empty()) owner->find<Log>()->warning("No recombination resources found");

        // precalculate temperature-independent base wavelength grid points
        _wavelengthRange = _config->simulationWavelengthRange();
        _wavelengthRange.intersect(nonZeroRange);

        _baseLambdav.reserve(5 * numWavelengthsPerDex);
        constexpr double numPerDex = numWavelengthsPerDex;
        int minLambdaSerial = std::floor(numPerDex * log10(_wavelengthRange.min()));
        int maxLambdaSerial = std::ceil(numPerDex * log10(_wavelengthRange.max()));
        for (int k = minLambdaSerial; k <= maxLambdaSerial; ++k) _baseLambdav.push_back(pow(10., k / numPerDex));

        for (double lambda : _config->simulationWavelengths())
            if (_wavelengthRange.contains(lambda)) _baseLambdav.push_back(lambda);

        for (const auto& fluoRes : fluoResources)
        {
            double lambda = wavelengthToFromEnergy(fluoRes.E);
            if (_wavelengthRange.contains(lambda)) _baseLambdav.push_back(lambda);
        }
        for (const auto& lineRes : lineResources)
        {
            if (lineRes.N == 3 && lineRes.lineIndex == 0 && _wavelengthRange.contains(lineRes.lam))
                _baseLambdav.push_back(lineRes.lam);
        }

        _baseLambdav.push_back(nonZeroRange.min());
        _baseLambdav.push_back(nonZeroRange.max());
        _baseLambdav.push_back(nonZeroRange.max() * 1.000001);
        NR::unique(_baseLambdav);

        // organize subshells, fluorescence/recombination lines, and resonant lines per ion
        for (const auto& paRes : paResources)
        {
            size_t u = ionIndexMap.at(AtomUtils::ionIndex(paRes.Z, paRes.N));
            SubshellInfo sub{paRes, {}, {}};

            for (const auto& fluoRes : fluoResources)
            {
                if (fluoRes.Z == paRes.Z && fluoRes.N == paRes.N && fluoRes.n == paRes.n && fluoRes.l == paRes.l
                    && fluoRes.omega > 0.)
                {
                    sub.staticFluo.push_back({fluoRes.omega, wavelengthToFromEnergy(fluoRes.E), fluoRes.W / 2.});
                }
            }

            if (paRes.n == 1 && paRes.l == 0)
            {
                for (const auto& lineRes : lineResources)
                {
                    if (lineRes.Z != paRes.Z || lineRes.N != paRes.N) continue;

                    if (_recoResources.find(lineRes.N) == _recoResources.end())
                        throw FATALERROR("No recombination resource loaded for N=" + std::to_string(lineRes.N));
                    sub.rrLines.push_back({lineRes.Z, lineRes.N, lineRes.lineIndex, lineRes.lam});

                    // Li-like II -> He-like z
                    if (lineRes.N == 3 && lineRes.lineIndex == 0) sub.staticFluo.push_back({0.75, lineRes.lam, 0.});
                }
            }

            _ionData[u].subshells.emplace_back(std::move(sub));
        }

        if (_resonantScattering)
        {
            for (const auto& lineRes : lineResources)
            {
                size_t u = ionIndexMap.at(AtomUtils::ionIndex(lineRes.Z, lineRes.N));
                ResonantLineInfo res{lineRes.Z,
                                     lineRes.N,
                                     lineRes.lineIndex,
                                     lineRes.lowerJ,
                                     lineRes.upperJ,
                                     lineRes.lam,
                                     lineRes.A,
                                     lineRes.lamGamma,
                                     0.,
                                     dipoleFractionFromJ(lineRes.lowerJ, lineRes.upperJ),
                                     Array()};

                int upper = res.lineIndex;
                Array scatProb(0., upper + 1);
                for (const auto& braRes : branchResources)
                {
                    if (braRes.Z == res.Z && braRes.N == res.N && braRes.upperIndex == upper)
                    {
                        scatProb[braRes.lowerIndex] = braRes.prob;
                        res.scatterProb += braRes.prob;
                    }
                }
                if (res.scatterProb > 0.) NR::cdf(res.cumBranchingv, scatProb);

                _ionData[u].resonantLines.emplace_back(std::move(res));
            }
        }

        // create the default zero-parameter mix
        Array zeroParams(0., ionNames.size() + 1);
        _defaultMix = findOrCreateMix(zeroParams);
    }

    SharedTables(const SharedTables&) = delete;
    SharedTables& operator=(const SharedTables&) = delete;

    Configuration* config() const { return _config; }
    Random* random() const { return _random; }
    ElectronScatteringHelper::Helper* com() const { return _com.get(); }
    DipolePhaseFunction* dpf() const { return _dpf.get(); }
    const IonParam& ion(size_t u) const { return _ions[u]; }
    const XRayIonicGasMix* defaultMix() const { return _defaultMix; }

    const ResonantLineInfo& resonantLine(size_t u, size_t r) const { return _ionData[u].resonantLines[r]; }

    const ResonantLineInfo& findResonantLine(size_t u, int targetLineIndex) const
    {
        const auto& lines = _ionData[u].resonantLines;
        if (targetLineIndex >= 0 && static_cast<size_t>(targetLineIndex) < lines.size()
            && lines[targetLineIndex].lineIndex == targetLineIndex)
        {
            return lines[targetLineIndex];
        }
        for (const auto& line : lines)
        {
            if (line.lineIndex == targetLineIndex) return line;
        }
        throw FATALERROR("upper/lower index out of range");
    }

    int findIndexForLambda(int sliceIndex, double lambda) const
    {
        return NR::locateFail(_slices[sliceIndex].lookupLambdav, lambda);
    }

    const double* sigmaExtRow(int sliceIndex, int ell) const
    {
        return &_slices[sliceIndex].sigmaExt[static_cast<size_t>(ell) * _numIons];
    }

    const double* sigmaScaRow(int sliceIndex, int ell) const
    {
        return &_slices[sliceIndex].sigmaSca[static_cast<size_t>(ell) * _numIons];
    }

    const IonChannel& sampleIonChannel(int sliceIndex, int ell, size_t u, double uniformDeviate) const
    {
        const auto& slice = _slices[sliceIndex];
        size_t width = slice.cdfWidth[u];
        if (width == 0) return slice.ionChannels[u][0];
        const double* cdfBeg =
            &slice.channelInteriorCdf[static_cast<size_t>(ell) * slice.totalInteriorCols + slice.cdfColOffset[u]];
        size_t c = static_cast<size_t>(std::upper_bound(cdfBeg, cdfBeg + width, uniformDeviate) - cdfBeg);
        return slice.ionChannels[u][c];
    }

    const XRayIonicGasMix* findOrCreateMix(const Array& parameters)
    {
        double T = parameters[0] == 0. ? 0. : parameters[0];
        size_t numCols = _columnToIon.size();

        vector<ActiveIon> activeIons;
        if (!_hasDuplicateColumns)
        {
            for (size_t col = 0; col != numCols; ++col)
            {
                double a = parameters[col + 1];
                if (a > 0.) activeIons.push_back({col, a});
            }
        }
        else
        {
            vector<double> merged(_numIons, 0.);
            for (size_t col = 0; col != numCols; ++col)
            {
                double a = parameters[col + 1];
                if (a > 0.) merged[_columnToIon[col]] += a;
            }
            for (size_t u = 0; u != _numIons; ++u)
            {
                if (merged[u] > 0.) activeIons.push_back({u, merged[u]});
            }
        }

        if (_defaultMix && T == 0. && activeIons.empty()) return _defaultMix;

        // check for an existing mix with identical temperature and active abundances
        size_t hash = std::hash<double>{}(T);
        for (const auto& active : activeIons)
        {
            hash = combineHash(hash, std::hash<size_t>{}(active.ionIndex));
            hash = combineHash(hash, std::hash<double>{}(active.abundance));
        }
        if (auto it = _mixLookup.find(hash); it != _mixLookup.end())
        {
            for (size_t idx : it->second)
            {
                const XRayIonicGasMix* candidate = _mixes[idx].get();
                if (candidate->matches(T, activeIons)) return candidate;
            }
        }

        double effectiveT = (T >= 3.) ? min(T, 1e9) : 3.;
        int sliceIndex = activeIons.empty() ? -1 : getOrCreateTemperatureSlice(effectiveT);

        std::unique_ptr<XRayIonicGasMix> created(new XRayIonicGasMix(
            this, std::move(activeIons), T, effectiveT, sliceIndex, _electronScattering, _resonantScattering));
        const XRayIonicGasMix* result = created.get();
        size_t mixIndex = _mixes.size();
        _mixes.push_back(std::move(created));
        _mixLookup[hash].push_back(mixIndex);
        return result;
    }

private:
    int getOrCreateTemperatureSlice(double T)
    {
        int binKey = static_cast<int>(std::llround(std::log10(T) / dLogT));
        if (auto it = _tempBinToSlice.find(binKey); it != _tempBinToSlice.end()) return it->second;

        int sliceIndex = static_cast<int>(_slices.size());
        _tempBinToSlice.emplace(binKey, sliceIndex);
        _slices.emplace_back(buildTemperatureSlice(T));
        return sliceIndex;
    }

    TemperatureSlice buildTemperatureSlice(double T) const
    {
        TemperatureSlice slice;
        slice.ionChannels.resize(_numIons);

        vector<double> vthermv(numAtoms, 0.);
        for (int Z = 1; Z <= numAtoms; ++Z) vthermv[Z - 1] = std::sqrt(Constants::k() * T / AtomUtils::mass(Z));

        vector<double> lambdav = _baseLambdav;
        vector<vector<PhotoAbsorbResource>> subshellPa(_numIons);
        size_t maxSubshells = 0;
        size_t maxResLines = 0;
        size_t maxChannels = 0;

        for (size_t u = 0; u != _numIons; ++u)
        {
            const auto& ion = _ions[u];
            const auto& data = _ionData[u];
            double vth = vthermv[ion.Z - 1];

            size_t numSub = data.subshells.size();
            maxSubshells = max(maxSubshells, numSub);
            maxResLines = max(maxResLines, data.resonantLines.size());
            subshellPa[u].reserve(numSub);

            auto& channels = slice.ionChannels[u];
            if (_hasElec) channels.push_back({ChannelKind::Compton, 0, 0., {}, {}});

            for (size_t s = 0; s != numSub; ++s)
            {
                const auto& subInfo = data.subshells[s];
                PhotoAbsorbResource pa = subInfo.pa;
                pa.Es = pa.Eth * vth / Constants::c();
                pa.sigmamax = pa.photoAbsorbSection(pa.Eth + 2. * pa.Es);
                subshellPa[u].push_back(pa);

                for (double delta : {-2., -4. / 3., -2. / 3., 0., 2. / 3., 4. / 3., 2.})
                {
                    double wl = wavelengthToFromEnergy(pa.Eth + delta * pa.Es);
                    if (_wavelengthRange.contains(wl)) lambdav.push_back(wl);
                }

                vector<FluoEmissionLine> fluoLines;
                vector<double> omegas;
                double totalOmega = 0.;

                for (const auto& sf : subInfo.staticFluo)
                {
                    fluoLines.push_back({sf.lambda, sf.width});
                    omegas.push_back(sf.omega);
                    totalOmega += sf.omega;
                }
                for (const auto& rr : subInfo.rrLines)
                {
                    double omega =
                        _recoResources.at(rr.N)(static_cast<double>(rr.Z), static_cast<double>(rr.lineIndex), T);
                    if (omega > 0.)
                    {
                        fluoLines.push_back({rr.lambda, 0.});
                        omegas.push_back(omega);
                        totalOmega += omega;
                        if (_wavelengthRange.contains(rr.lambda)) lambdav.push_back(rr.lambda);
                    }
                }

                if (totalOmega > 0.)
                {
                    vector<double> interiorCdf;
                    if (omegas.size() > 1)
                    {
                        interiorCdf.resize(omegas.size() - 1);
                        double cum = 0.;
                        for (size_t k = 0; k + 1 != omegas.size(); ++k)
                        {
                            cum += omegas[k];
                            interiorCdf[k] = cum / totalOmega;
                        }
                    }
                    channels.push_back({ChannelKind::FluorescenceSubshell, s, totalOmega, std::move(fluoLines),
                                        std::move(interiorCdf)});
                }
            }

            if (_resonantScattering)
            {
                for (size_t r = 0; r != data.resonantLines.size(); ++r)
                {
                    if (data.resonantLines[r].scatterProb > 0.)
                        channels.push_back({ChannelKind::ResonantLine, r, 0., {}, {}});
                }
            }

            maxChannels = max(maxChannels, channels.size());
        }

        NR::unique(lambdav);
        size_t numLambda = lambdav.size();

        slice.lookupLambdav.resize(numLambda);
        slice.lookupLambdav[0] = lambdav[0];
        for (size_t ell = 1; ell != numLambda; ++ell)
            slice.lookupLambdav[ell] = std::sqrt(lambdav[ell] * lambdav[ell - 1]);

        slice.cdfColOffset.resize(_numIons, 0);
        slice.cdfWidth.resize(_numIons, 0);
        size_t totalCols = 0;
        for (size_t u = 0; u != _numIons; ++u)
        {
            size_t cu = slice.ionChannels[u].size();
            size_t width = cu > 1 ? cu - 1 : 0;
            slice.cdfColOffset[u] = totalCols;
            slice.cdfWidth[u] = width;
            totalCols += width;
        }
        slice.totalInteriorCols = totalCols;

        slice.sigmaExt.assign(numLambda * _numIons, 0.);
        slice.sigmaSca.assign(numLambda * _numIons, 0.);
        slice.channelInteriorCdf.assign(numLambda * totalCols, 0.);

        vector<double> sigPa(maxSubshells, 0.);
        vector<double> sigRes(maxResLines, 0.);
        vector<double> chanWeights(maxChannels, 0.);

        for (size_t ell = 1; ell + 2 < numLambda; ++ell)
        {
            double lambda = lambdav[ell];
            double E = wavelengthToFromEnergy(lambda);
            double* extRow = &slice.sigmaExt[ell * _numIons];
            double* scaRow = &slice.sigmaSca[ell * _numIons];
            double* cdfBase = totalCols ? &slice.channelInteriorCdf[ell * totalCols] : nullptr;

            for (size_t u = 0; u != _numIons; ++u)
            {
                const auto& ion = _ions[u];
                const auto& data = _ionData[u];
                const auto& paVec = subshellPa[u];
                double vth = vthermv[ion.Z - 1];

                double sigComp = _hasElec ? _com->sectionSca(lambda, ion.Z, ion.N) : 0.;

                double sigPaSum = 0.;
                for (size_t s = 0; s != paVec.size(); ++s)
                {
                    double val = paVec[s].photoAbsorbThermalSection(E);
                    sigPa[s] = val;
                    sigPaSum += val;
                }

                double sigResExtSum = 0.;
                if (_resonantScattering)
                {
                    for (size_t r = 0; r != data.resonantLines.size(); ++r)
                    {
                        double val = data.resonantLines[r].calculateSection(lambda, vth);
                        sigRes[r] = val;
                        sigResExtSum += val;
                    }
                }

                extRow[u] = sigComp + sigPaSum + sigResExtSum;

                const auto& channels = slice.ionChannels[u];
                double sigScaIon = 0.;
                for (size_t c = 0; c != channels.size(); ++c)
                {
                    double w = 0.;
                    switch (channels[c].kind)
                    {
                        case ChannelKind::Compton: w = sigComp; break;
                        case ChannelKind::FluorescenceSubshell:
                            w = sigPa[channels[c].index] * channels[c].totalFluoYield;
                            break;
                        case ChannelKind::ResonantLine:
                            w = sigRes[channels[c].index] * data.resonantLines[channels[c].index].scatterProb;
                            break;
                    }
                    chanWeights[c] = w;
                    sigScaIon += w;
                }
                scaRow[u] = sigScaIon;

                size_t width = slice.cdfWidth[u];
                if (width > 0 && sigScaIon > 0.)
                {
                    double* ionCdf = cdfBase + slice.cdfColOffset[u];
                    double cum = 0.;
                    for (size_t c = 0; c != width; ++c)
                    {
                        cum += chanWeights[c];
                        ionCdf[c] = cum / sigScaIon;
                    }
                }
            }
        }

        return slice;
    }
};

////////////////////////////////////////////////////////////////////

XRayIonicGasMix::SharedTables* XRayIonicGasMix::createSharedTables(SimulationItem* owner,
                                                                   const vector<string>& ionNames,
                                                                   ElectronScattering electronScattering,
                                                                   bool resonantScattering)
{
    return new SharedTables(owner, ionNames, electronScattering, resonantScattering);
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMix::destroySharedTables(SharedTables* tables)
{
    delete tables;
}

////////////////////////////////////////////////////////////////////

const MaterialMix* XRayIonicGasMix::mixFromSharedTables(SharedTables* tables, const Array& parameters)
{
    return tables->findOrCreateMix(parameters);
}

////////////////////////////////////////////////////////////////////

const MaterialMix* XRayIonicGasMix::defaultMixFromSharedTables(const SharedTables* tables)
{
    return tables->defaultMix();
}

////////////////////////////////////////////////////////////////////

XRayIonicGasMix::XRayIonicGasMix(SimulationItem* parent, string ions, vector<double> abundances, double temperature,
                                 ElectronScattering electronScattering, bool resonantScattering, bool setup)
{
    _ions = ions;
    _abundances = abundances;
    _temperature = temperature;
    _electronScattering = electronScattering;
    _resonantScattering = resonantScattering;
    if (setup)
    {
        parent->addChild(this);
        this->setup();
    }
}

////////////////////////////////////////////////////////////////////

XRayIonicGasMix::XRayIonicGasMix(const SharedTables* sharedTables, vector<ActiveIon> activeIons, double temperature,
                                 double effectiveTemperature, int tempSliceIndex, ElectronScattering electronScattering,
                                 bool resonantScattering)
    : _sharedTables(sharedTables), _tempSliceIndex(tempSliceIndex), _effectiveTemperature(effectiveTemperature),
      _activeIons(std::move(activeIons))
{
    _temperature = temperature;
    _electronScattering = electronScattering;
    _resonantScattering = resonantScattering;
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::matches(double temperature, const vector<ActiveIon>& activeIons) const
{
    return _temperature == temperature && _activeIons == activeIons;
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMix::setupSelfBefore()
{
    MaterialMix::setupSelfBefore();
    if (_sharedTables) return;

    auto config = find<Configuration>();

    // ------------ parse user properties ------------

    // parse all required ions from the ions property
    auto ionStrings = StringUtils::split(StringUtils::squeeze(ions()), ",");

    if (ionStrings.empty()) throw FATALERROR("No ions specified");
    if (ionStrings.size() != _abundances.size()) throw FATALERROR("Abundances must match amount of specified ions");

    // store all non-zero abundances and ions
    vector<double> abundances;
    abundances.reserve(_abundances.size());
    int numStrings = ionStrings.size();
    for (int i = 0; i < numStrings; i++)
    {
        if (_abundances[i] > 0.)
        {
            auto [Z, N] = AtomUtils::parseIon(ionStrings[i]);
            _ionParamv.push_back({Z, N});
            abundances.push_back(_abundances[i]);
        }
    }
    _numIons = _ionParamv.size();

    // store all unique N and ions
    std::set<int> usedN;
    std::unordered_set<int> ionSet;
    for (auto ion : _ionParamv)
    {
        usedN.insert(ion.N);
        ionSet.insert(AtomUtils::ionIndex(ion.Z, ion.N));
    }

    // create scattering helpers depending on the user-configured implementation type
    using namespace ElectronScatteringHelper;
    switch (electronScattering())
    {
        case ElectronScattering::None: _com = new NoScatteringHelper(this); break;
        case ElectronScattering::Free: _com = new FreeComptonHelper(this); break;
        case ElectronScattering::FreeWithPolarization: _com = new FreeComptonWithPolarizationHelper(this); break;
        case ElectronScattering::FreeBound: _com = new FreeBoundComptonHelper(this); break;
    }
    _numElec = electronScattering() == ElectronScattering::None ? 0 : _numIons;

    if (resonantScattering())
    {
        _dpf = new DipolePhaseFunction();
        _dpf->initialize(random(), true);
    }

    // ------------ load required resources (present ions only) ------------

    // These resources contain all the data needed during the setup, but are not needed afterwards.

    // photo-absorption data
    auto paResources = loadPresent<PhotoAbsorbResource, 10>(this, "Ionic_PA.txt", "photo-absorption data", ionSet);

    // fluorescence data
    auto fluoResources = loadPresent<FluorescenceResource, 7>(this, "Ionic_FL.txt", "fluorescence data", ionSet);

    // generic line data (recombination and resonant scattering)
    auto lineResources = loadPresent<LineResource, 8>(this, "Ionic_LN.txt", "resonant line data", ionSet);

    // branching probability data
    vector<BranchResource> branchResources;
    if (resonantScattering())
        branchResources =
            loadPresent<BranchResource, 5>(this, "Ionic_BR.txt", "resonant branching probabilities", ionSet);

    // yields for recombination for each value of N
    std::map<int, StoredTable<3>> recoResources;
    for (int N : usedN)
    {
        string rrFilename = branchRrFilename(N);
        if (FilePaths::hasResource(rrFilename))
            recoResources.emplace(N, StoredTable<3>(this, rrFilename, "Z(1),Index(1),T(K)", "Y(1)"));
    }

    if (recoResources.size() == 0) find<Log>()->warning("No recombination resources found");

    // ------------ preprocess resources ------------

    // Recombination lines can be modelled as scattering following an inner-shell photo-absorption (n,l)=(1,0).
    // This ignores the cascade and only models the transition back to the inner shell.
    // We can thus model it the same as fluorescence and will add it to the fluorescence resources.
    for (const auto& lineRes : lineResources)
    {
        double Z = lineRes.Z;
        double N = lineRes.N;
        double lineIndex = lineRes.lineIndex;
        double E = wavelengthToFromEnergy(lineRes.lam);

        auto recoResource = recoResources.find(lineRes.N);
        if (recoResource == recoResources.end())
            throw FATALERROR("No recombination resource loaded for N=" + std::to_string(lineRes.N));
        double omega = recoResource->second(Z, lineIndex, temperature());

        if (omega == 0) continue;

        Array params = {Z, N, 1., 0., omega, E, 0.};
        fluoResources.emplace_back(params);
    }

    // Li-like II -> He-like z.
    for (const auto& lineRes : lineResources)
    {
        // Li-like and z lines only
        if (lineRes.N != 3 || lineRes.lineIndex != 0) continue;

        double Z = lineRes.Z;
        double N = lineRes.N;
        double E = wavelengthToFromEnergy(lineRes.lam);
        constexpr double omega = 0.75;  // inner-shell ionisation of Li-like populates upper level of z with 3/4

        Array params = {Z, N, 1., 0., omega, E, 0.};
        fluoResources.emplace_back(params);
    }

    // ------------ postprocess resources ------------

    int numPa = paResources.size();
    _numFluo = fluoResources.size();
    _numLine = lineResources.size();

    // store the cross reference indices for pa, fluo, and res
    for (int i = 0; i < _numIons; i++)
    {
        auto& ion = _ionParamv[i];

        // reference ion in each pa
        for (int p = 0; p < numPa; p++)
        {
            auto& paRes = paResources[p];
            if (paRes.Z == ion.Z && paRes.N == ion.N)
            {
                paRes.ionIndex = i;

                // reference pa in each fluo
                for (auto& fluoRes : fluoResources)
                {
                    if (fluoRes.Z == paRes.Z && fluoRes.N == paRes.N && fluoRes.n == paRes.n && fluoRes.l == paRes.l)
                        fluoRes.paIndex = p;
                }
            }
        }

        // reference ion in each res
        if (resonantScattering())
        {
            for (auto& lineRes : lineResources)
            {
                if (lineRes.Z == ion.Z && lineRes.N == ion.N) lineRes.ionIndex = i;
            }
            for (auto& braRes : branchResources)
            {
                if (braRes.Z == ion.Z && braRes.N == ion.N) braRes.ionIndex = i;
            }
        }
    }

    // calculate the persistent thermal velocities
    // doesn't actually use any resources, but stores this for all 30 atomic numbers
    _vthermv.resize(numAtoms, 0.);
    for (int Z = 1; Z <= numAtoms; Z++) _vthermv[Z - 1] = sqrt(Constants::k() * temperature() / AtomUtils::mass(Z));

    // Photo-absorption
    // calculate the parameters for the sigmoid function approximating the convolution with a Gaussian
    // at the threshold energy for each cross section record, and store the result into a temporary vector;
    // the information includes the thermal energy dispersion at the threshold energy and
    // the intrinsic cross section at the threshold energy plus twice this energy dispersion
    for (auto& paRes : paResources)
    {
        const auto& ion = _ionParamv[paRes.ionIndex];
        paRes.Es = paRes.Eth * vtherm(ion.Z) / Constants::c();
        paRes.sigmamax = paRes.photoAbsorbSection(paRes.Eth + 2. * paRes.Es);
    }

    // Resonant scattering
    // Calculate the total branching probability for each resonant transition.
    // This is the probability that a new photon will be emitted after a 'resonant absorption' event.
    // This value can be lower than 1 because low-energy photons are ignored and thus not re-emitted.
    if (resonantScattering())
    {
        for (auto& lineRes : lineResources)
        {
            // total branching probability
            lineRes.scatterProb = 0.;
            for (const auto& braRes : branchResources)
            {
                if (braRes.ionIndex == lineRes.ionIndex && braRes.upperIndex == lineRes.lineIndex)
                    lineRes.scatterProb += braRes.prob;

                if (lineRes.scatterProb == 1.) break;  // speed up since branching matrix has a lot of 1s and 0s
            }
        }
    }

    // ------------ calculate/store persistent data ------------

    // The persistent data is the data that is needed beyond the setup (scattering).
    // No changes should be made to the resources from this point on.

    // Fluorescence
    // Store the vtherm, wavelength, and width of each fluorescence transition.
    // These are needed during scattering after a photo-absorption event.
    _fluorescenceParamv.resize(_numFluo);
    for (int f = 0; f != _numFluo; f++)
    {
        const auto& fluoRes = fluoResources[f];
        auto& fluo = _fluorescenceParamv[f];

        fluo.vth = vtherm(fluoRes.Z);
        fluo.lambda = wavelengthToFromEnergy(fluoRes.E);
        fluo.width = fluoRes.W / 2.;  // convert from FWHM to HWHM
    }

    // Resonant scattering
    // Store the ion index, line index, vtherm, wavelength, Voigt parameter, dipole fraction, and the
    // cumulative branching for each resonant transition. These are needed to sample atom velocities
    // and to determine which branch to scatter to.
    if (resonantScattering())
    {
        _resonantParamv.resize(_numLine);

        for (int r = 0; r != _numLine; r++)
        {
            const auto& lineRes = lineResources[r];
            auto& res = _resonantParamv[r];

            res.ionIndex = lineRes.ionIndex;
            res.lineIndex = lineRes.lineIndex;
            res.vth = vtherm(lineRes.Z);
            res.lambda = lineRes.lam;
            res.a = voigtA(lineRes.lamGamma, res.vth);
            res.dipoleFraction = dipoleFractionFromJ(lineRes.lowerJ, lineRes.upperJ);

            int upper = res.lineIndex;

            // branching probability
            Array scatProb(0., upper + 1);  // can only decay to lower index
            for (const auto& braRes : branchResources)
            {
                if (braRes.ionIndex == res.ionIndex && braRes.upperIndex == upper)
                    scatProb[braRes.lowerIndex] = braRes.prob;
            }

            // store the cumulative
            NR::cdf(res.cumBranchingv, scatProb);
        }
    }

    // ------------ wavelength grid ------------

    // construct a wavelength grid for sampling cross sections containing a merged set of grid points
    // in the relevant wavelength range (intersection of simulation range and nonzero range):
    //  - a fine grid in log space that provides sufficient resolution for most applications
    //  - all specific wavelengths mentioned in the configuration of the simulation (grids, normalizations, ...)
    //    ensuring that the cross sections are calculated at exactly these wavelengths
    //  - 7 extra wavelength points around the threshold energies for all transitions,
    //    placed at -2, -4/3, -2/3, 0, 2/3, 4/3, 2 times the thermal energy dispersion

    // get the relevant range (intersection of simulation range and nonzero range)
    Range range = config->simulationWavelengthRange();
    range.intersect(nonZeroRange);

    // we first gather all the wavelength points, in arbitrary order, and then sort them
    vector<double> lambdav;
    lambdav.reserve(5 * numWavelengthsPerDex);

    // add a fine grid in log space;
    // use integer multiples as logarithmic grid points so that the grid is stable for changing wavelength ranges
    constexpr double numPerDex = numWavelengthsPerDex;  // converted to double to avoid casting
    int minLambdaSerial = std::floor(numPerDex * log10(range.min()));
    int maxLambdaSerial = std::ceil(numPerDex * log10(range.max()));
    for (int k = minLambdaSerial; k <= maxLambdaSerial; k++) lambdav.push_back(pow(10., k / numPerDex));

    // add the wavelengths mentioned in the configuration of the simulation
    for (double lambda : config->simulationWavelengths())
        if (range.contains(lambda)) lambdav.push_back(lambda);

    // add wavelength points around the threshold energies for all transitions
    for (const auto& paRes : paResources)
    {
        double Es = paRes.Es;
        for (double delta : {-2., -4. / 3., -2. / 3., 0., 2. / 3., 4. / 3., 2.})
        {
            double lambda = wavelengthToFromEnergy(paRes.Eth + delta * Es);
            if (range.contains(lambda)) lambdav.push_back(lambda);
        }
    }

    // add the fluorescence emission wavelengths
    for (const auto& fluoRes : fluoResources)
    {
        double lambda = wavelengthToFromEnergy(fluoRes.E);
        if (range.contains(lambda)) lambdav.push_back(lambda);
    }

    // add the outer wavelengths of our nonzero range, plus an extra just outside of that range,
    // so that there are always at least three points and thus two bins in the grid
    lambdav.push_back(nonZeroRange.min());
    lambdav.push_back(nonZeroRange.max());
    lambdav.push_back(nonZeroRange.max() * 1.000001);  // this wavelength point is never actually used

    // sort the wavelengths and remove duplicates
    NR::unique(lambdav);
    int numLambda = lambdav.size();

    // derive a wavelength grid that will be used for converting a wavelength to an index in the above array;
    // the grid points are shifted to the left of the actual sample points to approximate rounding
    _lambdav.resize(numLambda);
    _lambdav[0] = lambdav[0];
    for (int ell = 1; ell != numLambda; ell++)
    {
        _lambdav[ell] = sqrt(lambdav[ell] * lambdav[ell - 1]);
    }

    // ------------ extinction ------------

    // calculate the extinction cross section at every wavelength; to guarantee that the cross section is zero
    // for wavelengths outside our range, leave the values for the three outer wavelength points at zero
    _sigmaextv.resize(numLambda);
    for (int ell = 1; ell < numLambda - 2; ell++)
    {
        double lambda = lambdav[ell];
        double sigma = 0.;

        // electron scattering
        for (int i = 0; i < _numElec; i++)
        {
            const auto& ion = _ionParamv[i];
            sigma += _com->sectionSca(lambda, ion.Z, ion.N) * abundances[i];
        }

        // photo-absorption and fluorescence
        for (const auto& paRes : paResources)
        {
            double E = wavelengthToFromEnergy(lambda);
            sigma += paRes.photoAbsorbThermalSection(E) * abundances[paRes.ionIndex];
        }

        // resonant scattering
        if (resonantScattering())
        {
            for (const auto& lineRes : lineResources)
            {
                double vth = vtherm(lineRes.Z);
                sigma += lineRes.section(lambda, vth) * abundances[lineRes.ionIndex];
            }
        }

        _sigmaextv[ell] = sigma;
    }

    // ------------ scattering ------------

    // make room for the scattering cross section and the cumulative fluorescence/scattering probabilities
    _sigmascav.resize(numLambda);
    _cumsigmascavv.resize(numLambda, 0);

    // provide temporary array for the non-normalized fluorescence/scattering contributions (at the current wavelength)
    int numInteractions = _numElec + _numFluo + _numLine;
    Array sigmas(numInteractions);

    // calculate the above for every wavelength; as before, leave the values for the outer wavelength points at zero
    for (int ell = 1; ell < numLambda - 2; ell++)
    {
        double lambda = lambdav[ell];
        double E = wavelengthToFromEnergy(lambda);

        // electron scattering
        for (int i = 0; i < _numElec; i++)
        {
            const auto& ion = _ionParamv[i];

            sigmas[i] = _com->sectionSca(lambda, ion.Z, ion.N) * abundances[i];
        }

        // fluorescence: iterate over both cross section and fluorescence parameter sets in sync
        for (int f = 0; f < _numFluo; f++)
        {
            const auto& fluoRes = fluoResources[f];
            const auto& paRes = paResources[fluoRes.paIndex];

            double sigma = paRes.photoAbsorbThermalSection(E) * abundances[paRes.ionIndex] * fluoRes.omega;
            sigmas[_numElec + f] = sigma;
        }

        // resonant scattering
        if (resonantScattering())
        {
            for (int r = 0; r < _numLine; r++)
            {
                const auto& lineRes = lineResources[r];

                double vth = vtherm(lineRes.Z);
                double sigma = lineRes.section(lambda, vth) * abundances[lineRes.ionIndex] * lineRes.scatterProb;
                sigmas[_numElec + _numFluo + r] = sigma;
            }
        }

        // determine the normalized cumulative probability distribution and the cross section
        _sigmascav[ell] = NR::cdf(_cumsigmascavv[ell], sigmas);
    }
}

////////////////////////////////////////////////////////////////////

XRayIonicGasMix::~XRayIonicGasMix()
{
    delete _com;
    delete _dpf;
}

////////////////////////////////////////////////////////////////////

int XRayIonicGasMix::indexForLambda(double lambda) const
{
    return NR::locateFail(_lambdav, lambda);
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::vtherm(int Z) const
{
    return _vthermv[Z - 1];
}

////////////////////////////////////////////////////////////////////

MaterialMix::MaterialType XRayIonicGasMix::materialType() const
{
    return MaterialMix::MaterialType::Gas;
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::hasPolarizedScattering() const
{
    return electronScattering() == ElectronScattering::FreeWithPolarization || resonantScattering();
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::hasResonantScattering() const
{
    return resonantScattering();
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::hasScatteringDispersion() const
{
    return true;
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::scatteringEmulatesSecondaryEmission() const
{
    return true;
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::mass() const
{
    return Constants::Mproton();
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::sectionAbs(double lambda) const
{
    if (_sharedTables)
    {
        if (_tempSliceIndex < 0) return 0.;
        int ell = _sharedTables->findIndexForLambda(_tempSliceIndex, lambda);
        if (ell < 0) return 0.;
        const double* extRow = _sharedTables->sigmaExtRow(_tempSliceIndex, ell);
        const double* scaRow = _sharedTables->sigmaScaRow(_tempSliceIndex, ell);
        double sigma = 0.;
        for (const auto& active : _activeIons)
            sigma += (extRow[active.ionIndex] - scaRow[active.ionIndex]) * active.abundance;
        return sigma;
    }

    int index = indexForLambda(lambda);
    if (index < 0) return 0.;
    return _sigmaextv[index] - _sigmascav[index];
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::sectionSca(double lambda) const
{
    if (_sharedTables)
    {
        if (_tempSliceIndex < 0) return 0.;
        int ell = _sharedTables->findIndexForLambda(_tempSliceIndex, lambda);
        if (ell < 0) return 0.;
        const double* scaRow = _sharedTables->sigmaScaRow(_tempSliceIndex, ell);
        double sigma = 0.;
        for (const auto& active : _activeIons) sigma += scaRow[active.ionIndex] * active.abundance;
        return sigma;
    }

    int index = indexForLambda(lambda);
    if (index < 0) return 0.;
    return _sigmascav[index];
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::sectionExt(double lambda) const
{
    if (_sharedTables)
    {
        if (_tempSliceIndex < 0) return 0.;
        int ell = _sharedTables->findIndexForLambda(_tempSliceIndex, lambda);
        if (ell < 0) return 0.;
        const double* extRow = _sharedTables->sigmaExtRow(_tempSliceIndex, ell);
        double sigma = 0.;
        for (const auto& active : _activeIons) sigma += extRow[active.ionIndex] * active.abundance;
        return sigma;
    }

    int index = indexForLambda(lambda);
    if (index < 0) return 0.;
    return _sigmaextv[index];
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::opacityAbs(double lambda, const MaterialState* state, const PhotonPacket* /*pp*/) const
{
    double number = state->numberDensity();
    return number > 0. ? sectionAbs(lambda) * number : 0.;
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::opacitySca(double lambda, const MaterialState* state, const PhotonPacket* /*pp*/) const
{
    double number = state->numberDensity();
    return number > 0. ? sectionSca(lambda) * number : 0.;
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::opacityExt(double lambda, const MaterialState* state, const PhotonPacket* /*pp*/) const
{
    double number = state->numberDensity();
    return number > 0. ? sectionExt(lambda) * number : 0.;
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMix::setScatteringInfoIfNeeded(const PhotonPacket* pp, const MaterialState* state,
                                                const double lambda) const
{
    auto scatinfo = pp->getScatteringInfo();

    if (!scatinfo->valid)
    {
        scatinfo->valid = true;

        if (_sharedTables)
        {
            int ell = _tempSliceIndex >= 0 ? _sharedTables->findIndexForLambda(_tempSliceIndex, lambda) : -1;
            const double* scaRow = ell >= 0 ? _sharedTables->sigmaScaRow(_tempSliceIndex, ell) : nullptr;

            double totalSca = 0.;
            if (scaRow)
            {
                for (const auto& active : _activeIons) totalSca += scaRow[active.ionIndex] * active.abundance;
            }

            if (totalSca <= 0.)
            {
                scatinfo->species = -2;
                scatinfo->dipole = false;
                scatinfo->lambda = 0.;
                scatinfo->velocity = Vec();
                return;
            }

            // stage 1: select the interacting ion weighted by abundance * per-ion scattering cross section
            Random* rng = _sharedTables->random();
            double target = rng->uniform() * totalSca;
            size_t chosenIon = _activeIons[0].ionIndex;
            double cum = 0.;
            for (const auto& active : _activeIons)
            {
                double w = scaRow[active.ionIndex] * active.abundance;
                if (w > 0.)
                {
                    chosenIon = active.ionIndex;
                    cum += w;
                    if (target < cum) break;
                }
            }

            // stage 2: select the channel within the interacting ion (independent of abundances)
            const auto& channel = _sharedTables->sampleIonChannel(_tempSliceIndex, ell, chosenIon, rng->uniform());
            const auto& ion = _sharedTables->ion(chosenIon);
            double vth = std::sqrt(Constants::k() * _effectiveTemperature / AtomUtils::mass(ion.Z));

            switch (channel.kind)
            {
                case SharedTables::ChannelKind::Compton:
                {
                    scatinfo->species = static_cast<int>(chosenIon);
                    scatinfo->velocity = vth * rng->maxwell();
                    break;
                }
                case SharedTables::ChannelKind::FluorescenceSubshell:
                {
                    scatinfo->species = -1;
                    scatinfo->velocity = vth * rng->maxwell();

                    const auto& fluoLine = channel.sampleFluoLine(rng->uniform());
                    if (fluoLine.width == 0.)
                    {
                        scatinfo->lambda = fluoLine.lambda;
                    }
                    else
                    {
                        double center = wavelengthToFromEnergy(fluoLine.lambda);
                        while (true)
                        {
                            scatinfo->lambda = wavelengthToFromEnergy(center + fluoLine.width * rng->lorentz());
                            if (nonZeroRange.contains(scatinfo->lambda)) break;
                        }
                    }
                    break;
                }
                case SharedTables::ChannelKind::ResonantLine:
                {
                    scatinfo->species = -2;
                    const auto& resLine = _sharedTables->resonantLine(chosenIon, channel.index);
                    int upper = resLine.lineIndex;
                    int lower = NR::locateFail(resLine.cumBranchingv, rng->uniform());
                    if (lower == -1) throw FATALERROR("Sampling from resonant branching probability has failed");

                    double a = voigtA(resLine.lamGamma, vth);

                    if (lower == upper)
                    {
                        scatinfo->lambda = 0.;
                        scatinfo->dipole = rng->uniform() < resLine.dipoleFraction;
                        scatinfo->velocity = LyUtils::sampleAtomVelocity(lambda, resLine.lambda, M_SQRT2 * vth, a,
                                                                         _effectiveTemperature, state->numberDensity(),
                                                                         pp->direction(), _sharedTables->config(), rng)
                                                 .first;
                    }
                    else
                    {
                        const auto& lowerLine = _sharedTables->findResonantLine(chosenIon, lower);
                        Direction kin = pp->direction();
                        double vD = M_SQRT2 * vth;
                        double x = (resLine.lambda - lambda) / lambda * Constants::c() / vD;
                        double upar = VoigtProfile::sample(a, x, rng);
                        Vec velocity = vth * rng->maxwell();
                        velocity += (upar * vD - Vec::dot(velocity, kin)) * kin;

                        scatinfo->lambda = lowerLine.lambda;
                        scatinfo->dipole = false;
                        scatinfo->velocity = velocity;
                    }
                    break;
                }
            }
            return;
        }

        // indexForLambda should never be able to fail here, check needed anyway?
        scatinfo->species = NR::locateClip(_cumsigmascavv[indexForLambda(lambda)], random()->uniform());

        // Compton scattering
        if (scatinfo->species < _numElec)
        {
            int i = scatinfo->species;
            const auto& ion = _ionParamv[i];
            scatinfo->velocity = vtherm(ion.Z) * random()->maxwell();
        }
        // Fluorescent emission (scattering)
        else if (scatinfo->species < _numElec + _numFluo)
        {
            int f = scatinfo->species - _numElec;
            const auto& fluo = _fluorescenceParamv[f];
            double lambda = fluo.lambda;
            double width = fluo.width;

            scatinfo->velocity = fluo.vth * random()->maxwell();

            if (width == 0.)
            {
                // for a zero-width line, simply copy the central wavelength
                scatinfo->lambda = lambda;
            }
            else
            {
                // otherwise sample a wavelength from the Lorentz line shape in energy space;
                // the tails of the Lorentz distribition are very long, occasionaly resulting in negative energies;
                // therefore we loop until the sampled wavelength is meaningful
                while (true)
                {
                    double center = wavelengthToFromEnergy(lambda);
                    scatinfo->lambda = wavelengthToFromEnergy(center + width * random()->lorentz());
                    if (nonZeroRange.contains(scatinfo->lambda)) break;
                }
            }
        }
        // Resonant scattering
        else
        {
            int r = scatinfo->species - _numElec - _numFluo;
            const auto& res = _resonantParamv[r];

            int upper = res.lineIndex;
            int lower = NR::locateFail(res.cumBranchingv, random()->uniform());

            if (lower == -1) throw FATALERROR("Sampling from resonant branching probability has failed");

            // if coherent (no branching)
            if (lower == upper)
            {
                scatinfo->lambda = 0.;  // inform scatter is coherent

                // determine whether this scattering event uses the dipole phase function
                scatinfo->dipole = random()->uniform() < res.dipoleFraction;

                // sample an atom velocity from the Voigt profile (the atom-frame frequency it also
                // returns is not needed here since the dipole choice above already used dipoleFraction)
                scatinfo->velocity =
                    LyUtils::sampleAtomVelocity(lambda, res.lambda, M_SQRT2 * res.vth, res.a, temperature(),
                                                state->numberDensity(), pp->direction(), config(), random())
                        .first;
            }
            // if incoherent (branching)
            else
            {
                // find  index of the lower resonantParam
                int lr = r - (upper - lower);  // will work since resonantParamv is sorted using Z, N, lineIndex
                if (lr < 0 || lr >= _numLine) throw FATALERROR("upper/lower index out of range");

                const auto& lres = _resonantParamv[lr];

                // a cascade erases the incoming direction and the atom-frame frequency, but not the velocity
                // of the absorbing atom, which also emits the photon; so we sample this velocity for the
                // absorbing (upper) transition as for coherent scattering, i.e. with the component along the
                // incoming direction drawn from the Voigt profile and the perpendicular components drawn from
                // the Maxwell distribution, but without the acceleration scheme, which is intended for coherent
                // scattering in the line core; the photon is then emitted isotropically at the wavelength of
                // the lower transition, Doppler shifted by this velocity
                Direction kin = pp->direction();
                double vD = M_SQRT2 * res.vth;
                double x = (res.lambda - lambda) / lambda * Constants::c() / vD;
                double upar = VoigtProfile::sample(res.a, x, random());
                Vec velocity = res.vth * random()->maxwell();
                velocity += (upar * vD - Vec::dot(velocity, kin)) * kin;

                scatinfo->lambda = lres.lambda;
                scatinfo->dipole = false;
                scatinfo->velocity = velocity;
            }
        }
    }
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::peeloffScattering(double& I, double& Q, double& U, double& V, double& lambda, Direction bfkobs,
                                        Direction bfky, const MaterialState* state, const PhotonPacket* pp) const
{
    // draw a random scattering channel and atom velocity, unless a previous peel-off stored this already
    setScatteringInfoIfNeeded(pp, state, lambda);
    auto scatinfo = pp->getScatteringInfo();

    bool isCompton = _sharedTables ? (scatinfo->species >= 0) : (scatinfo->species < _numElec);
    bool isFluo = _sharedTables ? (scatinfo->species == -1) : (scatinfo->species < _numElec + _numFluo);

    // Compton scattering in electron rest frame; with support for polarization if enabled
    if (isCompton)
    {
        const auto& ion =
            _sharedTables ? _sharedTables->ion(static_cast<size_t>(scatinfo->species)) : _ionParamv[scatinfo->species];
        auto* com = _sharedTables ? _sharedTables->com() : _com;
        // transform the wavelength into the rest frame of the electron
        lambda = PhotonPacket::shiftedReceptionWavelength(lambda, pp->direction(), scatinfo->velocity);
        com->peeloffScattering(I, Q, U, V, lambda, ion.Z, ion.N, pp->direction(), bfkobs, bfky, pp);
        lambda = PhotonPacket::shiftedEmissionWavelength(lambda, bfkobs, scatinfo->velocity);
        return false;
    }

    // fluorescence
    else if (isFluo)
    {
        // unpolarized isotropic emission; the bias weight is trivially 1 and there is no contribution to Q, U, V
        I = 1.;

        // update the photon packet wavelength to the (possibly sampled) wavelength of this fluorescence transition
        lambda = scatinfo->lambda;
        lambda = PhotonPacket::shiftedEmissionWavelength(lambda, bfkobs, scatinfo->velocity);
        return true;
    }

    // resonant scattering
    else
    {
        auto* dpf = _sharedTables ? _sharedTables->dpf() : _dpf;
        if (scatinfo->dipole)
            dpf->peeloffScattering(I, Q, U, V, pp->direction(), bfkobs, bfky, pp);
        else
            // isotropic scattering removes polarization, so the contribution is trivially 1
            I = 1.;

        // if coherent (no branching)
        if (scatinfo->lambda == 0.)
            lambda = LyUtils::shiftWavelength(lambda, scatinfo->velocity, pp->direction(), bfkobs);
        // if incoherent (branching)
        else
            lambda = PhotonPacket::shiftedEmissionWavelength(scatinfo->lambda, bfkobs, scatinfo->velocity);

        return false;
    }
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMix::performScattering(double lambda, const MaterialState* state, PhotonPacket* pp) const
{
    // draw a random fluorescence channel and atom velocity, unless a previous peel-off stored this already
    setScatteringInfoIfNeeded(pp, state, lambda);
    auto scatinfo = pp->getScatteringInfo();

    // room for the outgoing direction
    Direction bfknew;

    bool isCompton = _sharedTables ? (scatinfo->species >= 0) : (scatinfo->species < _numElec);
    bool isFluo = _sharedTables ? (scatinfo->species == -1) : (scatinfo->species < _numElec + _numFluo);
    Random* rng = _sharedTables ? _sharedTables->random() : random();

    // Compton scattering, with support for polarization if enabled:
    // determine the new propagation direction and wavelength, and if polarized, update the stokes vector
    if (isCompton)
    {
        const auto& ion =
            _sharedTables ? _sharedTables->ion(static_cast<size_t>(scatinfo->species)) : _ionParamv[scatinfo->species];
        auto* com = _sharedTables ? _sharedTables->com() : _com;
        lambda = PhotonPacket::shiftedReceptionWavelength(lambda, pp->direction(), scatinfo->velocity);
        bfknew = com->performScattering(lambda, ion.Z, ion.N, pp->direction(), pp);
        lambda = PhotonPacket::shiftedEmissionWavelength(lambda, bfknew, scatinfo->velocity);
    }

    // fluorescence, always unpolarized and isotropic
    else if (isFluo)
    {
        // clear the stokes vector (only relevant if polarization support is enabled)
        pp->setUnpolarized();

        // update the photon packet wavelength to the (possibly sampled) wavelength of this fluorescence transition
        lambda = scatinfo->lambda;
        bfknew = rng->direction();
        lambda = PhotonPacket::shiftedEmissionWavelength(lambda, bfknew, scatinfo->velocity);

        // indicate that this packet emulates secondary emission;
        pp->setEmulatedSecondaryOrigin(state->mediumIndex());
    }

    // resonant scattering
    else
    {
        auto* dpf = _sharedTables ? _sharedTables->dpf() : _dpf;
        if (scatinfo->dipole)
        {
            bfknew = dpf->performScattering(pp->direction(), pp);
        }
        else
        {
            bfknew = rng->direction();
            pp->setUnpolarized();
        }

        // if coherent (no branching)
        if (scatinfo->lambda == 0.)
            lambda = LyUtils::shiftWavelength(lambda, scatinfo->velocity, pp->direction(), bfknew);
        // if incoherent (branching)
        else
            lambda = PhotonPacket::shiftedEmissionWavelength(scatinfo->lambda, bfknew, scatinfo->velocity);
    }

    // execute the scattering event in the photon packet
    pp->scatter(bfknew, state->bulkVelocity(), lambda);
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::indicativeTemperature(const MaterialState* /*state*/, const Array& /*Jv*/) const
{
    return temperature();
}

////////////////////////////////////////////////////////////////////
