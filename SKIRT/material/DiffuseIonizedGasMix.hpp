/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef DIFFUSEIONIZEDGASMIX_HPP
#define DIFFUSEIONIZEDGASMIX_HPP

#include "EmittingGasMix.hpp"
#include "GasLineEmission.hpp"
#include "PhotoIonizationSolver.hpp"
#include "StateVariableList.hpp"
#include "StoredTable.hpp"
#include <array>
#include <atomic>

//////////////////////////////////////////////////////////////////////

/** An instance of the DiffuseIonizedGasMix class represents diffuse ionized gas regions (HII
    regions, diffuse ionized gas, ionization fronts) for radiative transfer simulations. The module
    uses a hybrid approach that combines pre-computed Cloudy tables with an inline photoionization
    solver.

    <b>Applicability and naming note</b>

    The class name "DiffuseIonizedGasMix" reflects the module's original motivating application:
    modeling the diffuse ionized medium in cosmological galaxy simulations, where dense HII
    regions are often unresolved and handled by sub-grid prescriptions (Kapoor et al. 2026a; the
    multi-metallicity and per-cell-abundance extensions are presented in Kapoor et al. 2026b).
    The module itself is general-purpose: it operates on the local radiation field and gas
    density in each cell, agnostic to the specific astrophysical context.

    The STAB tables extend to n_H = 10^5 cm^-3 and log U from -6.5 to +1.5, making the module
    applicable across the photoionized-plasma regime, from the diffuse ionized medium
    (n_H << 1 cm^-3) through individual HII regions, planetary nebulae, and dense star-forming
    clumps (n_H up to 10^5 cm^-3).

    The STAB tables for temperature and opacity are pre-computed by running Cloudy on a grid of
    5-bin step-function SEDs that are zero above 6 Ryd; the lookup parameters are the
    ionization parameter log U (integrated from 1 Ryd over the full simulation wavelength grid)
    and four spectral-shape ratios R2-R5 covering 1.0-6.0 Ryd. The inline ionization balance,
    by contrast, is solved by PhotoIonizationSolver directly from the full radiation field
    using Verner photoionization cross-sections extending to keV. As a result, the ion balance
    accommodates any incident SED, but the STAB-based T and opacity ignore any flux above
    6 Ryd. When the radiation-field wavelength grid extends beyond 6 Ryd and the incident SED
    carries significant flux there (e.g. AGN power-law spectra into X-rays), the T and opacity
    lookups become approximate; the size of the bias scales with the fraction of ionizing flux
    that sits in that regime.

    - <b>Temperature and opacity</b> are determined from pre-computed STAB tables based on
      the ionization parameter (log U), a 5-bin spectral characterization (R2-R5),
      metallicity, and gas density.
    - <b>Ionization balance</b> is solved every iteration by the inline PhotoIonizationSolver
      at the STAB-derived temperature, yielding ion fractions for all tracked species (H, He,
      C, N, O, Ne, Mg, Si, S, Fe) and the electron density. Key ion fractions (x_HII, x_NII,
      x_OI, x_OII, x_OIII, x_SII) and the electron number density (n_e, in SI units like all
      other densities) are stored as custom state variables for diagnostics.
    - <b>Emission</b> is computed from the converged radiation field, temperature, and ion
      fractions. GasLineEmission computes the line luminosities, while GasContinuumEmission
      computes the nebular continuum (free-bound, free-free, two-photon). H and He recombination
      lines are obtained from Case B emissivity tables, and collisional lines from the
      statistical-equilibrium solver on the atomic data; Lyman-alpha, which has no table, uses the
      Storey & Hummer 1995 P_B form. The 26 built-in lines (the main H and He recombination lines
      and the optical forbidden lines of [N II], [O I], [O II], [O III] and [S II]) are a subset of
      the full line inventory. By default (\em includeExtendedLines=true), the built-in lines and
      all other lines of the inventory that fall inside the emission wavelength grid are emitted;
      if \em includeExtendedLines is set to false, only the 26 built-in lines are emitted. Both
      settings of \em includeExtendedLines require the AtomsMolecules resources, and a simulation
      without them stops with a fatal error. The ratio of the [O III] 5007 and 4959 line
      luminosities is 2.89, because both lines have the same upper level, and the O III data in
      these resources hold transition probabilities of the same generation as those in Cloudy. The
      relativistic corrections included by Storey & Zeippen (2000) lead to the more accurate value
      of 2.98.
    - <b>Diffuse reemission</b> of absorbed ionizing photons follows Wood, Mathis & Ercolano (2004),
      with pre-tabulated temperature-dependent spectra for H/He Lyman continuum and He two-photon.
      It can be turned off with the \em includeDiffuseReemission option. With reemission, the
      ionization balance of H and He counts the recombinations to all levels (Case A), because the
      photons emitted by recombinations to the ground state are part of the radiation field. Without
      reemission, it excludes the recombinations to the ground state (Case B), which corresponds to
      the assumption that these photons are absorbed close to their point of emission. The
      tabulated opacity, however, always corresponds to a radiation field that includes these
      photons. Turning off reemission while using the tabulated opacity therefore loses about one
      third of the ionizing photons, so that the ionized region becomes too small. Turn off
      reemission only if \em useCloudyOpacity or \em useCloudyTemperature is turned off as well.

    <b>5-Bin Radiation Field Characterization</b>

    The ionizing radiation field is characterized using 5 energy bins:
    - Bin 1: 1.0 - 1.8 Ryd (912 - 506 A)
    - Bin 2: 1.8 - 2.58 Ryd (506 - 353 A)
    - Bin 3: 2.58 - 3.52 Ryd (353 - 259 A)
    - Bin 4: 3.52 - 4.0 Ryd (259 - 228 A)
    - Bin 5: 4.0 - 6.0 Ryd (228 - 152 A)

    The spectral shape is described by four ratios relative to the first bin:
    R2 = J2/J1, R3 = J3/J1, R4 = J4/J1, R5 = J5/J1

    <b>Dual-Table System</b>

    Separate STAB tables for temperature and opacity optimize accuracy across different
    ionization regimes:

    - Standard Table: log U sampling (-4.0, -3.3, -2.6, -2.0, -1.3, -0.6, 0.1, 0.8, 1.5)
      for general ISM (log U >= -4)
    - Transition Table: log U sampling (-6.5, -6.1, -5.7, -5.2, -4.8, -4.4, -4.0)
      for ionization fronts (log U <= -4), capturing radiation hardening at nebular edges.
      The transition table uses broader shape-ratio ranges to capture the harder spectra
      near ionization fronts.

    The appropriate table is automatically selected based on log U. Because the tables meet at log
    U = -4, the values are blended smoothly within 0.3 dex on either side of this common edge.

    Shape ratios outside the range of the tables are clamped to this range. The smallest value of
    log10(R4) is -3.1, which corresponds to a black body of about 31000 K. For the softer radiation
    of a cooler star, the tables yield a temperature that is too high and an opacity that is not
    correct, so that the ionized region becomes too small.

    <b>Cloudy tables versus calculated values</b>

    By default, both the temperature and the opacity are taken from the tables. If \em
    useCloudyOpacity is turned off, the opacity is instead calculated from the ion fractions of the
    ionization balance with the Verner bound-free cross sections. If \em useCloudyTemperature is
    turned off, each cell keeps its imported temperature or the default temperature. In this case,
    the opacity is always calculated from the ion fractions, regardless of the value of \em
    useCloudyOpacity, because the tabulated opacity corresponds to the tabulated temperature.

    <b>Required Input</b>

    The input model must provide spatial distributions of the number density and the metallicity,
    and of the temperature if \em useCloudyTemperature is turned off.

    <b>STAB Table Structure</b>

    - Temperature: 7D (Z, n_H, logU, log10(R2), log10(R3), log10(R4), log10(R5))
    - Opacity: 9D (wavelength, logU, log10(R2), log10(R3), log10(R4), log10(R5), Z, n_H, index)
    - Reemission spectra: 3D (spectrumType, T, wavelength) -> cumulative probability

    <b>Convergence</b>

    Convergence of the primary emission iterations is governed by three criteria. The per-cell
    criterion OR the plateau criterion must pass, AND the global criterion must pass:
    - Per-cell: a cell is "not converged" if the relative change of its temperature, |delta T|/T,
      exceeds \em maxChangeInTemperature, or if the change of its ionization parameter, |delta
      logU| in dex, exceeds \em maxChangeInLogU. The latter corresponds to the same relative change
      of U for every value of U; it is ignored for cells below the log U range of the tables. The
      fraction of not-converged cells must be below \em maxFractionNotConvergedCells. The default
      value of \em maxChangeInLogU is chosen such that Monte Carlo noise causes only one or two
      percent of the cells to fail in a simulation with about 400 photon packets per cell.
    - Plateau: the converged cell fraction is tracked over the last 3 iterations. If the change
      between consecutive values is below \em stabilityConvergenceThreshold (a fraction, displayed
      as percent in the log), convergence is declared even if the per-cell criterion is not met.
      This handles cases where Monte Carlo noise prevents the per-cell fraction from reaching the
      target.
    - Global: the mean relative change per iteration of the total ionized hydrogen, N = sum(nHp*V),
      must be below \em maxChangeInGlobalIonizedH. This prevents false convergence when
      trivially-neutral cells dominate the per-cell count while the ionization structure is still
      evolving. The mean change is measured over the last 3 iterations as |N(i) - N(i-3)| / (3
      N(i)). A steady evolution keeps its full size in this measure, while Monte Carlo noise, which
      affects only both end points, is reduced by a factor of 3. The criterion can pass only after
      3 iterations.

    The plateau and global criteria start again when the spatial grid changes, because values for
    different grids cannot be compared. All fractions and relative changes are specified as values
    between 0 and 1; the log output displays percentages.

    <b>Gas density</b>

    The number density of this mix is the number density of hydrogen plus helium nuclei,
    n = n_H (1 + y_He), with y_He = n_He/n_H the helium abundance of the cell (the imported
    column in PerCell mode, the value implied by the metallicity in SolarScaled mode). The mix
    derives the hydrogen density as n_H = n / (1 + y_He), so a snapshot that lists n_H must be
    multiplied by (1 + y_He) before it is imported as a number density. Accordingly, the mass per
    particle is the mean mass per nucleus, m_p (1 + 4 y_He) / (1 + y_He). Because it is a property
    of the mix rather than of a cell, it uses the y_He of the \em defaultMetallicity value; it
    enters only conversions between number and mass density (for example reported gas masses, or
    a snapshot that lists mass density), not the gas physics.

    <b>Density Ceiling</b>

    If \em maxHydrogenDensity is set to a positive value, the hydrogen number density n_H of each
    cell is limited to that ceiling (in cm^-3) when the medium state is initialized. This lowers
    the number density of the cell itself, and thus also the gas mass and any other quantity
    derived from it. As a result, the ionization parameter (logU), the ionization balance, the
    temperature and opacity STAB lookups, and the emission all use the same density. If the ceiling
    were applied to the STAB lookups only, the ionization parameter would correspond to a higher
    density than the one used for the lookup. The default value is 10^5 cm^-3, matching the upper
    edge of the stab density axis; setting it to 0 disables the ceiling. The log file lists the
    number of cells affected.

    For opacity, cells below the minimum STAB table density are linearly scaled
    (opacity proportional to n). Cells above the maximum table density use StoredTable clamping.
    Cells with log U at or below -6.5, the lower edge of the tables, use the Verner bound-free
    opacity computed from the ion fractions of the ionization balance instead of the table, as all
    cells do when the tabulated opacity is not used.

    <b>Radiation field wavelength grid</b>

    The field averages over the five energy bins (R2-R5) and the ionizing photon flux (log U) are
    computed from the mean intensity stored per radiation field bin, and are exact when the grid has
    bin borders at the energy bin boundaries (1, 1.8, 2.58, 3.52, 4 and 6 Ryd). The ionization
    balance evaluates each bin at its characteristic wavelength, so borders at the ionization edges
    of the tracked ions, and in particular at the hydrogen edge, avoid counting a bin as wholly
    above or below an edge. During setup, the mix warns when an energy bin boundary or the hydrogen
    edge falls inside a bin, and lists the other ionization edges that do.

    Two radiation field wavelength grids are recommended for this mix. Both have borders at the six
    energy bin boundaries and at ionization edges of the tracked ions, as specified below, and
    enough bins in between that the photoionization rates, the hydrogen and helium photoheating and
    the absorption in the transport are within 2 %, and the power absorbed by dust within 1 %, of a
    fine reference grid, for blackbody fields of 30 to 50 kK behind H I columns up to
    \f$10^{18}\,\mathrm{cm}^{-2}\f$. The medium grid (70 bins) has borders at the edges of H, He, C,
    N, O, Ne and S and is the default choice. The fine grid (83 bins) adds the edges of Mg, Si and
    Fe, so that every ionization edge of the tracked ions that falls within the grid has a border;
    use it when the lines of these elements matter. Both grids start at 0.0092 micron, so edges
    above 135 eV lie outside them and have no border. Save the borders of the chosen grid as a text
    file and use it as:

    \verbatim
    <radiationFieldWLG type="DisjointWavelengthGrid">
        <FileBorderWavelengthGrid filename="dig_rf_grid_medium.txt" characteristic="Logarithmic"/>
    </radiationFieldWLG>
    \endverbatim

    The borders match the band boundaries and edge energies used in this class; the setup check
    reports any border that no longer matches them.

    Medium grid (71 borders, micron):

    \verbatim
    0.0091882500
    0.0098244214
    0.0103412919
    0.0106098368
    0.0108853554
    0.0117418171
    0.0121949959
    0.0126656653
    0.0127660830
    0.0139243820
    0.0151877764
    0.0155906237
    0.0160041562
    0.0160165609
    0.0175477571
    0.0183674044
    0.0192253370
    0.0195373776
    0.0202543879
    0.0209977120
    0.0217683158
    0.0221641589
    0.0225672002
    0.0227816647
    0.0242853361
    0.0250739902
    0.0258882553
    0.0261294411
    0.0262067635
    0.0302695796
    0.0353030177
    0.0353204103
    0.0355969561
    0.0386139068
    0.0418865534
    0.0438740698
    0.0459558938
    0.0481365004
    0.0492653033
    0.0498395927
    0.0504205767
    0.0506259215
    0.0508548802
    0.0531436768
    0.0575065853
    0.0634692500
    0.0700501632
    0.0773134293
    0.0853297990
    0.0910309824
    0.0911266587
    0.0911648515
    0.1101103002
    0.1196758668
    0.1587769964
    0.1828849982
    0.2106534530
    0.2426381481
    0.2794792589
    0.3707921945
    0.4919393735
    0.6526683970
    1.1488268704
    1.5241776371
    2.0221649835
    3.5594146741
    6.2652814808
    7.2165743031
    8.3123072493
    9.5744114736
    11.0281480600
    \endverbatim

    Fine grid (84 borders, micron):

    \verbatim
    0.0091882500
    0.0098244214
    0.0099187358
    0.0103908116
    0.0106352093
    0.0108853554
    0.0113434765
    0.0119153580
    0.0125160709
    0.0126656653
    0.0127660830
    0.0139243820
    0.0151877764
    0.0154709506
    0.0160041562
    0.0160165609
    0.0165290225
    0.0178262735
    0.0185125934
    0.0192253370
    0.0195373776
    0.0202543879
    0.0209977120
    0.0217683158
    0.0221641589
    0.0225672002
    0.0226248536
    0.0227816647
    0.0242853361
    0.0250739902
    0.0258882553
    0.0261294411
    0.0262067635
    0.0274665924
    0.0302695796
    0.0353030177
    0.0353204103
    0.0355969561
    0.0370212595
    0.0386984459
    0.0404516144
    0.0418865534
    0.0459558938
    0.0481365004
    0.0492653033
    0.0498395927
    0.0504205767
    0.0506259215
    0.0508548802
    0.0531436768
    0.0575065853
    0.0660363530
    0.0707645632
    0.0758313138
    0.0765807276
    0.0824363019
    0.0853297990
    0.0910309824
    0.0911266587
    0.0911648515
    0.1101103002
    0.1196758668
    0.1349131784
    0.1432446036
    0.1520905275
    0.1569023007
    0.1621556343
    0.1850119894
    0.2110900207
    0.2408438339
    0.2747915422
    0.3577165393
    0.4656661608
    0.6061921927
    0.7891253550
    1.3372645004
    1.7408164215
    2.2661498997
    3.8402540158
    6.5077561320
    7.4250451627
    8.4716290147
    9.6657322063
    11.0281480600
    \endverbatim

    <b>Abundances and gas-phase depletion</b>

    The metallicity and per-cell element abundances supplied to this mix are
    interpreted as total values, including atoms that are locked up in dust.
    The temperature and opacity tables shipped with this mix were generated by
    Cloudy runs in which a fraction of the heavy elements was placed in the dust
    phase following the recipe of Gunasekera et al. (2023), based on the
    Jenkins (2009) depletion pattern at F* = 0.5 with no depletion applied to
    sulfur. The line-emission and ionization-balance step inside
    this mix applies that same gas-phase fraction to the abundance vector before
    it is used, so the analytical step is consistent with the physics in the
    tables. Inputs must therefore be total abundances; subtracting dust before
    passing them in would apply the depletion twice.

    The abundanceMode enum selects how metal and helium abundances are handed to
    the analytical PIO/emission solver: SolarScaled uses the same prescription
    the stabs were built with (solar pattern * Zfrac * g(dN,dC) for metals,
    Gutkin Y(Z) for helium), so emission is fully self-consistent with the
    tabulated T and kappa. PerCell uses the snapshot's abundances in the
    emission calculation via 9 imported columns (8 metals + He); the stab
    T/kappa stay on the Gutkin baseline.

    For an imported medium, the mix imports the metallicity, followed by the temperature if \em
    useCloudyTemperature is turned off, and in PerCell mode by the 9 abundance columns. For a
    geometric medium, it uses the configured default metallicity and temperature; PerCell mode then
    is not available. If \em useCloudyTemperature is turned on, the default temperature serves for
    both types of media as the initial temperature, which is replaced by the tabulated value in the
    first update of the medium state. The metallicity and the temperature are stored in the custom
    state variables with the standard names \c Z and \c T.
*/
class DiffuseIonizedGasMix : public EmittingGasMix
{
    /** Selects how metal and helium abundances are handed to the analytical
        emission solver. See the class documentation section "Abundances and
        gas-phase depletion" for the full description. */
    ENUM_DEF(AbundanceMode, SolarScaled, PerCell)
        ENUM_VAL(AbundanceMode, SolarScaled, "solar pattern scaled by metallicity")
        ENUM_VAL(AbundanceMode, PerCell, "per-cell abundances imported from the snapshot")
    ENUM_END()

    ITEM_CONCRETE(DiffuseIonizedGasMix, EmittingGasMix, "a diffuse ionized gas mix including emission")
        ATTRIBUTE_TYPE_INSERT(DiffuseIonizedGasMix, "CustomMediumState,DynamicState")

        PROPERTY_DOUBLE(defaultMetallicity, "the default metallicity of the gas")
        ATTRIBUTE_MIN_VALUE(defaultMetallicity, "]0")
        ATTRIBUTE_MAX_VALUE(defaultMetallicity, "0.2]")
        ATTRIBUTE_DEFAULT_VALUE(defaultMetallicity, "0.02")
        ATTRIBUTE_DISPLAYED_IF(defaultMetallicity, "Level2")

        PROPERTY_DOUBLE(defaultTemperature,
                        "the default gas temperature, or the initial one if the Cloudy tables are used")
        ATTRIBUTE_QUANTITY(defaultTemperature, "temperature")
        ATTRIBUTE_MIN_VALUE(defaultTemperature, "[1000")
        ATTRIBUTE_MAX_VALUE(defaultTemperature, "20000]")
        ATTRIBUTE_DEFAULT_VALUE(defaultTemperature, "10000")
        ATTRIBUTE_DISPLAYED_IF(defaultTemperature, "Level2")

        PROPERTY_BOOL(useCloudyTemperature, "use the Cloudy-tabulated temperature rather than a fixed temperature")
        ATTRIBUTE_DEFAULT_VALUE(useCloudyTemperature, "true")
        ATTRIBUTE_DISPLAYED_IF(useCloudyTemperature, "Level3")

        PROPERTY_BOOL(useCloudyOpacity, "use the Cloudy-tabulated opacity rather than the Verner bound-free opacity")
        ATTRIBUTE_DEFAULT_VALUE(useCloudyOpacity, "useCloudyTemperature:true;false")
        ATTRIBUTE_RELEVANT_IF(useCloudyOpacity, "useCloudyTemperature")
        ATTRIBUTE_DISPLAYED_IF(useCloudyOpacity, "Level3")

        // ===== Abundance specification (metals + helium, for analytical emission solver) =====
        // T/kappa stabs always use the Gutkin baseline regardless of this setting.
        PROPERTY_ENUM(abundanceMode, AbundanceMode, "the abundance specification for the emission solver")
        ATTRIBUTE_DEFAULT_VALUE(abundanceMode, "SolarScaled")
        ATTRIBUTE_DISPLAYED_IF(abundanceMode, "Level2")

        // Range matches the (delta_N, delta_C) cross sampled in the multiZ stab DeltaMap:
        // delta_N in [-1.5, +1.0], delta_C in [-1.0, +1.0]. Values outside the cross are
        // endpoint-clamped at runtime.
        PROPERTY_DOUBLE(solarScalingN,
                        "the nitrogen scaling factor on the solar pattern times Zfrac (SolarScaled mode)")
        ATTRIBUTE_MIN_VALUE(solarScalingN, "[0.03162")
        ATTRIBUTE_MAX_VALUE(solarScalingN, "10.0]")
        ATTRIBUTE_DEFAULT_VALUE(solarScalingN, "1")
        ATTRIBUTE_RELEVANT_IF(solarScalingN, "abundanceModeSolarScaled")
        ATTRIBUTE_DISPLAYED_IF(solarScalingN, "Level2")

        PROPERTY_DOUBLE(solarScalingC, "the carbon scaling factor on the solar pattern times Zfrac (SolarScaled mode)")
        ATTRIBUTE_MIN_VALUE(solarScalingC, "[0.1")
        ATTRIBUTE_MAX_VALUE(solarScalingC, "10.0]")
        ATTRIBUTE_DEFAULT_VALUE(solarScalingC, "1")
        ATTRIBUTE_RELEVANT_IF(solarScalingC, "abundanceModeSolarScaled")
        ATTRIBUTE_DISPLAYED_IF(solarScalingC, "Level2")

        PROPERTY_DOUBLE(maxChangeInTemperature, "the maximum relative change of T per cell for convergence")
        ATTRIBUTE_MIN_VALUE(maxChangeInTemperature, "[0")
        ATTRIBUTE_MAX_VALUE(maxChangeInTemperature, "1]")
        ATTRIBUTE_DEFAULT_VALUE(maxChangeInTemperature, "0.01")
        ATTRIBUTE_DISPLAYED_IF(maxChangeInTemperature, "Level2")

        PROPERTY_DOUBLE(maxChangeInLogU, "the maximum change of logU per cell for convergence, in dex")
        ATTRIBUTE_MIN_VALUE(maxChangeInLogU, "[0")
        ATTRIBUTE_MAX_VALUE(maxChangeInLogU, "10]")
        ATTRIBUTE_DEFAULT_VALUE(maxChangeInLogU, "0.03")
        ATTRIBUTE_DISPLAYED_IF(maxChangeInLogU, "Level2")

        PROPERTY_DOUBLE(maxFractionNotConvergedCells, "the maximum fraction of cells allowed to not converge")
        ATTRIBUTE_MIN_VALUE(maxFractionNotConvergedCells, "[0")
        ATTRIBUTE_MAX_VALUE(maxFractionNotConvergedCells, "1]")
        ATTRIBUTE_DEFAULT_VALUE(maxFractionNotConvergedCells, "0.1")
        ATTRIBUTE_DISPLAYED_IF(maxFractionNotConvergedCells, "Level2")

        PROPERTY_DOUBLE(stabilityConvergenceThreshold, "the convergence threshold on the converged-cell fraction")
        ATTRIBUTE_MIN_VALUE(stabilityConvergenceThreshold, "[0")
        ATTRIBUTE_MAX_VALUE(stabilityConvergenceThreshold, "1]")
        ATTRIBUTE_DEFAULT_VALUE(stabilityConvergenceThreshold, "0.005")
        ATTRIBUTE_DISPLAYED_IF(stabilityConvergenceThreshold, "Level3")

        PROPERTY_DOUBLE(maxChangeInGlobalIonizedH, "the maximum mean relative change of the total ionized hydrogen")
        ATTRIBUTE_MIN_VALUE(maxChangeInGlobalIonizedH, "[0")
        ATTRIBUTE_MAX_VALUE(maxChangeInGlobalIonizedH, "1]")
        ATTRIBUTE_DEFAULT_VALUE(maxChangeInGlobalIonizedH, "0.001")
        ATTRIBUTE_DISPLAYED_IF(maxChangeInGlobalIonizedH, "Level2")

        // Diffuse reemission
        PROPERTY_BOOL(includeDiffuseReemission, "include diffuse reemission of absorbed ionizing radiation")
        ATTRIBUTE_DEFAULT_VALUE(includeDiffuseReemission, "true")
        ATTRIBUTE_DISPLAYED_IF(includeDiffuseReemission, "Level3")

        PROPERTY_DOUBLE(maxHydrogenDensity,
                        "the maximum hydrogen number density of a cell in cm^-3, or zero for no limit")
        ATTRIBUTE_MIN_VALUE(maxHydrogenDensity, "[0")
        ATTRIBUTE_DEFAULT_VALUE(maxHydrogenDensity, "100000")
        ATTRIBUTE_DISPLAYED_IF(maxHydrogenDensity, "Level2")

        PROPERTY_DOUBLE(maxEmissionWavelength, "the upper limit of the gas emission wavelength grid")
        ATTRIBUTE_QUANTITY(maxEmissionWavelength, "wavelength")
        ATTRIBUTE_MIN_VALUE(maxEmissionWavelength, "1 micron")
        ATTRIBUTE_MAX_VALUE(maxEmissionWavelength, "1 m")
        ATTRIBUTE_DEFAULT_VALUE(maxEmissionWavelength, "1000 micron")
        ATTRIBUTE_DISPLAYED_IF(maxEmissionWavelength, "Level3")

        PROPERTY_INT(numEmissionWavelengths, "the number of bins in the gas emission wavelength grid")
        ATTRIBUTE_MIN_VALUE(numEmissionWavelengths, "50")
        ATTRIBUTE_MAX_VALUE(numEmissionWavelengths, "2000")
        ATTRIBUTE_DEFAULT_VALUE(numEmissionWavelengths, "250")
        ATTRIBUTE_DISPLAYED_IF(numEmissionWavelengths, "Level3")

        PROPERTY_BOOL(includeExtendedLines, "add the extended line inventory to the built-in lines")
        ATTRIBUTE_DEFAULT_VALUE(includeExtendedLines, "true")
        ATTRIBUTE_DISPLAYED_IF(includeExtendedLines, "Level3")

    ITEM_END()

    //============= Construction - Setup - Destruction =============

protected:
    /** This function opens the STAB tables for temperature and opacity (Standard and Transition) if
        they are used, loads the reemission spectra table if diffuse reemission is enabled,
        initializes wavelength boundaries for the 5-bin calculation, builds the continuum emission
        wavelength grid, and initializes the PhotoIonizationSolver used for computing ion fractions
        at emission time. */
    void setupSelfBefore() override;

    //======== Capabilities =======

public:
    /** Returns true, indicating that this material mix has state variables beyond number density */
    bool hasExtraSpecificState() const override;

    /** Returns DynamicStateType::Primary, indicating that this material mix has a dynamic
        medium state with updates that are considered to affect primary emission. */
    DynamicStateType hasDynamicMediumState() const override;

    /** Returns true because emission is handled as continuous spectrum */
    bool hasContinuumEmission() const override;

    /** Returns true if this material mix supports scattering (for diffuse reemission). */
    bool hasScattering() const;

    /** This function returns true when diffuse reemission is turned on. */
    bool hasScatteringDispersion() const override;

    /** Returns a wavelength grid for the emission spectrum */
    DisjointWavelengthGrid* emissionWavelengthGrid() const override;

    //======== Medium state setup =======

public:
    /** Returns descriptors for snapshot-import columns required by this material mix: the
        metallicity, followed by the temperature if the tabulated temperature is not used, and, when
        abundanceMode=PerCell, by 9 columns: 8 metal n_X/n_H ratios (C, N, O, Ne, Mg, Si, S, Fe)
        followed by n_He/n_H. */
    vector<SnapshotParameter> parameterInfo() const override;

    /** Returns the list of state variables used by this material mix, assembled during setup.
        Each variable has a short name: \c Z and \c T (the standard names), \c y_He (helium
        abundance), \c x_HI and \c x_HeI (hydrogen and helium neutral fractions), \c logU
        (ionization parameter), \c logR2 to \c logR5 (log ratio parameters), \c n_HII (ionized
        hydrogen number density), \c x_HII, \c x_NII, \c x_OI, \c x_OII, \c x_OIII, and \c x_SII
        (ion fractions), \c n_e (electron number density), \c nHII_x_NII, \c nHII_x_OIII, and \c
        nHII_x_SII (ion fractions weighted by the ionized hydrogen density), and, with per-cell
        abundances, \c y_C, \c y_N, \c y_O, \c y_Ne, \c y_Mg, \c y_Si, \c y_S, and \c y_Fe
        (metal abundances relative to hydrogen by number). The opacity tables are array
        variables: \c kappa_ext (extinction opacity) and \c f_reem (effective reemission
        fraction). */
    const StateVariableList& specificStateVariableInfo() const override;

    /** Initializes specific state variables from imported or default values. */
    void initializeSpecificState(MaterialState* state, const Array& params) const override;

    //======== Medium state updates =======

    /** Updates the ionization parameter, the 5-bin ratio parameters, the temperature (if the
        tabulated temperature is used), the ionization fractions, and the opacities based on the
        radiation field. The returned status indicates whether the cell has converged, based on the
        relative change of the temperature and the change of the ionization parameter in dex. */
    UpdateStatus updateSpecificState(MaterialState* state, const Array& Jv) const override;

    /** Determines if the medium state has converged, based on the fraction of converged cells, the
        plateau of that fraction over the last three iterations on the current grid, and the mean
        change per iteration of the volume integral of the ionized hydrogen density over the last
        three iterations on the current grid. The fraction of converged cells and the change of the
        ionized hydrogen in each iteration are kept in series of the iteration history with grid
        lifetime; the volume integrals of the ionized hydrogen density and of the n_HII-weighted
        ion fractions are aggregates recorded by the medium system. The first invocation also logs
        the number of cells affected by the density ceiling and by the limits of the abundance
        tables, as counted by initializeSpecificState(). */
    bool isSpecificStateConverged(int numCells, int numUpdated, int numNotConverged,
                                  HistoryScope history) const override;

    //======== Low-level material properties =======

public:
    /** Returns the mean mass of a gas particle (weighted by composition). */
    double mass() const override;

    /** Returns a representative absorption cross section (in m2). */
    double sectionAbs(double lambda) const override;

    /** Returns the scattering cross section (zero for this material). */
    double sectionSca(double lambda) const override;

    /** Returns the total extinction cross section (equals absorption for this material). */
    double sectionExt(double lambda) const override;

    //======== High-level photon life cycle =======

    /** Returns the absorption opacity based on gas neutral fractions. */
    double opacityAbs(double lambda, const MaterialState* state, const PhotonPacket* pp) const override;

    /** Returns scattering opacity for diffuse reemission if enabled. */
    double opacitySca(double lambda, const MaterialState* state, const PhotonPacket* pp) const override;

    /** Returns the extinction opacity (equals absorption for this material). */
    double opacityExt(double lambda, const MaterialState* state, const PhotonPacket* pp) const override;

    /** Performs peel-off scattering for diffuse reemission. Returns false: no
        fluorescence-as-secondary-emission. */
    bool peeloffScattering(double& I, double& Q, double& U, double& V, double& lambda, Direction bfkobs, Direction bfky,
                           const MaterialState* state, const PhotonPacket* pp) const override;

    /** Performs scattering event including possible diffuse reemission. */
    void performScattering(double lambda, const MaterialState* state, PhotonPacket* pp) const override;

    //======== Secondary emission =======

    /** Returns the continuum emission spectrum (free-bound, free-free, two-photon). */
    Array emissionSpectrum(const MaterialState* state, const Array& Jv) const override;

    /** Returns true: DIG emits discrete emission lines computed from PIO-style ion balance. */
    bool hasLineEmission() const override;

    /** Returns the rest-frame wavelength centers of all emission lines. */
    Array lineEmissionCenters() const override;

    /** Returns the particle masses for thermal line broadening. */
    Array lineEmissionMasses() const override;

    /** Returns the per-line luminosities [W] computed from T, ne, and ion fractions. */
    Array lineEmissionSpectrum(const MaterialState* state, const Array& Jv) const override;

    /** Returns the temperature stored in the specified material state. */
    double indicativeTemperature(const MaterialState* state, const Array& Jv) const override;

    //======== 5-Bin Radiation Field Characterization =======

private:
    /** Updates the temperature of a cell from the STAB tables, or sets it to a floor value if the
        radiation field is too weak. */
    void updateTemperatureFromStab(MaterialState* state) const;

    /** Calculates the 5-bin ratio parameters R2, R3, R4, and R5 from the radiation field. */
    void calculate5BinRatioParameters(const Array& Jv, double& logR2, double& logR3, double& logR4,
                                      double& logR5) const;

    /** Returns the average intensity in each of the five energy bins. */
    std::array<double, 5> calculateBinAverages(const Array& Jv) const;

    /** Converts an energy in Rydberg to a wavelength in meters. */
    double rydbergToWavelength(double energy_ryd) const;

    //======== Reemission =======

    /** This data type holds the per-channel reemission probabilities for a cell and wavelength. It
        is defined in the implementation file along with the channel enumeration and the number of
        channels, none of which is needed outside this class's own translation unit. */
    struct ReemissionData;

    /** This data type holds the weight of each reemission channel and the sum of these weights. It
        is defined in the implementation file for the same reason as ReemissionData. */
    struct ReemissionWeights;

    /** Calculates the reemission probabilities for a cell and wavelength (adapted from CMACIONIZE).
        The results are marked as invalid if there is no reemission. */
    void calculateReemissionProbabilities(const MaterialState* state, double lambda, ReemissionData& data) const;

    /** Randomly selects a reemission channel for a cell and wavelength, and returns its index, or
        -1 if the photon packet is absorbed without reemission. */
    int selectReemissionChannel(const MaterialState* state, double lambda, const PhotonPacket* pp) const;

    /** Returns the weight of each reemission channel for the given probabilities. The sum of the
        weights, which does not exceed one, is the total reemission probability. */
    ReemissionWeights reemissionChannelWeights(const MaterialState* state, const ReemissionData& data) const;

    /** Returns a random wavelength sampled from the tabulated reemission spectrum of the given type
        at the given temperature. */
    double sampleFromTemperatureDependentSpectrum(int spectrumType, double temperature, Random* random) const;

    /** Interpolates the tabulated reemission spectrum of the given type at the given temperature,
        and stores the wavelengths and the normalized cumulative distribution. */
    void interpolateReemissionSpectrum(int spectrumType, double temperature, vector<double>& wavelengths,
                                       vector<double>& cumulativeDist) const;

    /** Returns a random wavelength sampled from the hydrogen Lyman continuum. */
    double sampleHydrogenLymanContinuum(double temperature) const;

    /** Returns a random wavelength sampled from the helium Lyman continuum. */
    double sampleHeliumLymanContinuum(double temperature) const;

    /** Returns a random wavelength sampled from the helium two-photon continuum. */
    double sampleHeliumTwoPhotonContinuum(double temperature) const;

    /** Returns the hydrogen photoionization cross section (in m2) from Verner+ 96. */
    double getHydrogenCrossSection(double frequency) const;

    /** Returns the helium photoionization cross section (in m2) from Verner+ 96. */
    double getHeliumCrossSection(double frequency) const;

    //======== Opacity =======

    /** Pre-computes the opacity arrays of a cell for the radiation field wavelength grid. The ion
        fractions argument can be the null pointer if there is no solution of the ionization
        balance. */
    void precomputeOpacityArrays(MaterialState* state, const PhotoIonizationSolver::IonFractions* solverIonFracs) const;

    /** Returns the opacity interpolated from the pre-computed state variables. The value of \em
        opacityType is 0 for absorption, 1 for scattering, and 2 for extinction. The function does
        not interpolate across the ionization edges of H I and He I, where the opacity jumps. */
    double interpolateOpacityFromState(double lambda, const MaterialState* state, int opacityType) const;

    /** Initializes the opacity wavelength grid from the radiation field wavelength grid. This
        function is called during setup. */
    void initializeOpacityWavelengthGrid();

    //======== Cell properties =======

    /** Returns the logarithm of the ionization parameter for the given radiation field and hydrogen
        number density. */
    double calculateIonizationParameter(const Array& Jv, double nH) const;

    /** Converts a total number density to a hydrogen number density. */
    double convertTotalDensityToHydrogenDensity(double n_total, double He_abundance) const;

    /** Returns the 8-element metal abundance vector of a cell, {n_C, n_N, n_O, n_Ne, n_Mg, n_Si,
        n_S, n_Fe} (number ratios n_X/n_H), for the analytical PIO/emission solver. In SolarScaled
        mode the vector is computed analytically from solar pattern * Zfrac * g * scalings; in
        PerCell mode it is read from custom state slots that were filled at init from snapshot
        params. In both modes, the gas-phase depletion factors are applied. */
    PhotoIonizationSolver::MetalAbundances buildPerCellAbundances(const MaterialState* state) const;

    /** Resolves a cell's (dN, dC) abundance perturbation relative to solar*Zfrac. SolarScaled mode
        returns log10 of solarScalingN/C; PerCell mode derives from the imported (n_N, n_C / n_H)
        and the cell metallicity. */
    void computeCellDeltas(const MaterialState* state, double& dN, double& dC) const;

    /** Brackets a query value on a sorted delta-axis (axis_values, axis_deltaIds). Endpoint-clamps
        outside the cross. Returns the two delta_id indices into the stab and the linear weight w
        such that reconstructed(value) = (1-w)*tab(deltaIdLo) + w*tab(deltaIdHi). */
    void bracketDeltaAxis(double value, const vector<double>& axis_values, const vector<int>& axis_deltaIds,
                          int& deltaIdLo, int& deltaIdHi, double& w) const;

    //======== Dual-table system =======

    /** The table or tables to be used for a given ionization parameter. */
    enum class TableSelection { Standard, Transition, Blend };

    /** Selects which table to use based on the ionization parameter. */
    TableSelection selectTable(double logU) const;

    /** Returns the weight for the transition table (0-1). */
    double getBlendingWeight(double logU) const;

    //======================== Data Members ========================

    // Each cell stores the extinction opacity at the ionizing grid points (all other grid points hold zero opacity by
    // construction) and the effective re-emission fraction at the grid points of the re-emission range, as array
    // state variables (see the handles below); the absorption and scattering opacities follow from these two
    int _numIonizingOpacityPoints = 0;     // grid points 0 .. n-1 have lambda <= _lambdaLow
    int _firstReemissionOpacityPoint = 0;  // first grid point with _lambdaBin5 <= lambda <= _lambdaH
    int _numReemissionOpacityPoints = 0;   // zero without diffuse reemission

    // Radiation field wavelength grid caching
    Array _opacityWavelengthGrid;       // Cached wavelength grid for opacity calculations
    double _opacityMinWavelength = 0.;  // left border of the first radiation field bin

    // Dual tables for Standard and Transition regions (multiZ axes).
    StoredTable<8> _standardTemperatureTable;    // 8D Standard temperature: Z,n_H,logU,logR2..5,delta_id
    StoredTable<7> _transitionTemperatureTable;  // 7D Transition temperature: Z,n_H,logU,logR2..5
    StoredTable<9> _standardOpacityTable;        // 9D Standard opacity: lambda,logU,logR2..5,Z,n_H,delta_id
    StoredTable<8> _transitionOpacityTable;      // 8D Transition opacity: lambda,logU,logR2..5,Z,n_H
    StoredTable<3> _reemissionSpectraTable;      // 3D cumulative probability table

    // Delta-map table for the multiZ stab (loaded whenever the temperature stab is on).
    // One StoredTable instance per quantity; both share the same underlying file resource.
    StoredTable<1> _deltaNMapTable;  // 1D map: delta_id -> delta_N (dex)
    StoredTable<1> _deltaCMapTable;  // 1D map: delta_id -> delta_C (dex)
    // Stab dN/dC cross axes for separable bracket+linterp reconstruction (built at setup).
    // _dNAxisValues is sorted; _dNAxisDeltaIds holds the corresponding delta_id index in the stab.
    vector<double> _dNAxisValues;
    vector<int> _dNAxisDeltaIds;
    vector<double> _dCAxisValues;
    vector<int> _dCAxisDeltaIds;
    int _deltaIdCenter = -1;  // delta_id of the (dN=0, dC=0) center slice
    double _stabDNmin = 0.;
    double _stabDNmax = 0.;
    double _stabDCmin = 0.;
    double _stabDCmax = 0.;

    // Wavelength boundaries for different ionization thresholds
    double _lambdaH = 0;   // Hydrogen ionization threshold wavelength (1 Ryd)
    double _lambdaHe = 0;  // Helium ionization threshold wavelength (~1.8 Ryd)

    // 5-bin wavelength boundaries (calculated from energy boundaries)
    double _lambdaBin1 = 0;  // 1.00 Ryd boundary
    double _lambdaBin2 = 0;  // 1.80 Ryd boundary
    double _lambdaBin3 = 0;  // 2.58 Ryd boundary
    double _lambdaBin4 = 0;  // 3.52 Ryd boundary
    double _lambdaBin5 = 0;  // 4.00 Ryd boundary
    double _lambdaBin6 = 0;  // 6.00 Ryd boundary

    // Radiation field bins assigned to each of the five energy bins (by characteristic wavelength), and the summed
    // width of those bins, set up once from the radiation field wavelength grid
    std::array<vector<int>, 5> _energyBinRFBins;
    std::array<double, 5> _energyBinRFWidth{};

    // Wavelength bounds
    double _lambdaLow = 0;   // Low energy cutoff @ 912 A
    double _lambdaHigh = 0;  // High energy cutoff @ 152 A

    // Emission wavelength grid
    DisjointWavelengthGrid* _emissionWavelengthGrid = nullptr;

    // Cached density ceiling in m^-3 (0 = disabled), set in setupSelfBefore from maxHydrogenDensity
    double _maxNH_m3 = 0.;

    // Diagnostic numbers of cells, counted in initializeSpecificState() by parallel threads, and logged during the
    // first invocation of isSpecificStateConverged(). Cells with imported N and C abundances outside the range covered
    // by the cross of the stored table get T/kappa values clamped to the end points of the table. These data members
    // are mutable because these functions are const; they serve only for logging and do not affect the results.
    mutable std::atomic<int> _numCellsCapped{0};       // cells with a density capped to the ceiling
    mutable std::atomic<int> _numCellsPerCell{0};      // cells with imported per-cell abundances
    mutable std::atomic<int> _numCellsOutOfCrossN{0};  // ... of which the N abundance is outside of the cross
    mutable std::atomic<int> _numCellsOutOfCrossC{0};  // ... of which the C abundance is outside of the cross
    mutable bool _cellCountsLogged{false};             // becomes true when the numbers have been logged

    // Cached upper edge of the transition table's logU axis, where it meets the standard
    // table, set in setupSelfBefore. Used when selecting between the two tables.
    double _transitionLogUMax = 0.;

    // Specific state variables and their handles, assembled in setupSelfBefore
    StateVariableList _variables;
    StateScalar _metallicity;
    StateScalar _temperature;
    StateScalar _heliumAbundance;
    StateScalar _hNeutralFraction;
    StateScalar _heNeutralFraction;
    StateScalar _ionizationParameter;
    StateScalar _logR2;                    // log10(R2) ratio parameter
    StateScalar _logR3;                    // log10(R3) ratio parameter
    StateScalar _logR4;                    // log10(R4) ratio parameter
    StateScalar _logR5;                    // log10(R5) ratio parameter
    StateScalar _nHIonized;                // ionized hydrogen number density (for global convergence criterion)
    vector<StateScalar> _ionFracDiag;      // diagnostic ion fractions and electron density (per-cell)
    vector<StateScalar> _ionFracAgg;       // n_HII-weighted ion fraction aggregates (numbervolumedensity)
    vector<StateScalar> _metalAbundances;  // 8 per-cell metal n_X/n_H values (only when abundanceMode=PerCell)
    StateArray _opacityExt;                // extinction opacity at the ionizing grid points
    StateArray _reemissionFractions;       // effective re-emission fraction at the grid points of that range

    // True if the opacity is taken from the Cloudy tables, which requires that the temperature is as well (set in
    // setupSelfBefore)
    bool _useTabulatedOpacity = false;

    // Cached lower density bound for opacity scaling (set in setupSelfBefore)
    double _nHMinOpacity = 0;

    // PIO-style emission: solver for computing ion fractions from Jv + T
    PhotoIonizationSolver _emissionSolver;

    // Line inventory, Case B tables and atomic models shared by the line-emission calculations
    // below; owning this instance (rather than sharing process-global state) means its resources
    // are released when this DiffuseIonizedGasMix instance is, not at unspecified static
    // destruction order
    GasLineEmission _gasLineEmission;

    // Line emission data (initialized in setupSelfBefore)
    int _numLines = 0;
    Array _lineCenters;
    Array _lineMasses;
    // registry indices of the lines this mix emits: all built-in lines plus the
    // extended-inventory lines that fall inside the emission wavelength grid
    vector<int> _activeLines;
    // solve groups: active-line indices per atomic-model slot (one level-population solve per
    // group per cell), with each line's transition index; lines without a model use the
    // per-line path
    vector<int> _groupSlots;
    vector<vector<int>> _groupLines;
    vector<int> _lineTransitions;
    vector<int> _lineGroup;  // group index per active line, -1 = per-line path
};

//////////////////////////////////////////////////////////////////////

#endif  // DIFFUSEIONIZEDGASMIX_HPP
