# //////////////////////////////////////////////////////////////////
# ///     The SKIRT project -- advanced radiative transfer       ///
# ///       © Astronomical Observatory, Ghent University         ///
# //////////////////////////////////////////////////////////////////

# ------------------------------------------------------------------
# Builds a library with MediumSystem, the classes holding its options
# (for photon packets, sampling, the radiation field, iterations,
# dust emission, ...), and its SelfHeatingRebalancer; the Medium
# component hierarchy and the material normalization classes; the
# SpatialGrid hierarchy with its tree policies and the 1D Mesh
# hierarchy; the criteria and conditions for dynamic grid refinement
# (RefinementCriterion, RefinementCondition); the dynamic state recipe
# classes; the spatial cell library classes; and SecondarySourceSystem
# with the secondary source classes.
# ------------------------------------------------------------------

# set the target name
set(TARGET medium)

# list the source files in this directory
file(GLOB SOURCES "*.cpp")
file(GLOB HEADERS "*.hpp")

# create the library target
add_library(${TARGET} STATIC ${SOURCES} ${HEADERS})

# add SMILE library dependencies
target_link_libraries(${TARGET} schema fundamentals)
include_directories(../../SMILE/schema ../../SMILE/fundamentals)

# add direct SKIRT library dependencies
target_link_libraries(${TARGET} field geometry material mpi tetgen tools utils wavelength)
include_directories(../field ../geometry ../material ../mpi ../tools ../utils ../wavelength)
include_directories(SYSTEM ../tetgen)  # suppress warnings in tetgen header

# add indirect SKIRT library dependencies (needed transitively via the direct ones above)
target_link_libraries(${TARGET} fitsio grain voro)
include_directories(../fitsio ../grain ../voro)

# adjust C++ compiler flags to our needs
include("../../SMILE/build/CompilerFlags.cmake")
