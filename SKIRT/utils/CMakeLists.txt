# //////////////////////////////////////////////////////////////////
# ///     The SKIRT project -- advanced radiative transfer       ///
# ///       © Astronomical Observatory, Ghent University         ///
# //////////////////////////////////////////////////////////////////

# ------------------------------------------------------------------
# Builds a library with utility classes and interfaces used in SKIRT
# that do not depend on any SKIRT code outside this library itself,
# and thus not on SimulationItem: vectors, positions, directions, boxes
# and other geometric helpers; the photon packet, its path, and its
# polarization state; constants, special functions, and numerical
# recipes; low-level helpers for parallel execution; pure interfaces
# offered by simulation items; and small enumerations and descriptors
# shared by several libraries (e.g. QuantityKind, SnapshotParameter).
# ------------------------------------------------------------------

# set the target name
set(TARGET utils)

# list the source files in this directory
file(GLOB SOURCES "*.cpp")
file(GLOB HEADERS "*.hpp")

# create the library target
add_library(${TARGET} STATIC ${SOURCES} ${HEADERS})

# add SMILE library dependencies
target_link_libraries(${TARGET} fundamentals)
include_directories(../../SMILE/fundamentals)

# adjust C++ compiler flags to our needs
include("../../SMILE/build/CompilerFlags.cmake")
