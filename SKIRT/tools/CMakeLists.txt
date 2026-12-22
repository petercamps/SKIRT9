# //////////////////////////////////////////////////////////////////
# ///     The SKIRT project -- advanced radiative transfer       ///
# ///       © Astronomical Observatory, Ghent University         ///
# //////////////////////////////////////////////////////////////////

# ------------------------------------------------------------------
# Builds a library with tool classes that depend on SimulationItem:
# SimulationItem itself, the configuration interface, logging, random
# numbers, unit systems, cosmology, parallel execution, the history
# kept by the iteration loops (IterationHistory and its series), and
# the classes that locate, read, and write input and output files,
# both as regular files and as bundles in an HDF5 file (file paths,
# column text, other text, FITS, stored tables, grid plots).
# ------------------------------------------------------------------

# set the target name
set(TARGET tools)

# list the source files in this directory
file(GLOB SOURCES "*.cpp")
file(GLOB HEADERS "*.hpp")

# create the library target
add_library(${TARGET} STATIC ${SOURCES} ${HEADERS})

# add SMILE library dependencies
target_link_libraries(${TARGET} schema fundamentals)
include_directories(../../SMILE/schema ../../SMILE/fundamentals)

# add direct SKIRT library dependencies
target_link_libraries(${TARGET} fitsio h5 mpi utils)
include_directories(../fitsio ../h5 ../mpi ../utils)

# adjust C++ compiler flags to our needs
include("../../SMILE/build/CompilerFlags.cmake")
