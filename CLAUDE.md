# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository. It holds rules, commands, and pointers only. How the code works is documented in the code itself and in the developer guide; the table under "Architecture" tells what to read before which kind of change.

## What this is

SKIRT is a Monte Carlo radiative transfer C++ code for dusty astrophysical systems (`SKIRT/`). It's built on top of SMILE (`SMILE/`), a generic, SKIRT-independent framework for declaring a class hierarchy's properties via metadata and auto-deriving a schema from it — used both to parse/write `.ski` parameter files and to drive `MakeUp` (`MakeUp/`), the Qt desktop Q&A wizard for building `.ski` files interactively. All three share the same schema, so the CLI parser and the wizard enforce identical rules.

## Build

The build lives in a sibling directory `../release` (i.e. next to `git/`, not inside it). From the repo root:

```bash
./configSKIRT.sh              # configure the cmake build (only needed once, or after changing build options)
./makeSKIRT.sh <threads>      # build, e.g. ./makeSKIRT.sh 8
```

- **Build options** are set with `./configSKIRT.sh <OPTION_NAME>=<value>`: `BUILD_MAKE_UP`, `BUILD_WITH_LTO`, `WARNINGS_AS_ERRORS` (on in CI), and `BUILD_DOX_STYLE` (see the comments in the top-level `CMakeLists.txt`), `BUILD_WITH_MPI` (`SKIRT/mpi/CMakeLists.txt`), and `BUILD_HDF5` (`SKIRT/h5/CMakeLists.txt`).
- **Schema check.** A malformed conditional expression in the metadata of an item (e.g. in an `ATTRIBUTE_INSERT` string) is not a compile error. It surfaces only when `skirt -x` generates the schema file. A build with `BUILD_MAKE_UP` enabled does this automatically; otherwise run `skirt -x` by hand after changing metadata (it writes `skirt.smile` to the current directory).
- **HDF5.** After a change to the `h5` target or to a class that reads or writes files, build both with and without `BUILD_HDF5` (a second build tree is the quickest way), and run the functional test cases in the `HDF5` category with the HDF5 build.
- **Resource files** (dust properties, SED libraries, etc.) are not checked into the repo; `./downloadResources.sh` fetches them into a sibling `resources` directory next to `release`.

## Formatting

```bash
./formatSourceCode.sh
```

Requires clang-format **version 18.1** exactly (looks for `clang-format-18` then `clang-format` on `PATH`; refuses to run against any other version — CI uses `clang-format-18` on Ubuntu 24.04 and fails the build on any diff). Only `.hpp`/`.cpp` are reformatted (not `.h`/`.c`/`.cc`, to leave vendored third-party code alone).

## Typical edit workflow

1. Make the code change.
2. `./makeSKIRT.sh <threads>` — confirm it builds cleanly.
3. `./formatSourceCode.sh` — confirm clang-format needed no changes (or accept the ones it makes).
4. Re-run `./makeSKIRT.sh <threads>` if formatting changed anything, to reconfirm.
5. `git diff` / `git status` to review before committing.

## Standing orders

These apply to any change to this repository — including when reviewing a pull request, not just interactive work in a single session.

- **Follow the documented coding guidelines when writing or reviewing code.** `clang-format` (see Formatting above) enforces layout only. The other guidelines are documented in `root/text/33-DeveloperGuide/DevCoding.txt` (sibling `Web9/git` repo — see Documentation and project layout below), and all of its sections apply: design principles, coding style, and language recommendations. Read the complete file before writing or reviewing code, and again if its contents are no longer in context, rather than relying on memory or on the style of the surrounding code. Make new code comply, and explicitly flag any departure that seems justified; in a review, report every departure. Code that compiles and formats cleanly does not necessarily comply. If the file is not available, say so.
- **Keep the documentation in the code up to date, and don't repeat it here.** When a change affects what a class does or how classes work together, update the class and function documentation in the header files; when it affects the contents of a target, update the comment at the top of its `CMakeLists.txt`. In a review, report documentation that no longer matches the code. Extend this file only with a rule, a command, or a pointer, not with a description of the code.
- **No cyclic dependencies between `SKIRT/` targets.** Every `SKIRT/` subdirectory is its own CMake target, organized as a strict dependency tree (see Architecture below) — nothing lower in the stack may depend on something higher, directly or transitively. If a proposed change would introduce a cycle, refuse it and flag the problem rather than working around it silently (e.g. by re-homing a header to break the cycle without saying so, or leaving a residual cross-target `#include` unaddressed).
- **Flag any new dependency between `SKIRT/` targets, even when it's topologically valid** (i.e. doesn't violate the ordering above). A change that adds a `#include` reaching into a different target's headers, or a new `target_link_libraries`/`include_directories` entry in a target's `CMakeLists.txt`, is an architectural decision worth a second look: surface it explicitly, whether writing or reviewing such a change.
- **Flag any change outside `SKIRT/`** (e.g. in `SMILE/`, `MakeUp/`, or this file) before making or approving it, even when it's a small, obviously-correct fix. Changes inside `SKIRT/` need no special confirmation.
- **Keep `INCLUDE_PATH` in sync with the `SKIRT/` target list.** Whenever a `SKIRT/<target>` directory is added, removed, or renamed, adjust `INCLUDE_PATH` in *both* `Docs/doxygen/html.doxygen` (this repo) and `staging/doxygen_skirt.txt` (sibling `Web9/git` repo). The comment below `INCLUDE_PATH` in either file explains why.

## Running a simulation

```bash
release/SKIRT/main/skirt -i <input-dir> -o <output-dir> <path-to-ski-file>
```

The output directory must already exist (`skirt` will not create it); both directories default to the current directory. In a build with HDF5 support, either path can be followed by an HDF5 file and a group in that file, called a suite, as in `-o <dir>/<hdf5file>:<suite>`. All options are described in `SKIRT/simulation/SkirtCommandLineHandler.hpp`.

## Functional tests

There is no in-repo unit test suite or `ctest` target. Correctness is checked with a separate functional/regression suite of `.ski` test cases with reference output, run via the Python Toolkit for SKIRT (PTS): `pts test_fun <pattern>` (e.g. `pts test_fun *Disk*`) or `pts test_fun .` for the full suite, and `pts endorse_fun <pattern>` to accept new reference output after verifying it. The procedure is described in `root/text/34-AdministratorGuide/AdminFunTests.txt` (sibling `Web9/git` repo), and the structure of a test case in the documentation of the `SkirtTestSuite` class in `test/functional.py` (sibling `PTS9/pts` repo), including the comparison of HDF5 output.

- On this `v10beta` branch, use the suite in the sibling `Functional10` directory. **Never run or modify anything under `Functional9`**: it holds the SKIRT 9 suite and must stay untouched. Neither directory is part of this repository.
- Under `Functional10`, Claude may run tests and add or modify test cases, but **endorsing requires the user's explicit confirmation**. Endorsing means replacing reference output in a `ref/` directory, whether through `pts endorse_fun` or otherwise. The confirmation must be given after Claude has presented the changed test cases, the nature of the differences, and an explanation; it covers only the test cases it was given for.

### Ad hoc test cases while developing a new feature

`Functional10/NEWTESTS/<CaseName>/` is a staging area for trying out new cases before they're ready to become part of the official suite:

- Use one descriptively named subdirectory per case, with the structure of a regular test case: a single `.ski` file plus `in/` (for any input files), `out/`, and `ref/` subfolders.
- Run `skirt` directly (not `pts test_fun`), single-threaded, with input/output isolated to that case's own folders. If the case has a `command_line.txt` file (see `SkirtTestSuite`), use the `-i` or `-o` value given there instead:
  ```bash
  release/SKIRT/main/skirt -t 1 -i Functional10/NEWTESTS/<CaseName>/in -o Functional10/NEWTESTS/<CaseName>/out Functional10/NEWTESTS/<CaseName>/<name>.ski
  ```
- Leave `ref/` empty while the case is in `NEWTESTS`. Promoting `out/` into `ref/` is endorsing, and moving a finished case out of `NEWTESTS` into its permanent location adds it to the official suite; both require the user's explicit confirmation, as for endorsing above.
- Keep a case minimal. For testing an SED or another self-contained item, a `NoMedium` simulation with one `PointSource` is enough. To check several features at different resolutions (e.g. emission lines), use several `SEDInstrument`s in one ski file rather than several ski files: a coarse one spanning the full range, to confirm that the spectrum is as expected away from the features, and one with its own narrow `<wavelengthGrid>` for each feature.
- Keep temporary plotting scripts and images out of `Functional10` — use the scratchpad instead — and delete them once reviewed.

## Documentation and project layout

The full user/developer/administrator documentation published on the SKIRT project web site is maintained as Doxygen-style source text in a separate sibling repository, normally checked out at `../../Web9/git`. The developer guide is in `root/text/33-DeveloperGuide`; in addition to the topics listed under "Architecture" below, it includes:

- `DevCoding.txt` — design principles, coding style, and language recommendations beyond what `clang-format` enforces automatically; read it before writing or reviewing code (see Standing orders above).
- `DevGitHubFlow.txt` — the fork-and-pull contribution workflow. Key point: pull requests must target `SKIRT/SKIRT9:master` (the upstream repo), never the personal fork's own `master` — opening one against the fork by mistake still merges it there instead of upstream and requires manually re-opening against upstream plus resyncing the fork afterward.

On a full administrator checkout, this repo (`SKIRT9/git`) is one of several sibling project directories under `~/SKIRT`, alongside `PTS9` (the Python toolkit), `Web9` (this documentation), `Functional9` (the regression test cases), and, for SKIRT 10 work, `Functional10` — see `root/text/34-AdministratorGuide/AdminStruct.txt` in the Web9 repo for the full layout.

## Architecture

- **Targets.** `SKIRT/` holds one CMake target per subdirectory, without nesting. From the bottom of the dependency stack up: `utils`, `mpi`, and `h5`, which depend on nothing but SMILE; then `tools`, with the `SimulationItem` base class; then one target per class hierarchy (`geometry`, `sed`, `wavelength`, `field`, `grain`, `source`, `material`, `medium`, `instrument`, `probe`), some of which depend on others; and `simulation` at the top, which builds the `skirt` executable. The comment at the top of each `CMakeLists.txt` describes the contents of the target, and its `target_link_libraries` commands list its dependencies. `fitsio`, `tetgen`, and `voro` are vendored third-party libraries.
- **Simulation items.** Nearly every configurable class derives from `SimulationItem` and declares its properties through metadata macros, from which the SMILE schema is derived. A simulation is a run-time hierarchy of such items, with a `MonteCarloSimulation` at the top that holds the source, medium, instrument, and probe systems.
- **Two layers of validation.** A `.ski` file is validated against the schema when it is parsed, by the same rules as in the wizard, and independently by the C++ code during setup. An error in the metadata can make a valid `.ski` file unparseable, or let through a combination that the C++ code then rejects. When changing behavior that depends on metadata, check whether both layers need updating.

Before making or reviewing a change in one of the following areas, read the documentation listed for it. For a class, this means the class documentation at the top of the header file and that of the functions involved; a class name refers to the header file with that name. The `Dev*.txt` files are in the developer guide.

| Area of the change | Read |
| --- | --- |
| Placing a new class; dependencies between targets | the comment at the top of `SKIRT/*/CMakeLists.txt` for the candidate targets; `DevDependencies.txt` |
| Adding a simulation item, or changing its properties or metadata | `DevItems.txt`, `DevSmile.txt`, `ItemInfo`; the section on descriptions in `DevCoding.txt`; a new item must be registered in `SimulationItemRegistry.cpp`, or it is invisible to both the parser and the wizard |
| Conditional metadata (`ATTRIBUTE_INSERT`, `ATTRIBUTE_RELEVANT_IF`, ...) | `NameManager`; for the flags that track the symmetry of sources and media, also the comment above the `samplingOptions` attributes in `MediumSystem.hpp` |
| Simulation modes, phases, and iterations; the photon life cycle | `MonteCarloSimulation` |
| Setup, and options that affect several items | `SimulationItem` (`setup()`, `find()`, `interface()`), `Configuration`, `ConfigurationSetup` |
| Material mixes and mix families | `MaterialMix`, `MaterialMixProvider`, `MaterialMixFamily`; for scattering, also `PhotonPacket::getScatteringInfo()` |
| Medium state and state variables | `MediumState`, `StateVariable`, `StateVariableList` |
| Imported sources and media | `ImportedMedium`, `Snapshot`, `SnapshotParameter`, `QuantityKind`, `InputColumns` |
| Radiation field, dust absorption, and dust emission | `MediumSystem` (`storeRadiationField()` and related functions), `DustEmissionOptions`, `SelfHeatingRebalancer`, `SecondarySource` |
| Convergence criteria and values kept between iterations | `IterationHistory`, `HistoryScope`, `HistoryProbe` |
| Dynamic grid refinement; any data structure with values per cell | `DynamicRefinementOptions`, `RefinementCriterion`, `MediumSystem`, `TreeSpatialGrid` |
| Reading or writing files, including HDF5 | `FilePaths`, which lists the class for each type of file; that class; `H5Lib` |
| Multithreading and communication between processes | `DevParallel.txt`, `ParallelFactory`, `ProcessManager` |
