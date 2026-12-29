/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "ClumpySphericalSpatialGrid.hpp"
#include "ColumnInFile.hpp"
#include "Log.hpp"
#include "NR.hpp"
#include "PathSegmentGenerator.hpp"
#include "Quadrics.hpp"
#include "Random.hpp"
#include "SpatialGridPlotFile.hpp"
#include "StringUtils.hpp"
#include <array>

//////////////////////////////////////////////////////////////////////

namespace
{
    // maximum number of clumps drawn in the 3D grid plot file, to avoid an excessively large file
    // when there are many clumps
    constexpr int MaxPlottedClumps = 100;

    // number of polar angles and number of azimuth angles for calculating the overlap between a clump and a cell
    constexpr int NumOverlapAngles = 32;

    // smallest volume, relative to the nominal volume, for a structured cell that is not completely inside a clump
    constexpr double MinVolumeFraction = 1e-3;

    // Returns the volume of the overlap between a sphere that does not contain the origin, and a region with the given
    // range of radii, cosines of the polar angle, and azimuth angles relative to the center of the sphere. The sphere
    // is specified through the spherical coordinates r and theta of its center, and its radius. For each direction in a
    // regular mesh, the function calculates the exact range of radii that is inside both the sphere and the region.
    double overlapVolume(double rc, double thetac, double radius, double rmin, double rmax, double mumin, double mumax,
                         double phimin, double phimax)
    {
        constexpr int N = NumOverlapAngles;
        double dmu = (mumax - mumin) / N;
        double dphi = (phimax - phimin) / N;

        // precalculate the cosine of the azimuth angles
        std::array<double, N> cosphiv;
        for (int j = 0; j != N; ++j) cosphiv[j] = cos(phimin + (j + 0.5) * dphi);

        double sum = 0.;
        double c = (rc - radius) * (rc + radius);
        for (int i = 0; i != N; ++i)
        {
            // the distances from the origin to the sphere in a given direction are the solutions of s^2 - 2bs + c = 0
            double mu = mumin + (i + 0.5) * dmu;
            double bz = rc * cos(thetac) * mu;
            double bxy = rc * sin(thetac) * sqrt((1. - mu) * (1. + mu));
            for (double cosphi : cosphiv)
            {
                double b = bz + bxy * cosphi;
                double discriminant = b * b - c;
                if (discriminant > 0.)
                {
                    double root = sqrt(discriminant);
                    sum += Quadrics::cube(std::clamp(b - root, rmin, rmax), std::clamp(b + root, rmin, rmax));
                }
            }
        }
        return sum / 3. * dmu * dphi;
    }
}

//////////////////////////////////////////////////////////////////////

double ClumpySphericalSpatialGrid::meshEpsilonScale() const
{
    // leave at 1e-10 -- with 1e-11, inaccuracies start to occur.
    return 1e-10;
}

////////////////////////////////////////////////////////////////////

void ClumpySphericalSpatialGrid::setupSelfAfter()
{
    StructuredSphereSpatialGrid::setupSelfAfter();
    Log* log = find<Log>();

    // ---- read the file defining the spherical clumps, rejecting those outside the domain ----

    int numOutside = 0;
    {
        ColumnInFile infile(this, _filename, "clump centers and radii");
        infile.addColumn("position x", "length", "pc");
        infile.addColumn("position y", "length", "pc");
        infile.addColumn("position z", "length", "pc");
        infile.addColumn("size h", "length", "pc");  // same name as for a particle medium reading the same file
        double x, y, z, r;
        while (infile.readRow(x, y, z, r))
        {
            if (Quadrics::isSphereInShell(Vec(x, y, z), r, minRadius(), maxRadius()))
                _clumps.emplace_back(x, y, z, r);
            else
                numOutside++;
        }
        infile.close();
    }

    // build a BVH over all clumps inside the domain, including mutually overlapping ones
    _bvh = new SphericalClumpBVH;
    log->info("Constructing bounding volume hierarchy for " + std::to_string(_clumps.size()) + " clumps...");
    _bvh->loadClumps(_clumps);

    // check for overlapping clumps using the BVH
    log->info("Checking for overlapping clumps...");
    vector<int> disjointIndices = _bvh->allDisjointClumps();
    int numOverlapping = _clumps.size() - disjointIndices.size();

    // if there are any overlapping clumps, rebuild the list of clumps and rebuild the BVH
    if (numOverlapping > 0)
    {
        log->info("Rebuilding bounding volume hierarchy for non-overlapping clumps...");
        vector<Clump> originalClumps;
        originalClumps.swap(_clumps);
        for (int m : disjointIndices) _clumps.emplace_back(originalClumps[m]);
        _bvh->loadClumps(_clumps);
    }

    // remember the final number of clumps, which also serves as the index offset of the structured cells
    _numClumps = _clumps.size();

    // ---- for each clump, subtract its overlap with the structured cells from the volume of these cells ----

    int numStructuredCells = StructuredSphereSpatialGrid::numCells();
    Array nominalVolumes(numStructuredCells);
    for (int s = 0; s != numStructuredCells; ++s) nominalVolumes[s] = StructuredSphereSpatialGrid::volume(s);

    int numStraddling = 0;
    vector<int> coveredCells;  // indices of the structured cells that are completely inside a clump
    log->info("Calculating structured-cell volumes overlapped by " + std::to_string(_numClumps) + " clumps...");
    for (const Clump& clump : _clumps)
    {
        // determine the range of the clump in each spherical coordinate; because a clump is fully contained in the
        // domain, it does not contain the origin; if it contains part of the z-axis, it covers all azimuth angles
        double r, theta, phi;
        Position(clump.center()).spherical(r, theta, phi);
        double dtheta = asin(clump.radius() / r);
        double thetamin = max(theta - dtheta, 0.);
        double thetamax = min(theta + dtheta, M_PI);
        double dphi = M_PI;
        if (thetamin > 0. && thetamax < M_PI) dphi = asin(min(1., sin(dtheta) / sin(theta)));

        // loop over the structured cells that may overlap with these ranges
        int imin = NR::locateClip(rv(), r - clump.radius());
        int imax = NR::locateClip(rv(), r + clump.radius());
        int jmin = NR::locateClip(thetav(), thetamin);
        int jmax = NR::locateClip(thetav(), thetamax);
        int numOverlappingCells = 0;
        for (int k = 0; k != Nphi(); ++k)
        {
            // express the azimuth range of the cell relative to the center of the clump, and limit it to the clump
            double halfwidth = 0.5 * (phiv()[k + 1] - phiv()[k]);
            double center = std::remainder(0.5 * (phiv()[k + 1] + phiv()[k]) - phi, 2. * M_PI);
            double phimin = center - halfwidth;
            double phimax = center + halfwidth;
            if (dphi < M_PI)
            {
                phimin = max(phimin, -dphi);
                phimax = min(phimax, dphi);
            }
            if (phimin >= phimax) continue;

            for (int j = jmin; j <= jmax; ++j)
            {
                // limit the polar range of the cell to the clump
                double mumax = cos(max(thetav()[j], thetamin));
                double mumin = cos(min(thetav()[j + 1], thetamax));
                if (mumin >= mumax) continue;

                for (int i = imin; i <= imax; ++i)
                {
                    int s = index(i, j, k);
                    if (Quadrics::isSphericalCellInSphere(rv()[i], rv()[i + 1], thetav()[j], thetav()[j + 1], phiv()[k],
                                                          phiv()[k + 1], clump.center(), clump.radius()))
                    {
                        coveredCells.push_back(s);
                        numOverlappingCells++;
                    }
                    else
                    {
                        double overlap =
                            overlapVolume(r, theta, clump.radius(), rv()[i], rv()[i + 1], mumin, mumax, phimin, phimax);
                        if (overlap > 0.)
                        {
                            setCellVolume(s, StructuredSphereSpatialGrid::volume(s) - overlap);
                            numOverlappingCells++;
                        }
                    }
                }
            }
        }
        if (numOverlappingCells > 1) numStraddling++;
    }

    // a structured cell that is not completely inside a clump can be reached by a path, so its volume should not be
    // zero or negative because of the limited accuracy of the calculation
    for (int s = 0; s != numStructuredCells; ++s)
        setCellVolume(s, max(StructuredSphereSpatialGrid::volume(s), MinVolumeFraction * nominalVolumes[s]));

    // the volume of a structured cell that is completely inside a clump is exactly zero, which also allows
    // randomPositionInCell() to recognize it
    for (int s : coveredCells) setCellVolume(s, 0.);

    // inform the user
    log->info("Summary:");
    log->info("  Clumps read from file:      " + std::to_string(_numClumps + numOutside + numOverlapping));
    log->info("  Rejected (outside domain):  " + std::to_string(numOutside));
    log->info("  Rejected (overlapping):     " + std::to_string(numOverlapping));
    log->info("  Remaining in spatial grid:  " + std::to_string(_numClumps));
    log->info("  Straddling a cell wall:     " + std::to_string(numStraddling));

    // report BVH leaf statistics, a diagnostic aid for tuning the tree build parameters
    // (NumBins and MaxLeafSize in SphericalClumpBVH.cpp); leaf diagonals are given relative to
    // the domain's outer radius to make them dimensionless and comparable across models
    ///auto leafStats = _bvh->leafStatistics();
    ///log->info("Statistics:");
    ///log->info("  Leaf depth:              min " + std::to_string(leafStats.minDepth) + ", max "
    ///          + std::to_string(leafStats.maxDepth) + ", avg " + StringUtils::toString(leafStats.avgDepth, 'f', 2));
    ///log->info("  Clumps per leaf:         min " + std::to_string(leafStats.minCount) + ", max "
    ///          + std::to_string(leafStats.maxCount) + ", avg " + StringUtils::toString(leafStats.avgCount, 'f', 2));
    ///log->info("  Leaf diagonal / rmax:    min " + StringUtils::toString(leafStats.minDiagonal / maxRadius(), 'f', 4)
    ///          + ", max " + StringUtils::toString(leafStats.maxDiagonal / maxRadius(), 'f', 4) + ", avg "
    ///          + StringUtils::toString(leafStats.avgDiagonal / maxRadius(), 'f', 4));

    // ---- epsilon used to progress a path, small relative to both the mesh and the smallest clump ----

    if (_numClumps)
    {
        double smallestClumpRadius = DBL_MAX;
        for (const Clump& clump : _clumps) smallestClumpRadius = min(smallestClumpRadius, clump.radius());
        setEps(min(eps(), 0.1 * smallestClumpRadius));
    }
}

//////////////////////////////////////////////////////////////////////

ClumpySphericalSpatialGrid::~ClumpySphericalSpatialGrid()
{
    delete _bvh;
}

//////////////////////////////////////////////////////////////////////

int ClumpySphericalSpatialGrid::numCells() const
{
    return _numClumps + StructuredSphereSpatialGrid::numCells();
}

//////////////////////////////////////////////////////////////////////

double ClumpySphericalSpatialGrid::volume(int m) const
{
    if (m >= 0 && m < _numClumps) return Quadrics::volumeSphere(_clumps[m].radius());
    return StructuredSphereSpatialGrid::volume(m - _numClumps);
}

//////////////////////////////////////////////////////////////////////

double ClumpySphericalSpatialGrid::diagonal(int m) const
{
    if (m >= 0 && m < _numClumps) return 2. * _clumps[m].radius();
    return StructuredSphereSpatialGrid::diagonal(m - _numClumps);
}

//////////////////////////////////////////////////////////////////////

int ClumpySphericalSpatialGrid::cellIndex(Position bfr) const
{
    int c = _bvh->anyClumpContaining(bfr);
    if (c >= 0) return c;

    int s = StructuredSphereSpatialGrid::cellIndex(bfr);
    return s < 0 ? -1 : _numClumps + s;
}

//////////////////////////////////////////////////////////////////////

Position ClumpySphericalSpatialGrid::centralPositionInCell(int m) const
{
    if (m >= 0 && m < _numClumps) return _clumps[m].center();

    Position candidate = StructuredSphereSpatialGrid::centralPositionInCell(m - _numClumps);

    // if the nominal center happens to fall inside one of the clumps, fall back to a random position instead
    if (_bvh->anyClumpContaining(candidate) >= 0) return randomPositionInCell(m);
    return candidate;
}

//////////////////////////////////////////////////////////////////////

Position ClumpySphericalSpatialGrid::randomPositionInCell(int m) const
{
    if (m >= 0 && m < _numClumps) return random()->positionInSphere(_clumps[m].center(), _clumps[m].radius());

    int s = m - _numClumps;
    if (s < 0 || s >= StructuredSphereSpatialGrid::numCells()) return Position();

    // if this cell has no free volume left because it is completely inside a clump, no
    // rejection-sampled candidate could ever be accepted, so fall back directly to the cell's
    // nominal center instead of looping forever
    if (StructuredSphereSpatialGrid::volume(s) <= 0.) return StructuredSphereSpatialGrid::centralPositionInCell(s);

    // safety net for a cell that is almost completely covered by one or more clumps, leaving a very
    // small free volume; cap the number of rejection attempts and fall back to the same nominal
    // center rather than keep trying for a long time
    constexpr int MaxAttempts = 1000;
    for (int attempt = 0; attempt != MaxAttempts; ++attempt)
    {
        Position candidate = StructuredSphereSpatialGrid::randomPositionInCell(s);
        if (_bvh->anyClumpContaining(candidate) < 0) return candidate;
    }
    return StructuredSphereSpatialGrid::centralPositionInCell(s);
}

//////////////////////////////////////////////////////////////////////

class ClumpySphericalSpatialGrid::MySegmentGenerator : public PathSegmentGenerator
{
    const ClumpySphericalSpatialGrid* _grid{nullptr};
    double _eps{0.};
    int _clump{-1};              // index of the clump currently inside, or -1 for the structured grid
    int _i{-1}, _j{-1}, _k{-1};  // structured bin indices; meaningful only while not inside a clump

public:
    MySegmentGenerator(const ClumpySphericalSpatialGrid* grid) : _grid(grid), _eps(grid->eps()) {}

    // determines and sets the indices i, j and k of the structured cell containing the current position
    //   i is set to -1 if the position is inside rmin and to Nr if the position is outside rmax
    //   j is clipped to the range 0..Ntheta-1
    //   k is clipped to the range 0..Nphi-1
    // returns true if the position is inside rmax, false if it is outside rmax
    bool setCellIndices()
    {
        double radius, theta, phi;
        r().spherical(radius, theta, phi);
        _i = NR::locate(_grid->rv(), radius);
        _j = NR::locateClip(_grid->thetav(), theta);
        _k = NR::locateClip(_grid->phiv(), phi);
        return _i < _grid->Nr();
    }

    // sets the state to outside and returns false
    bool abortPath()
    {
        setState(State::Outside);
        return false;
    }

    // returns the distance to the position where the current path enters the sphere with given bin
    // index, being outside of this sphere, or 0 if it does not enter the sphere
    double entryIntersectionSphere(int i) { return Quadrics::entryIntersectionSphere(r(), k(), _grid->rv()[i]); }

    // returns the distance to the position where the current path leaves the sphere with given bin
    // index, being inside this sphere
    double exitIntersectionSphere(int i) { return Quadrics::exitIntersectionSphere(r(), k(), _grid->rv()[i]); }

    // returns the distance to the intersection (or 0 if there is no intersection) between the
    // current path and the cone with given bin index, which is the upper boundary of the current
    // cell; the cell is outside of this cone, except below the xy-plane
    double intersectionUpperCone(int j)
    {
        double c = _grid->cv()[j];
        return Quadrics::intersectionCone(r(), k(), c, c < 0.);
    }

    // returns the distance to the intersection (or 0 if there is no intersection) between the
    // current path and the cone with given bin index, which is the lower boundary of the current
    // cell; the cell is inside this cone, except below the xy-plane
    double intersectionLowerCone(int j)
    {
        double c = _grid->cv()[j];
        return Quadrics::intersectionCone(r(), k(), c, c > 0.);
    }

    // returns the distance to the intersection between the current path and the meridional plane
    // with the given bin index, or 0 if there is none
    double intersectionMeridionalPlane(int kbin)
    {
        return Quadrics::intersectionMeridionalPlane(r(), k(), _grid->sinv()[kbin], _grid->cosv()[kbin]);
    }

    bool next() override
    {
        switch (state())
        {
            case State::KnownCell:
            {
                // if the known initial cell is a clump, and the initial position is inside that clump, farther from
                // its surface than a small margin, start in that clump without searching; because the clumps do not
                // overlap or touch, the regular search would find the same clump
                int m = initialCellIndex();
                if (m < _grid->_numClumps && _grid->_clumps[m].containsWithMargin(r(), _eps))
                {
                    _clump = m;
                    setState(State::Inside);
                    return nextInside();
                }

                // otherwise, search for the initial cell as usual (for a known structured cell, the search would
                // still have to exclude a clump containing the position, so knowing the cell saves little)
            }

            // intentionally falls through
            case State::Unknown:
            {
                // if necessary, try moving the path inside the grid
                if (r().norm() > _grid->maxRadius())
                {
                    double ds = entryIntersectionSphere(_grid->Nr());
                    if (ds <= 0.) return abortPath();

                    // for a path that grazes the grid, the position can be just outside of the
                    // outermost sphere because of round-off errors
                    propagater(ds + _eps);
                    if (!setCellIndices()) _i = _grid->Nr() - 1;

                    setEmptySegment(ds);
                    setState(State::Inside);
                    return true;
                }

                // the original position was inside the grid; it may already be inside a clump
                // (e.g. a scattered photon relaunched from a scattering event inside a clump)
                _clump = _grid->_bvh->anyClumpContaining(r());
                if (_clump < 0 && !setCellIndices()) return abortPath();
                setState(State::Inside);

                // intentionally falls through to determine the first actual segment
            }

            // intentionally falls through
            case State::Inside:
            {
                return nextInside();
            }

            case State::Outside:
            {
            }
        }
        return false;
    }

private:
    // This function determines the next segment for a path inside the grid, adjusts the position and the current
    // cell accordingly, and returns true, or returns false if there are no more segments.
    bool nextInside()
    {
        // if currently inside a clump, the segment ends at the sphere boundary
        if (_clump >= 0)
        {
            const Clump& c = _grid->_clumps[_clump];
            double ds = Quadrics::exitIntersectionSphere(r(), k(), c.center(), c.radius());
            if (ds <= 0.) return abortPath();
            setSegment(_clump, ds);
            propagater(ds + _eps);
            _clump = -1;

            // the clump may have carried the path across a structured-cell wall while
            // inside it, so the cell indices cannot be trusted and must be recomputed
            if (!setCellIndices()) return abortPath();
            return true;
        }

        // if we're not inside the real or artificial hole, proceed to the next boundary in the regular way
        if (_i >= 0)
        {
            // remember the indices of the current cell
            int icur = _i;
            int jcur = _j;
            int kcur = _k;

            // calculate the distance traveled inside the cell by considering the potential
            // exit points for each of the six cell boundaries; the smallest positive
            // intersection "distance" wins
            double ds = DBL_MAX;

            // inner radial boundary (always nonzero)
            {
                double s = entryIntersectionSphere(icur);
                if (s > 0 && s < ds)
                {
                    ds = s;
                    _i = icur - 1;  // may be decremented to -1 (inside the innermost boundary)
                    _j = jcur;
                    _k = kcur;
                }
            }

            // outer radial boundary
            {
                double s = exitIntersectionSphere(icur + 1);
                if (s > 0 && s < ds)
                {
                    ds = s;
                    _i = icur + 1;  // may be incremented to Nr (beyond the outermost boundary)
                    _j = jcur;
                    _k = kcur;
                }
            }

            // upper angular boundary (not applicable to uppermost cell)
            if (jcur > 0)
            {
                double s = intersectionUpperCone(jcur);
                if (s > 0 && s < ds)
                {
                    ds = s;
                    _i = icur;
                    _j = jcur - 1;
                    _k = kcur;
                }
            }

            // lower angular boundary (not applicable to lowest cell)
            if (jcur < _grid->Ntheta() - 1)
            {
                double s = intersectionLowerCone(jcur + 1);
                if (s > 0 && s < ds)
                {
                    ds = s;
                    _i = icur;
                    _j = jcur + 1;
                    _k = kcur;
                }
            }

            // clockwise azimuthal boundary
            {
                double s = intersectionMeridionalPlane(kcur);
                if (s > 0. && s < ds)
                {
                    ds = s;
                    _i = icur;
                    _j = jcur;
                    _k = kcur > 0 ? kcur - 1 : _grid->Nphi() - 1;  // scroll from -pi to pi
                }
            }

            // anticlockwise azimuthal boundary
            {
                double s = intersectionMeridionalPlane(kcur + 1);
                if (s > 0. && s < ds)
                {
                    ds = s;
                    _i = icur;
                    _j = jcur;
                    _k = (kcur + 1) % _grid->Nphi();  // scroll from pi to -pi
                }
            }

            // if no exit point was found, abort the path
            if (ds == DBL_MAX) return abortPath();

            // check whether a clump is entered before this structured-cell boundary is reached;
            // bounding the BVH search by ds both prunes the search and means "no clump found"
            // and "found beyond the cell boundary" collapse into the same outcome
            double dsClump = ds;
            int clumpHit = _grid->_bvh->nearestClumpAlongRay(r(), k(), dsClump);
            if (clumpHit >= 0)
            {
                // the segment up to the clump entry belongs to the current structured cell;
                // the tentative (i,j,k) computed above never actually apply since that
                // boundary is not reached -- they are simply recomputed from scratch once
                // the clump is exited, so there is no need to restore them here
                setSegment(_grid->_numClumps + _grid->index(icur, jcur, kcur), dsClump);
                propagater(dsClump + _eps);
                _clump = clumpHit;
            }
            else
            {
                setSegment(_grid->_numClumps + _grid->index(icur, jcur, kcur), ds);
                propagater(ds + _eps);
                if (_i >= _grid->Nr()) setState(State::Outside);
            }
        }

        // if we're inside the hole, skip to the hole radius in one empty segment step
        // and recalculate the bin indices (the phi bin index changes when crossing the origin)
        else
        {
            double ds = exitIntersectionSphere(0);
            if (ds <= 0.) return abortPath();
            setEmptySegment(ds);
            propagater(ds + _eps);
            if (!setCellIndices()) return abortPath();
        }
        return true;
    }
};

//////////////////////////////////////////////////////////////////////

std::unique_ptr<PathSegmentGenerator> ClumpySphericalSpatialGrid::createPathSegmentGenerator() const
{
    return std::make_unique<MySegmentGenerator>(this);
}

//////////////////////////////////////////////////////////////////////

void ClumpySphericalSpatialGrid::write_xy(SpatialGridPlotFile* outfile) const
{
    // structured grid
    StructuredSphereSpatialGrid::write_xy(outfile);

    // spherical clumps crossing the xy plane
    for (const auto& [clumpIndex, circleRadius] : _bvh->clumpsCrossingPlane(2, 0.))
    {
        const Clump& c = _clumps[clumpIndex];
        outfile->writeCircle(c.center().x(), c.center().y(), circleRadius);
    }
}

//////////////////////////////////////////////////////////////////////

void ClumpySphericalSpatialGrid::write_xz(SpatialGridPlotFile* outfile) const
{
    // structured grid: spheres and cones
    writeMeridionalStructure(outfile);

    // spherical clumps crossing the xz plane
    for (const auto& [clumpIndex, circleRadius] : _bvh->clumpsCrossingPlane(1, 0.))
    {
        const Clump& c = _clumps[clumpIndex];
        outfile->writeCircle(c.center().x(), c.center().z(), circleRadius);
    }
}

//////////////////////////////////////////////////////////////////////

void ClumpySphericalSpatialGrid::write_yz(SpatialGridPlotFile* outfile) const
{
    // structured grid: spheres and cones -- identical to the xz view since the structured grid is axisymmetric
    writeMeridionalStructure(outfile);

    // spherical clumps crossing the yz plane
    for (const auto& [clumpIndex, circleRadius] : _bvh->clumpsCrossingPlane(0, 0.))
    {
        const Clump& c = _clumps[clumpIndex];
        outfile->writeCircle(c.center().y(), c.center().z(), circleRadius);
    }
}

//////////////////////////////////////////////////////////////////////

void ClumpySphericalSpatialGrid::write_xyz(SpatialGridPlotFile* outfile) const
{
    // structured grid
    StructuredSphereSpatialGrid::write_xyz(outfile);

    // a coarse wireframe sphere for each clump, up to a maximum to avoid an excessively large file
    int numPlotted = min(_numClumps, MaxPlottedClumps);
    for (int m = 0; m != numPlotted; ++m)
    {
        Position center = _clumps[m].center();
        outfile->writeSphere(center.x(), center.y(), center.z(), _clumps[m].radius());
    }
    if (_numClumps > MaxPlottedClumps)
    {
        find<Log>()->info("Plotted only the first " + std::to_string(MaxPlottedClumps) + " of "
                          + std::to_string(_numClumps) + " clumps in the 3D grid plot file");
    }
}

//////////////////////////////////////////////////////////////////////
