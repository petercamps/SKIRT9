/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "Sphere2DSpatialGrid.hpp"
#include "NR.hpp"
#include "PathSegmentGenerator.hpp"
#include "Quadrics.hpp"
#include "Random.hpp"
#include "SpatialGridPlotFile.hpp"

//////////////////////////////////////////////////////////////////////

void Sphere2DSpatialGrid::setupSelfAfter()
{
    SphereSpatialGrid::setupSelfAfter();

    // set up the radial grid
    _Nr = _meshRadial->numBins();
    _rv = _meshRadial->mesh() * (maxRadius() - minRadius()) + minRadius();

    // set up the polar grid; pre-calculate the cosines for each angular boundary
    _Ntheta = initPolarGrid(_thetav, _cv, _meshPolar);

    // cash the final number of cells
    _Ncells = _Nr * _Ntheta;
}

//////////////////////////////////////////////////////////////////////

int Sphere2DSpatialGrid::dimension() const
{
    return 2;
}

//////////////////////////////////////////////////////////////////////

int Sphere2DSpatialGrid::numCells() const
{
    return _Ncells;
}

//////////////////////////////////////////////////////////////////////

double Sphere2DSpatialGrid::volume(int m) const
{
    double rmin, thetamin, rmax, thetamax;
    if (getCoords(m, rmin, thetamin, rmax, thetamax))
    {
        return (2. / 3.) * M_PI * Quadrics::cube(rmin, rmax) * (cos(thetamin) - cos(thetamax));
    }
    return 0.;
}

//////////////////////////////////////////////////////////////////////

double Sphere2DSpatialGrid::diagonal(int m) const
{
    double rmin, thetamin, rmax, thetamax;
    if (getCoords(m, rmin, thetamin, rmax, thetamax))
    {
        Position p0(rmin, thetamin, 0., Position::CoordinateSystem::SPHERICAL);
        Position p1(rmax, thetamax, 0., Position::CoordinateSystem::SPHERICAL);
        return (p1 - p0).norm();
    }
    return 0.;
}

//////////////////////////////////////////////////////////////////////

namespace
{
    // This function returns the radius and the polar angle of the specified position, calculated as in
    // Position::spherical(), but without the azimuth, which the 2D spherical grid does not need.
    void radiusAndPolarAngle(Position bfr, double& r, double& theta)
    {
        r = bfr.radius();
        theta = r == 0 ? 0 : acos(bfr.z() / r);
    }
}

//////////////////////////////////////////////////////////////////////

int Sphere2DSpatialGrid::cellIndex(Position bfr) const
{
    double r, theta;
    radiusAndPolarAngle(bfr, r, theta);

    int i = NR::locateFail(_rv, r);
    if (i < 0) return -1;
    int j = NR::locateClip(_thetav, theta);

    return index(i, j);
}

//////////////////////////////////////////////////////////////////////

Position Sphere2DSpatialGrid::centralPositionInCell(int m) const
{
    double rmin, thetamin, rmax, thetamax;
    if (getCoords(m, rmin, thetamin, rmax, thetamax))
    {
        double r = 0.5 * (rmin + rmax);
        double theta = 0.5 * (thetamin + thetamax);
        constexpr double phi = 0.;
        return Position(r, theta, phi, Position::CoordinateSystem::SPHERICAL);
    }
    return Position();
}

//////////////////////////////////////////////////////////////////////

Position Sphere2DSpatialGrid::randomPositionInCell(int m) const
{
    double rmin, thetamin, rmax, thetamax;
    if (getCoords(m, rmin, thetamin, rmax, thetamax))
    {
        double r = cbrt(Quadrics::cube(rmin) + Quadrics::cube(rmin, rmax) * random()->uniform());
        double theta = acos(cos(thetamin) + (cos(thetamax) - cos(thetamin)) * random()->uniform());
        double phi = 2.0 * M_PI * random()->uniform();
        return Position(r, theta, phi, Position::CoordinateSystem::SPHERICAL);
    }
    return Position();
}

//////////////////////////////////////////////////////////////////////

class Sphere2DSpatialGrid::MySegmentGenerator : public PathSegmentGenerator
{
    const Sphere2DSpatialGrid* _grid{nullptr};
    double _eps{0.};     // small value relative to domain size
    int _i{-1}, _j{-1};  // bin indices

public:
    MySegmentGenerator(const Sphere2DSpatialGrid* grid) : _grid(grid), _eps(1e-11 * grid->maxRadius()) {}

    // determines and sets the indices i and j of the cell containing the current position
    //   i is set to -1 if the position is inside rmin and to Nr if the position is outside rmax
    //   j is clipped to the range 0..Ntheta-1
    // returns true if the position is inside rmax, false if it is outside rmax
    bool setCellIndices()
    {
        double radius, theta;
        radiusAndPolarAngle(r(), radius, theta);
        _i = NR::locate(_grid->_rv, radius);
        _j = NR::locateClip(_grid->_thetav, theta);
        return _i < _grid->_Nr;
    }

    // sets the state to outside and returns false
    bool abortPath()
    {
        setState(State::Outside);
        return false;
    }

    bool next() override
    {
        switch (state())
        {
            // locating the initial cell is cheap, so a known initial cell is treated like an unknown one
            case State::KnownCell:
            case State::Unknown:
            {
                // if necessary, try moving the path inside the grid
                if (r().norm() > _grid->maxRadius())
                {
                    // find intersection; abort if there is none
                    double ds = Quadrics::entryIntersectionSphere(r(), k(), _grid->maxRadius());
                    if (ds <= 0.) return abortPath();

                    // propagate the path to the intersection; for a path that grazes the grid, the position
                    // can be just outside of the outermost sphere because of round-off errors
                    propagater(ds + _eps);
                    if (!setCellIndices()) _i = _grid->_Nr - 1;

                    // return an empty path segment with the appropriate length
                    setEmptySegment(ds);
                    setState(State::Inside);
                    return true;
                }

                // the original position was inside the grid
                // if necessary, move it away from the origin so that it has meaningful cell indices
                if (r().norm() < _eps) propagater(_eps);
                if (!setCellIndices()) return abortPath();  // abort in case of numerical inaccuracies
                setState(State::Inside);

                // fall through to determine the first actual segment
            }

            // intentionally falls through
            case State::Inside:
            {
                while (true)  // the loop is executed more than once only if no exit point is found
                {
                    // remember the indices of the current cell
                    int icur = _i;
                    int jcur = _j;

                    // calculate the distance traveled inside the cell by considering
                    // the potential exit points for each of the four cell boundaries;
                    // the smallest positive intersection "distance" wins.
                    double ds = DBL_MAX;  // very large, but not infinity (so that infinite values are discarded)

                    // inner radial boundary (not applicable to innermost cell if its radius is zero)
                    if (icur > 0 || (icur == 0 && _grid->_rv[0] > 0.))
                    {
                        double s = Quadrics::entryIntersectionSphere(r(), k(), _grid->_rv[icur]);
                        if (s > 0 && s < ds)
                        {
                            ds = s;
                            _i = icur - 1;  // may be decremented to -1 (inside the innermost boundary)
                            _j = jcur;
                        }
                    }

                    // outer radial boundary
                    {
                        double s = Quadrics::exitIntersectionSphere(r(), k(), _grid->_rv[icur + 1]);
                        if (s > 0 && s < ds)
                        {
                            ds = s;
                            _i = icur + 1;  // may be incremented to Nr (beyond the outermost boundary)
                            _j = jcur;
                        }
                    }

                    // upper angular boundary (not applicable to uppermost cell);
                    // the cell is outside of this cone, except below the xy-plane
                    if (jcur > 0)
                    {
                        double s = Quadrics::intersectionCone(r(), k(), _grid->_cv[jcur], _grid->_cv[jcur] < 0.);
                        if (s > 0 && s < ds)
                        {
                            ds = s;
                            _i = icur;
                            _j = jcur - 1;
                        }
                    }

                    // lower angular boundary (not applicable to lowest cell);
                    // the cell is inside this cone, except below the xy-plane
                    if (jcur < _grid->_Ntheta - 1)
                    {
                        double s =
                            Quadrics::intersectionCone(r(), k(), _grid->_cv[jcur + 1], _grid->_cv[jcur + 1] > 0.);
                        if (s > 0 && s < ds)
                        {
                            ds = s;
                            _i = icur;
                            _j = jcur + 1;
                        }
                    }

                    // if an exit point was found, add a segment to the path
                    if (_i != icur || _j != jcur)
                    {
                        setSegment(_grid->index(icur, jcur), ds);
                        propagater(ds + _eps);
                        if (_i >= _grid->_Nr) setState(State::Outside);
                        return true;
                    }

                    // otherwise, move a tiny bit along the path and reset the current cell indices
                    // if the new current point is outside the grid, there is no segment to return
                    propagater(_eps);
                    if (!setCellIndices()) return abortPath();

                    // try again from the start of this loop
                }
            }

            case State::Outside:
            {
            }
        }
        return false;
    }
};

//////////////////////////////////////////////////////////////////////

std::unique_ptr<PathSegmentGenerator> Sphere2DSpatialGrid::createPathSegmentGenerator() const
{
    return std::make_unique<MySegmentGenerator>(this);
}

//////////////////////////////////////////////////////////////////////

void Sphere2DSpatialGrid::write_xy(SpatialGridPlotFile* outfile) const
{
    for (int i = 0; i <= _Nr; i++) outfile->writeCircle(_rv[i]);
}

//////////////////////////////////////////////////////////////////////

void Sphere2DSpatialGrid::write_xz(SpatialGridPlotFile* outfile) const
{
    // spheres
    for (double r : _rv) outfile->writeCircle(r);

    // inclined planes
    for (double theta : _thetav)
    {
        outfile->writeLine(_rv[0] * sin(theta), _rv[0] * cos(theta), _rv[_Nr] * sin(theta), _rv[_Nr] * cos(theta));
        outfile->writeLine(-_rv[0] * sin(theta), -_rv[0] * cos(theta), -_rv[_Nr] * sin(theta), -_rv[_Nr] * cos(theta));
    }
}

//////////////////////////////////////////////////////////////////////

int Sphere2DSpatialGrid::index(int i, int j) const
{
    return j + _Ntheta * i;
}

//////////////////////////////////////////////////////////////////////

bool Sphere2DSpatialGrid::getCoords(int m, double& rmin, double& thetamin, double& rmax, double& thetamax) const
{
    if (m < 0 || m >= _Ncells) return false;

    int i = m / _Ntheta;
    int j = m % _Ntheta;

    rmin = _rv[i];
    thetamin = _thetav[j];
    rmax = _rv[i + 1];
    thetamax = _thetav[j + 1];
    return true;
}

//////////////////////////////////////////////////////////////////////
