/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "Direction.hpp"
#include "FatalError.hpp"

//////////////////////////////////////////////////////////////////////

Direction::Direction(double theta, double phi)
{
    constexpr double eps = 1e-8;
    if (theta < -eps || theta > M_PI + eps)
    {
        throw FATALERROR("Theta should be between 0 and pi.");
    }
    else if (theta <= eps)
    {
        Vec::set(0., 0., 1.);
    }
    else if (theta >= M_PI - eps)
    {
        Vec::set(0., 0., -1.);
    }
    else
    {
        double sintheta = sin(theta);
        Vec::set(sintheta * cos(phi), sintheta * sin(phi), cos(theta));
    }
}

//////////////////////////////////////////////////////////////////////

void Direction::cartesian(double& kx, double& ky, double& kz) const
{
    kx = x();
    ky = y();
    kz = z();
}

//////////////////////////////////////////////////////////////////////

void Direction::spherical(double& theta, double& phi) const
{
    theta = acos(z());
    if (x() == 0 && y() == 0)
        phi = 0;
    else
        phi = atan2(y(), x());
}

//////////////////////////////////////////////////////////////////////

void Direction::normalize()
{
    double s = norm();
    if (s > 0.)
    {
        Vec::set(x() / s, y() / s, z() / s);
    }
    else
    {
        // explicitly clear the components because the norm can be zero even when the coordinates are nonzero
        // (because the square of a very small number can undeflow to zero)
        clear();
    }
}

//////////////////////////////////////////////////////////////////////
