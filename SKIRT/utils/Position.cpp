/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "Position.hpp"

//////////////////////////////////////////////////////////////////////

Position::Position(double u, double v, double w, CoordinateSystem coordtype) : Vec()
{
    switch (coordtype)
    {
        case CoordinateSystem::CARTESIAN:
        {
            set(u, v, w);
            break;
        }
        case CoordinateSystem::CYLINDRICAL:
        {
            double R = u;
            double phi = v;
            set(R * cos(phi), R * sin(phi), w);
            break;
        }
        case CoordinateSystem::SPHERICAL:
        {
            double r = u;
            double theta = v;
            double phi = w;
            double costheta = cos(theta);
            double sintheta = sin(theta);
            double cosphi = cos(phi);
            double sinphi = sin(phi);
            set(r * sintheta * cosphi, r * sintheta * sinphi, r * costheta);
            break;
        }
    }
}

//////////////////////////////////////////////////////////////////////

Position::Position(double r, Direction bfk) : Vec(r * bfk) {}

//////////////////////////////////////////////////////////////////////

Position::Position(Direction bfk) : Vec(bfk) {}

//////////////////////////////////////////////////////////////////////

double Position::radius() const
{
    return norm();
}

//////////////////////////////////////////////////////////////////////

double Position::cylRadius() const
{
    return sqrt(x() * x() + y() * y());
}

//////////////////////////////////////////////////////////////////////

double Position::height() const
{
    return z();
}

//////////////////////////////////////////////////////////////////////

void Position::cartesian(double& x, double& y, double& z) const
{
    x = Vec::x();
    y = Vec::y();
    z = Vec::z();
}

//////////////////////////////////////////////////////////////////////

void Position::spherical(double& r, double& theta, double& phi) const
{
    r = radius();
    if (r == 0)
    {
        theta = 0;
        phi = 0;
    }
    else
    {
        theta = acos(z() / r);
        phi = atan2(y(), x());
    }
}

//////////////////////////////////////////////////////////////////////

void Position::cylindrical(double& R, double& phi, double& z) const
{
    R = cylRadius();
    phi = atan2(y(), x());
    z = Vec::z();
}

//////////////////////////////////////////////////////////////////////
