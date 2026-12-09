/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "Band.hpp"
#include "NR.hpp"

////////////////////////////////////////////////////////////////////

namespace
{
    // Integral of exp(z*t) for 0 <= t <= 1, including its limit at z=0.
    double expIntegral(double z)
    {
        return z == 0. ? 1. : std::expm1(z) / z;
    }

    // Integrate a power-law SED multiplied by a linear transmission on [a,b].
    // The caller has already checked that both luminosities are positive.
    double integrateInterval(double a, double b, double La, double Lb, double Ta, double Tb)
    {
        double width = b - a;
        if (width <= 0. || (Ta == 0. && Tb == 0.)) return 0.;
        if (La == Lb) return width * La * (0.5 * Ta + 0.5 * Tb);

        double h = width / a;
        double q = std::log1p(h);
        double ratio = Lb / La;
        double s = ratio > 0. && std::isfinite(ratio) ? std::log(ratio) : std::log(Lb) - std::log(La);

        // For narrow intervals with modest spectral variation, integrate the
        // convergent binomial series in u=(lambda-a)/(b-a) directly. This
        // avoids cancellation in the difference of two power-law integrals.
        if (q < 0.1 && std::abs(s) < 0.5)
        {
            double A = 0.5, B = 0.5;
            double c = 1.;
            double ah = s * (h / q);
            for (int n = 1; n <= 64; ++n)
            {
                c *= (ah - (n - 1) * h) / n;
                double dB = c / (n + 2.);
                A += dB / (n + 1.);
                B += dB;
                if (std::abs(dB) <= std::numeric_limits<double>::epsilon() * std::abs(B)) break;
            }
            return width * La * (Ta * A + Tb * B);
        }

        // Use t=log(lambda/a)/q. Reverse the interval if necessary so that
        // z=log(b*Lb/(a*La)) is nonpositive and exp(z*t) cannot overflow.
        double z = s + q;
        if (z > 0.)
        {
            std::swap(a, b);
            std::swap(La, Lb);
            std::swap(Ta, Tb);
            q = -q;
            z = -z;
        }
        double E = expIntegral(z);
        double A, B;
        if (std::abs(q) < 0.1)
        {
            // Here the spectral variation is large enough that z and z+q
            // are bounded away from zero. Integration by parts avoids a
            // divided difference of almost equal exponential integrals.
            double k = q / std::expm1(q);
            A = (k * expIntegral(z + q) - 1.) / z;
            B = (std::exp(z) - k * E) / (z + q);
        }
        else if (q > 0.)
        {
            // Scale the exponential integral by exp(-q) to avoid large
            // intermediate exponentials when the interval is wide.
            double r = std::exp(-q);
            double zp = z + q;
            double J = zp > 0.5 ? (std::exp(z) - r) / zp : r * expIntegral(zp);
            double d = -std::expm1(-q);
            A = (E - J) / d;
            B = (J - r * E) / d;
        }
        else
        {
            double F = expIntegral(z + q);
            double d = std::expm1(q);
            A = (std::exp(q) * E - F) / d;
            B = (F - E) / d;
        }
        return (a * std::abs(q)) * La * (Ta * A + Tb * B);
    }

    // Retain exact tabulated values at the endpoints of an SED segment.
    double spectralValue(double x, double a, double b, double La, double Lb)
    {
        if (x == a) return La;
        if (x == b) return Lb;
        return NR::interpolateLogLog(x, a, b, La, Lb);
    }
}

////////////////////////////////////////////////////////////////////

void Band::setupSelfAfter()
{
    SimulationItem::setupSelfAfter();

    // obtain the data size and pointers
    _size = dataSize();
    _lambdav = wavelengthData();
    _transv = transmissionData();

    // calculate the pivot wavelength, assuming a normalized transmission curve
    double integral = 0.;
    for (size_t i = 1; i != _size; ++i)
    {
        double dlambda = _lambdav[i] - _lambdav[i - 1];
        double lambda = 0.5 * (_lambdav[i - 1] + _lambdav[i]);
        double trans = 0.5 * (_transv[i - 1] + _transv[i]);
        integral += trans * dlambda / lambda / lambda;
    }
    _pivot = 1. / sqrt(integral);

    // calculate the effective width, assuming a normalized transmission curve
    _width = 1. / *std::max_element(_transv, _transv + _size);
}

////////////////////////////////////////////////////////////////////

Range Band::wavelengthRange() const
{
    return Range(_lambdav[0], _lambdav[_size - 1]);
}

////////////////////////////////////////////////////////////////////

double Band::transmission(double wavelength) const
{
    // interpolate from the normalized transmission curve
    size_t index = std::upper_bound(_lambdav, _lambdav + _size, wavelength) - _lambdav;
    if (index == 0 || index >= _size) return 0.;
    double T =
        NR::interpolateLinLin(wavelength, _lambdav[index - 1], _lambdav[index], _transv[index - 1], _transv[index]);

    // scale to relative transmission
    return T * _width;
}

////////////////////////////////////////////////////////////////////

double Band::meanSpecificLuminosity(const Array& lambdav, const Array& pv) const
{
    if (lambdav.size() < 2 || _size < 2) return 0.;

    // Restrict the integration to the overlap between the SED and band.
    double left = std::max(lambdav[0], _lambdav[0]);
    double last = std::min(lambdav[lambdav.size() - 1], _lambdav[_size - 1]);
    if (left >= last) return 0.;

    // Walk the two sorted grids together instead of constructing, sorting,
    // and resampling a separate merged grid. The right indices refer to the
    // original SED and transmission segments containing the current interval.
    size_t i = std::upper_bound(begin(lambdav), end(lambdav), left) - begin(lambdav);
    size_t j = std::upper_bound(_lambdav, _lambdav + _size, left) - _lambdav;
    double integral = 0.;
    while (left < last)
    {
        double right = std::min(lambdav[i], _lambdav[j]);
        right = std::min(right, last);

        // NR::interpolateLogLog and NR::cdf2 both assign zero luminosity
        // to the interior of a segment if either original endpoint is nonpositive.
        // Test the original segment, not the endpoints of the merged interval.
        if (right > left && pv[i - 1] > 0. && pv[i] > 0. && (_transv[j - 1] != 0. || _transv[j] != 0.))
        {
            double La = spectralValue(left, lambdav[i - 1], lambdav[i], pv[i - 1], pv[i]);
            double Lb = spectralValue(right, lambdav[i - 1], lambdav[i], pv[i - 1], pv[i]);

            // Interpolate the normalized transmission within its original
            // segment, including a possibly nonzero last tabulated value.
            // This directly incorporates the effective-width normalization.
            double Ta = NR::interpolateLinLin(left, _lambdav[j - 1], _lambdav[j], _transv[j - 1], _transv[j]);
            double Tb = NR::interpolateLinLin(right, _lambdav[j - 1], _lambdav[j], _transv[j - 1], _transv[j]);
            if (La > 0. && Lb > 0.) integral += integrateInterval(left, right, La, Lb, Ta, Tb);
        }

        left = right;
        if (right == lambdav[i]) ++i;
        if (right == _lambdav[j]) ++j;
    }
    return integral;
}

////////////////////////////////////////////////////////////////////

double Band::pivotWavelength() const
{
    return _pivot;
}

////////////////////////////////////////////////////////////////////

double Band::effectiveWidth() const
{
    return _width;
}

////////////////////////////////////////////////////////////////////
