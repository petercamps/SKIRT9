/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef QUADRICS_HPP
#define QUADRICS_HPP

#include "Vec.hpp"

////////////////////////////////////////////////////////////////////

/** This static class offers a collection of low-level geometric building blocks: raising a value
    to the second or third power, solving a quadratic equation, and a set of elementary
    sphere/plane tests and ray/quadric intersections centered on or relative to the origin.

    <b>Entering and leaving a surface</b>

    A path that is followed through the cells of a spatial grid needs the distance to the first
    intersection with each of the surfaces that bound the current cell. If the path (almost)
    touches such a surface, the round-off errors determine whether there are zero or two
    intersections, and whether the current position is inside or outside of the surface. If the
    path is assumed to cross the surface from one cell to the next, but not to cross it back a tiny
    distance further on, it continues in the wrong cells. Paths that exactly touch a surface are
    common for a parallel projection along a coordinate axis.

    To avoid this problem, there are separate functions for entering and for leaving a surface. The
    caller knows on which side of the surface the current cell is located, so that this does not
    need to be derived from the current position. All of these surfaces are convex, which has the
    following consequences:

    - A path that is outside of the surface can enter the surface or not. A path that just touches
    the surface does not enter it. This is the case if the discriminant of the equation for the
    intersections is smaller than \f$10^{-14}\f$ times the square of the distance to the origin. Any
    part of the path inside the surface is then so close to the surface that it does not matter on
    which side it is.

    - A path that is inside the surface always leaves it, except in a direction in which the
    surface extends to infinity. If round-off errors put the current position on or just outside of
    the surface, the path leaves it immediately. In this case, the functions return a tiny positive
    distance, because a value of zero indicates that there is no intersection.

    All implementations are provided inline in the header. */
class Quadrics final
{
    // small value
    static constexpr double EPS = 1e-12;

    // the discriminant of the equation for the intersections of a path with a surface, relative to the terms in this
    // discriminant, below which the path is considered to touch the surface rather than to cross it
    static constexpr double TOUCH = 1e-14;

    //======================== Powers =======================

public:
    /** This function returns \f$x^2\f$. */
    static double square(double x) { return x * x; }

    /** This function returns \f$x^3\f$. */
    static double cube(double x) { return x * x * x; }

    /** This function returns \f$x_1^3 - x_0^3 = (x_1-x_0)(x_1^2 + x_1 x_0 + x_0^2)\f$. The second
        form is used because it is more numerically stable. */
    static double cube(double x0, double x1) { return (x1 - x0) * (x1 * x1 + x1 * x0 + x0 * x0); }

    /** This function returns \f$\sqrt{a^2-b^2}\f$ for \f$|a|\ge|b|\f$, computed as
        \f$\sqrt{(a-b)(a+b)}\f$ rather than directly from \f$a^2-b^2\f$, to avoid the loss of
        precision that direct evaluation would incur through catastrophic cancellation when
        \f$|a|\f$ and \f$|b|\f$ are close. The argument to the square root is clamped to zero in
        case rounding error would otherwise make it (slightly) negative even though the exact
        value is nonnegative. */
    static double sqrtDiffSquares(double a, double b) { return sqrt(max(0., (a - b) * (a + b))); }

    //======================== Quadratic equations =======================

public:
    /** This function determines the solutions of \f$x^2 + 2bx + c = 0\f$. If there are two
        distinct real solutions, they are stored in the arguments x1 and x2, and the function
        returns 2. Otherwise, i.e. if there are no real solutions or there is just one real
        solution, x1 and x2 remain unchanged, and the function returns 0.

        Evaluating \f$-b \pm \sqrt{b^2-c}\f$ directly for both roots would lose precision through
        catastrophic cancellation whenever the two terms nearly cancel for one of the roots. To
        avoid this, only the root for which \f$-b\f$ and the square root have the same sign --
        so that they add rather than cancel -- is evaluated directly: \f$-b-\sqrt{b^2-c}\f$ if
        \f$b>0\f$ (since \f$-b\f$ is then negative), or \f$-b+\sqrt{b^2-c}\f$ otherwise. The other
        root is then obtained from Vieta's formula \f$x_1 x_2 = c\f$. */
    static int distinctSolutions(double b, double c, double& x1, double& x2)
    {
        if (b * b > c)  // if discriminant is strictly positive, there are two distinct real solutions
        {
            if (b > 0)  // x1 is always negative
            {
                x1 = -b - sqrt(b * b - c);
                x2 = c / x1;
            }
            else  // x2 is always positive
            {
                x2 = -b + sqrt(b * b - c);
                x1 = c / x2;
            }
            return 2;
        }
        return 0;
    }

    /** This function determines the solutions of \f$ax^2 + 2bx + c = 0\f$. If there are two
        distinct real solutions, they are stored in the arguments x1 and x2, and the function
        returns 2. If the equation degenerates to a linear equation with a single finite solution,
        this solution is stored in the argument x1. In that case, x2 remains unchanged and the
        function returns 1. Otherwise, i.e. if there are no real solutions or the non-generate
        quadratic equation has two identical solutions, x1 and x2 remain unchanged, and the
        function returns 0. */
    static int distinctSolutions(double a, double b, double c, double& x1, double& x2)
    {
        if (std::abs(a) > EPS) return distinctSolutions(b / a, c / a, x1, x2);
        double x = -0.5 * c / b;
        if (std::isfinite(x))
        {
            x1 = x;
            return 1;
        }
        return 0;
    }

    //======================== Entering and leaving a surface =======================

private:
    // For a path outside of a surface, this function returns the distance to the position where it enters the surface,
    // or zero if there is no such position. The distance is the smallest solution of x^2 + 2bx + c = 0. The path does
    // not enter the surface if it moves away from it, or if the discriminant is smaller than the given scale times the
    // TOUCH constant. As in distinctSolutions(), the solution is obtained from the other one to avoid cancellation.
    static double entryDistance(double b, double c, double scale)
    {
        double discriminant = b * b - c;
        if (discriminant < TOUCH * scale) return 0.;  // test this first because a path most often misses the surface
        if (b >= 0.) return 0.;
        return max(c / (-b + sqrt(discriminant)), DBL_MIN);
    }

    // For a path inside a surface, this function returns the distance to the position where it leaves the surface. The
    // distance is the largest solution of x^2 + 2bx + c = 0. The path leaves the surface even if round-off errors put
    // the current position just outside, or if they cause the discriminant to be negative.
    static double exitDistance(double b, double c)
    {
        double root = sqrt(max(0., b * b - c));
        return max(b > 0. ? c / (-b - root) : -b + root, DBL_MIN);
    }

    //======================== Spheres =======================

public:
    /** This function returns the volume of a sphere with given radius, \f$V = \frac{4}{3}\pi
        r^3\f$. */
    static double volumeSphere(double radius) { return (4. / 3.) * M_PI * cube(radius); }

    /** This function returns true if the given position is inside the sphere with given center and
        radius, and false otherwise (a position exactly on the sphere's surface counts as inside).
        */
    static bool isPositionInSphere(Vec p, Vec center, double radius) { return (p - center).norm2() <= square(radius); }

    /** This function returns true if the specified spheres overlap or touch, and false otherwise.
        */
    static bool doSpheresOverlap(Vec center1, double radius1, Vec center2, double radius2)
    {
        return (center1 - center2).norm2() <= square(radius1 + radius2);
    }

    /** This function returns true if the sphere with given center and radius is fully inside the
        spherical shell, centered on the origin, with given inner and outer radii (no straggling
        nor touching allowed). */
    static bool isSphereInShell(Vec center, double radius, double rmin, double rmax)
    {
        const double rho = center.norm();
        return rho - radius > rmin && rho + radius < rmax;
    }

private:
    // returns the minimum, over t ranging across the interval [tlo,thi], of amp*cos(t-phase),
    // where amp is assumed nonnegative; used by isSphericalCellInSphere() to locate the point on a bounded
    // arc (in azimuth or in polar angle) that lies farthest, in the sense of this cosine
    // projection, from a given reference direction
    static double minCosineOverInterval(double amp, double phase, double tlo, double thi)
    {
        double antipodal = phase + M_PI;                        // phase is in (-pi,pi], so this lies in (0,2pi]
        if (antipodal > M_PI) antipodal -= 2. * M_PI;           // wrap back into (-pi,pi]
        if (antipodal >= tlo && antipodal <= thi) return -amp;  // the global minimum falls inside the arc
        return min(amp * cos(tlo - phase), amp * cos(thi - phase));
    }

public:
    /** This function returns true if the "spherical box" cell -- the region with radius between
        rmin and rmax, polar angle (colatitude) between thetaMin and thetaMax, and azimuth between
        phiMin and phiMax, all measured around the origin -- lies fully inside the sphere with the
        given center and radius (touching allowed).

        The radial extent is handled exactly: for a fixed direction, the squared distance to a
        point at radius r is a convex function of r, so its maximum over [rmin,rmax] is always
        attained at one of the two endpoints, regardless of curvature. What remains is finding the
        direction within the cell's angular box that lies farthest, in projection, from the
        sphere's center. Because the azimuthal term of that projection is scaled by sin(theta),
        which is nonnegative throughout the box, the farthest azimuth can be found first,
        independently of theta, and the result then feeds a second, one-dimensional search over
        theta. Each of those two searches reduces to checking whether the antipodal direction falls
        within the relevant bound, and otherwise evaluating the two boundary values -- never a full
        numerical optimization. */
    static bool isSphericalCellInSphere(double rmin, double rmax, double thetaMin, double thetaMax, double phiMin,
                                        double phiMax, Vec center, double radius)
    {
        double phiC = atan2(center.y(), center.x());
        double Cxy = sqrt(square(center.x()) + square(center.y()));
        double farthestAzimuthProjection = minCosineOverInterval(Cxy, phiC, phiMin, phiMax);

        double psi = atan2(farthestAzimuthProjection, center.z());
        double R = sqrt(square(farthestAzimuthProjection) + square(center.z()));
        double farthestProjection = minCosineOverInterval(R, psi, thetaMin, thetaMax);

        double c2 = center.norm2();
        double d2min = square(rmin) - 2. * rmin * farthestProjection + c2;
        double d2max = square(rmax) - 2. * rmax * farthestProjection + c2;
        return max(d2min, d2max) <= square(radius);
    }

    /** This function determines the circle formed by intersecting a sphere (given its radius and
        its center's coordinate along the axis perpendicular to the plane) with a coordinate plane
        through the origin. It returns true and sets circleRadius if the sphere reaches the plane;
        it returns false (leaving circleRadius unchanged) if it doesn't. The circle's center in the
        plane is simply the sphere center's own two in-plane coordinates, so the caller already has
        those and doesn't need them returned here.

        By the Pythagorean relation between the sphere's radius \f$R\f$, its center's
        out-of-plane offset \f$d\f$, and the radius \f$\rho\f$ of the circle cut out of the plane,
        \f[ \rho = \sqrt{R^2 - d^2}, \f] which is real, and thus returned, only if \f$|d|<R\f$. */
    static bool sphereIntersectsPlane(double sphereRadius, double outOfPlaneCenterCoord, double& circleRadius)
    {
        if (std::abs(outOfPlaneCenterCoord) >= sphereRadius) return false;
        circleRadius = sqrtDiffSquares(sphereRadius, outOfPlaneCenterCoord);
        return true;
    }

    /** For a path outside of the sphere of given radius centered at the origin, this function
        returns the distance to the position where the ray \f$({\bf{r}}_0, \hat{\bf{k}})\f$ enters
        the sphere, or zero if the ray does not enter the sphere (see the class documentation).

        Substituting \f${\bf{p}}(s) = {\bf{r}}_0 + s\hat{\bf{k}}\f$ into the sphere's defining
        equation \f$|{\bf{p}}|^2 = \text{radius}^2\f$ gives the quadratic \f[ s^2 + 2s\,
        ({\bf{r}}_0\cdot\hat{\bf{k}}) + (r_0^2 - \text{radius}^2) = 0, \f] whose smallest
        solution is the returned distance. */
    static double entryIntersectionSphere(Vec r0, Vec k, double radius)
    {
        double r2 = r0.norm2();
        return entryDistance(Vec::dot(r0, k), r2 - square(radius), r2);
    }

    /** For a path inside the sphere of given radius centered at the origin, this function returns
        the distance to the position where the ray \f$({\bf{r}}_0, \hat{\bf{k}})\f$ leaves the
        sphere (see the class documentation). This distance is the largest solution of the
        quadratic equation given for entryIntersectionSphere(). */
    static double exitIntersectionSphere(Vec r0, Vec k, double radius)
    {
        return exitDistance(Vec::dot(r0, k), r0.norm2() - square(radius));
    }

    /** This function determines the solutions of the intersection of the ray \f$({\bf{r}}_0,
        \hat{\bf{k}})\f$ with the sphere of given radius centered at the origin. It solves the
        quadratic equation given for entryIntersectionSphere() through distinctSolutions(), so that
        both roots are returned. The return value has the same meaning as for distinctSolutions():
        2 for two distinct solutions (stored in x1 and x2), or 0 if there are none. */
    static int distinctIntersectionsSphere(Vec r0, Vec k, double radius, double& x1, double& x2)
    {
        return distinctSolutions(Vec::dot(r0, k), r0.norm2() - square(radius), x1, x2);
    }

    /** This is the counterpart of entryIntersectionSphere() for a sphere with an arbitrary center.
        The ray is translated so that the sphere's center coincides with the origin. */
    static double entryIntersectionSphere(Vec r0, Vec k, Vec center, double radius)
    {
        return entryIntersectionSphere(r0 - center, k, radius);
    }

    /** This is the counterpart of exitIntersectionSphere() for a sphere with an arbitrary center.
        The ray is translated so that the sphere's center coincides with the origin. */
    static double exitIntersectionSphere(Vec r0, Vec k, Vec center, double radius)
    {
        return exitIntersectionSphere(r0 - center, k, radius);
    }

    //======================== Cones and meridional planes through the origin =======================

public:
    /** This function returns the distance to the position where the ray \f$({\bf{r}}_0,
        \hat{\bf{k}})\f$ crosses the cone that has its apex in the origin and is aligned with the
        z-axis, or zero if the ray does not cross the cone (see the class documentation). The cone
        opens toward positive z if the given cosine of its opening angle \f$\theta\f$ is positive,
        and toward negative z if this cosine is negative. The \em inside argument indicates whether
        the path is inside the cone, i.e. in the region around the z-axis, or outside of it, in the
        region that includes the xy-plane. The degenerate cone with zero cosine (i.e. the xy-plane)
        is handled as a special case, for which the \em inside argument is ignored.

        Substituting \f${\bf{p}}(s) = {\bf{r}}_0 + s\hat{\bf{k}}\f$ into the defining equation
        \f$\cos^2\theta\,|{\bf{p}}|^2 = p_z^2\f$ of the double cone, which opens to both sides,
        gives the quadratic \f[ (\cos^2\theta - k_z^2)\,s^2 + 2s\,(\cos^2\theta\,({\bf{r}}_0\cdot
        \hat{\bf{k}}) - r_{0,z}\,k_z) + (\cos^2\theta\,r_0^2 - r_{0,z}^2) = 0. \f] There are three
        cases, depending on the first coefficient \f$a=\cos^2\theta - k_z^2\f$:

        - If \f$a>0\f$, both solutions are on the same side of the xy-plane, so that the ray enters
        and leaves the cone, as for a sphere.

        - If \f$a<0\f$, there is a solution on each side of the xy-plane, and the ray crosses the
        cone just once. It enters the cone if \f$k_z\f$ and \f$\cos\theta\f$ have the same sign, and
        it leaves the cone otherwise.

        - If \f$a\approx0\f$, the ray is parallel to the surface of the cone, and there is a single
        solution, or none if the ray runs along the surface.

        If the path is on the other side of the xy-plane than the cone, the returned distance may
        refer to the opposite cone. The caller should therefore compare the distance to that of the
        xy-plane. */
    static double intersectionCone(Vec r0, Vec k, double cosTheta, bool inside)
    {
        // degenerate cone identical to xy-plane; intersection exists only if not parallel to it
        if (!cosTheta)
        {
            if (std::abs(k.z()) < EPS) return 0.;
            double s = -r0.z() / k.z();
            return s > 0. ? s : 0.;
        }

        double c2 = square(cosTheta);
        double r2 = r0.norm2();
        double a = c2 - square(k.z());
        double b = c2 * Vec::dot(r0, k) - r0.z() * k.z();
        double c = c2 * r2 - square(r0.z());

        // the ray enters and leaves the cone, or misses it
        if (a > EPS) return inside ? exitDistance(b / a, c / a) : entryDistance(b / a, c / a, r2 / square(a));

        // the ray crosses the cone just once; there is no intersection if this already happened
        bool enters = k.z() * cosTheta > 0.;
        if (inside == enters) return 0.;
        if (a < -EPS) return inside ? entryDistance(b / a, c / a, 0.) : exitDistance(b / a, c / a);

        // the ray is parallel to the surface of the cone
        double rate = inside ? b : -b;
        if (rate <= 0. || square(rate) < TOUCH * r2) return 0.;
        return max(-0.5 * c / b, DBL_MIN);
    }

    /** This function determines the solutions of the intersection of the ray \f$({\bf{r}}_0,
        \hat{\bf{k}})\f$ with the double cone, opening to both sides of the xy-plane, that is
        centered on the origin and aligned with the z-axis, and has the given cosine of its opening
        angle. It solves the quadratic equation given for intersectionCone() through
        distinctSolutions(), so that both roots (or the single root of a linearly-degenerate case)
        are returned. The degenerate cone with zero cosine (i.e. the xy-plane) is handled as a
        special case, with at most one solution, obtained only if the ray is not parallel to it.
        The return value has the same meaning as for distinctSolutions(): 2 for two distinct
        solutions (stored in x1 and x2), 1 for a single solution (stored in x1), or 0 for none. */
    static int distinctIntersectionsCone(Vec r0, Vec k, double cosTheta, double& x1, double& x2)
    {
        double c2 = square(cosTheta);
        if (!c2)
        {
            // degenerate cone identical to xy-plane; at most one solution, and only if not parallel
            if (std::abs(k.z()) < EPS) return 0;
            x1 = -r0.z() / k.z();
            return 1;
        }
        return distinctSolutions(c2 - square(k.z()), c2 * Vec::dot(r0, k) - r0.z() * k.z(),
                                 c2 * r0.norm2() - square(r0.z()), x1, x2);
    }

    /** This function returns the distance to the intersection of the ray \f$({\bf{r}}_0,
        \hat{\bf{k}})\f$ with the meridional half-plane, through the origin and the z-axis, at the
        azimuth with given sine and cosine, or zero if the ray direction is parallel to the plane.

        Substituting \f${\bf{p}}(s) = {\bf{r}}_0 + s\hat{\bf{k}}\f$ into the plane's defining
        equation \f$p_x\sin\varphi - p_y\cos\varphi = 0\f$ and solving for \f$s\f$ gives \f[ s =
        -\frac{r_{0,x}\sin\varphi - r_{0,y}\cos\varphi}{k_x\sin\varphi - k_y\cos\varphi}. \f] */
    static double intersectionMeridionalPlane(Vec r0, Vec k, double sinPhi, double cosPhi)
    {
        double q = k.x() * sinPhi - k.y() * cosPhi;
        if (std::abs(q) < EPS) return 0.;
        return -(r0.x() * sinPhi - r0.y() * cosPhi) / q;
    }

    //======================== Cylinders around the z-axis and horizontal planes =======================

public:
    /** For a path outside of the infinite cylinder of given radius, centered on and aligned with
        the z-axis, this function returns the distance to the position where the ray
        \f$({\bf{r}}_0, \hat{\bf{k}})\f$ enters the cylinder, or zero if the ray does not enter the
        cylinder or is parallel to the z-axis (see the class documentation). The squared length
        \f$k_x^2+k_y^2\f$ of the projection of \f$\hat{\bf{k}}\f$ onto the xy-plane is passed in as
        kq2 rather than recomputed, because the caller typically needs the intersections with
        several cylinders of different radii for the same ray, all sharing the same kq2.

        Substituting \f${\bf{p}}(s) = {\bf{r}}_0 + s\hat{\bf{k}}\f$ into the cylinder's defining
        equation \f$p_x^2+p_y^2 = \text{radius}^2\f$ gives the quadratic \f[ (k_x^2+k_y^2)\,s^2 +
        2s\,(r_{0,x}k_x + r_{0,y}k_y) + (r_{0,x}^2 + r_{0,y}^2 - \text{radius}^2) = 0, \f] whose
        smallest solution is the returned distance; kq2 is the leading coefficient
        \f$k_x^2+k_y^2\f$. */
    static double entryIntersectionCylinder(Vec r0, Vec k, double kq2, double radius)
    {
        if (std::abs(kq2) < EPS) return 0.;
        double b = r0.x() * k.x() + r0.y() * k.y();
        double R2 = square(r0.x()) + square(r0.y());
        return entryDistance(b / kq2, (R2 - square(radius)) / kq2, R2 / kq2);
    }

    /** For a path inside the infinite cylinder described in entryIntersectionCylinder(), this
        function returns the distance to the position where the ray \f$({\bf{r}}_0,
        \hat{\bf{k}})\f$ leaves the cylinder, or zero if the ray is parallel to the z-axis (see the
        class documentation). This distance is the largest solution of the same quadratic
        equation; kq2 has the same meaning as well. */
    static double exitIntersectionCylinder(Vec r0, Vec k, double kq2, double radius)
    {
        if (std::abs(kq2) < EPS) return 0.;
        double b = r0.x() * k.x() + r0.y() * k.y();
        double c = square(r0.x()) + square(r0.y()) - square(radius);
        return exitDistance(b / kq2, c / kq2);
    }

    /** This function determines the solutions of the intersection of the ray \f$({\bf{r}}_0,
        \hat{\bf{k}})\f$ with the infinite cylinder described in entryIntersectionCylinder(). It
        solves the same quadratic equation through distinctSolutions(), so that both roots are
        returned; kq2 has the same meaning as there. The return value has the same meaning as for
        distinctSolutions(): 2 for two distinct solutions (stored in x1 and x2), or 0 if there are
        none, which includes the case where the ray is parallel to the z-axis (kq2 is zero). */
    static int distinctIntersectionsCylinder(Vec r0, Vec k, double kq2, double radius, double& x1, double& x2)
    {
        if (std::abs(kq2) < EPS) return 0;
        double b = r0.x() * k.x() + r0.y() * k.y();
        double c = square(r0.x()) + square(r0.y()) - square(radius);
        return distinctSolutions(b / kq2, c / kq2, x1, x2);
    }

    /** This function returns the distance to the intersection of the ray \f$({\bf{r}}_0,
        \hat{\bf{k}})\f$ with the horizontal plane, perpendicular to the z-axis, at the given z
        coordinate, or zero if the ray direction is parallel to the plane.

        Substituting \f${\bf{p}}(s) = {\bf{r}}_0 + s\hat{\bf{k}}\f$ into the plane's defining
        equation \f$p_z = z_\text{plane}\f$ and solving for \f$s\f$ gives \f[ s =
        \frac{z_\text{plane} - r_{0,z}}{k_z}. \f] */
    static double intersectionHorizontalPlane(Vec r0, Vec k, double zPlane)
    {
        if (std::abs(k.z()) < EPS) return 0.;
        return (zPlane - r0.z()) / k.z();
    }
};

////////////////////////////////////////////////////////////////////

#endif
