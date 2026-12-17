#ifndef OpenPDAC_SchaefferRate_H
#define OpenPDAC_SchaefferRate_H
#include "symmTensor.H"
#include "dimensionedScalar.H"
#include "dictionary.H"
#include <cmath>

namespace Foam
{
namespace schaefferRate
{
    // sqrt(dev(D):dev(D)/2), exactly zero for equal diagonal entries.
    inline scalar rate(const symmTensor& d)
    {
        return sqrt
        (
            (sqr(d.xx()-d.yy()) + sqr(d.yy()-d.zz()) + sqr(d.zz()-d.xx()))/6
          + sqr(d.xy()) + sqr(d.yz()) + sqr(d.xz())
        );
    }

    inline dimensionedScalar readGammaDot0(const dictionary& coeffs)
    {
        dimensionedScalar value("gammaDot0", dimless/dimTime, 1e-6);
        value.readIfPresent(coeffs);
        if (!std::isfinite(value.value()) || value.value() <= 0)
        {
            FatalIOErrorInFunction(coeffs)
                << "gammaDot0 must be finite and strictly positive (1/s)"
                << exit(FatalIOError);
        }
        return value;
    }

    // g and gammaDot0 are rates. a is a kinematic numerator in cells
    // and a pressure on faces. The cap has the units of a divided by g.
    inline scalar boundedNu
    (
        const scalar a,
        const scalar g,
        const scalar limit,
        const dimensionedScalar& gammaDot0
    )
    {
        if (a <= 0 || limit <= 0) return 0;
        return min(limit, a/std::hypot(g, gammaDot0.value()));
    }
}
}
#endif
