// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef radialContactRow_H
#define radialContactRow_H
#include "phaseSystem.H"

namespace Foam
{
namespace radialModels
{
// S_i = sum_j alpha_j g_ij. Independent solid fractions, gas = 1-s.
// Four dimensionless moments s, L, A, B and their partial derivatives.
// One row at a time, fixed local packing and particle properties.
class radialContactRow
{
    const volScalarField di;
    const bool quadratic;
    volScalarField s, L, A, B, S, ds, dL, dA, dB;

    tmp<volScalarField> radius(const volScalarField& dj) const
    {
        const dimensionedScalar eps(dimLength, quadratic ? ROOTVSMALL : 0);
        return dj / (di + dj + eps);
    }

    void sinclairJackson(const dimensionedScalar& onset,
                         const volScalarField& packing)
    {
        const volScalarField z(cbrt(min(s, onset) / packing));
        const volScalarField G(1 / (1 - z));
        S = s * G + A * L;
        // Finite at zero. Use the capped side at equality.
        ds = G + pos(onset - s) * z * sqr(G) / 3.0;
        dL = A;
        dA = L;
    }

    // G=1/D, h=-dD/ds. Lebowitz omits the quadratic moment.
    void polynomial(const volScalarField& G, const volScalarField& h)
    {
        const volScalarField u(L * G);
        const scalar k = quadratic ? 2 : 0;
        S = G * (s + 3 * A * u + k * B * sqr(u));
        ds = G + h * sqr(G) * (s + 6 * A * u + 3 * k * B * sqr(u));
        dL = sqr(G) * (3 * A + 2 * k * B * u);
        dA = 3 * G * u;
        dB = k * G * sqr(u);
    }

public:
    radialContactRow(const phaseModel& phase,
                     const phaseModel& gas,
                     const volScalarField& packing)
    : di(phase.d()),
      quadratic(phase.fluid().radial().type() == "CarnahanStarling"
                || phase.fluid().radial().type() == "MansooriBoublick"),
      s(0 * phase), L(0 * phase), A(0 * phase), B(0 * phase), S(0 * phase),
      ds(0 * phase), dL(0 * phase), dA(0 * phase), dB(0 * phase)
    {
        const phaseSystem& fluid = phase.fluid();
        const word& law = fluid.radial().type();
        const auto& onset = fluid.alphaMinFriction();
        forAll(fluid.phases(), j)
        {
            const phaseModel& other = fluid.phases()[j];
            if (&other == &gas) continue;
            const volScalarField dj(other.d());
            const volScalarField r(radius(dj));
            s += other;
            L += other * di / dj;
            A += other * r;
            if (quadratic) B += other * sqr(r);
        }

        if (law == "SinclairJackson")
        {
            sinclairJackson(onset, packing);
        }
        else if (law == "MansooriBoublick")
        {
            const volScalarField M(max(packing, scalar(ROOTVSMALL)));
            const volScalarField D(1 - min(s, onset) / M);
            polynomial(1 / max(D, scalar(SMALL)),
                       pos(onset - s) * pos(D - SMALL) / M);
        }
        else if (law == "Lebowitz" || law == "CarnahanStarling")
        {
            // Use the gas denominator of g0 and g0prime. Maintain the
            // constrained derivative -d(alpha_g)/d(alpha_j) = 1.
            polynomial(1 / gas, 1 + 0 * s);
        }
        else
        {
            FatalErrorInFunction << "No contact derivative for " << law
                                 << exit(FatalError);
        }
    }

    const volScalarField& value() const { return S; }

    tmp<volScalarField> derivative(const phaseModel& other) const
    {
        const volScalarField dj(other.d());
        const volScalarField r(radius(dj));
        return ds + dL * di / dj + dA * r + dB * sqr(r);
    }

    // S_i + DS_i[alpha], without dividing by the phase abundance.
    tmp<volScalarField> collective() const
    {
        return S + ds * s + dL * L + dA * A + dB * B;
    }
};
}
}
#endif
