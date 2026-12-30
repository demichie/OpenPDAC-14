// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef OpenPDAC_standardAtmosphere_H
#define OpenPDAC_standardAtmosphere_H

#include "scalar.H"
#include "error.H"

namespace Foam
{
namespace ISA
{
    // Geometric altitude above mean sea level [m] to geopotential height.
    inline scalar height(const scalar z)
    {
        constexpr scalar radius = 6356766;
        if (z <= -radius)
            FatalErrorInFunction << "Invalid altitude " << z << exit(FatalError);
        const scalar h = radius*z/(radius + z);
        if (h < -610 || h > 84852)
            FatalErrorInFunction << "Outside ISA height range: " << h << exit(FatalError);
        return h;
    }

    // ISA layers, SI units. Integrate dry-air pressure only for the roof.
    inline scalar temperature(const scalar z, scalar* pressure = nullptr)
    {
        const scalar h = height(z);
        constexpr scalar levels[] = {0, 11000, 20000, 32000, 47000, 51000, 71000, 84852};
        constexpr scalar lapse[] = {-0.0065, 0, 0.001, 0.0028, 0, -0.0028, -0.002};
        constexpr scalar gOverR = 9.80665/287.05287;
        scalar T = 288.15;
        if (pressure) *pressure = 101325;
        for (int i=0; i<7; ++i)
        {
            const scalar dh = min(h, levels[i+1]) - levels[i];
            const scalar next = T + lapse[i]*dh;
            if (pressure)
            {
                *pressure *= lapse[i] == 0
                    ? exp(-gOverR*dh/T)
                    : pow(next/T, -gOverR/lapse[i]);
            }
            T = next;
            if (h <= levels[i+1]) break;
        }
        return T;
    }
}
}
#endif
