/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2024 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenPDAC.
    This file was derived from the multiphaseEuler solver in OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "SinclairJackson.H"
#include "addToRunTimeSelectionTable.H"
#include "phaseSystem.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace radialModels
{
defineTypeNameAndDebug(SinclairJackson, 0);

addToRunTimeSelectionTable(radialModel, SinclairJackson, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radialModels::SinclairJackson::SinclairJackson(
    const dictionary& coeffDict, const phaseSystem& fluid)
: radialModel(coeffDict, fluid)
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radialModels::SinclairJackson::~SinclairJackson() {}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::PtrList<Foam::volScalarField> Foam::radialModels::SinclairJackson::g0(
    const phaseModel& phasei,
    const phaseModel& continuousPhase,
    const dimensionedScalar& alphaMinFriction,
    const volScalarField& alphasMax) const
{
    const volScalarField& alphai = phasei;
    const label& indexi = phasei.index();
    const phaseSystem& fluid = phasei.fluid();

    PtrList<volScalarField> g0_mm(fluid.phases().size());
    PtrList<volScalarField> g0_im(fluid.phases().size());

    volScalarField const_sum(alphai / phasei.d());

    forAll(fluid.phases(), phaseIdx)
    {
        const phaseModel& phase = fluid.phases()[phaseIdx];

        if ((&phase != &continuousPhase) and !(phaseIdx == indexi))
        {
            const volScalarField& alpha = phase;
            const_sum += alpha / phase.d();
        }
    }

    volScalarField alphas(1.0 - continuousPhase);

    volScalarField g0(1.0
                      / (1 - cbrt(min(alphas, alphaMinFriction) / alphasMax)));

    forAll(fluid.phases(), phaseIdx)
    {
        const phaseModel& phase = fluid.phases()[phaseIdx];

        if (&phase != &continuousPhase)
        {
            g0_mm.set(
                phaseIdx,
                volScalarField("g0_mm" + phasei.name() + "_" + phase.name(),
                               g0 + 0.5 * phase.d() * const_sum));
        }
    }

    forAll(g0_im, iter)
    {
        const phaseModel& phase = fluid.phases()[iter];

        if (&phase != &continuousPhase)
        {
            g0_im.set(iter,
                      volScalarField(
                          "g0_im" + phasei.name() + "_" + phase.name(),
                          (phase.d() * g0_mm[indexi] + phasei.d() * g0_mm[iter])
                              / (phasei.d() + phase.d())));
        }
    }

    return g0_im;
}

// ************************************************************************* //
