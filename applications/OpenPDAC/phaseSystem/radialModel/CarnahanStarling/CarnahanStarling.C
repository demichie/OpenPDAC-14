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

#include "CarnahanStarling.H"
#include "addToRunTimeSelectionTable.H"
#include "phaseSystem.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace radialModels
{
defineTypeNameAndDebug(CarnahanStarling, 0);

addToRunTimeSelectionTable(radialModel, CarnahanStarling, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radialModels::CarnahanStarling::CarnahanStarling(const dictionary& dict,
                                                       const phaseSystem& fluid)
: radialModel(dict, fluid)
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radialModels::CarnahanStarling::~CarnahanStarling() {}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::PtrList<Foam::volScalarField> Foam::radialModels::CarnahanStarling::g0(
    const phaseModel& phasei,
    const phaseModel& continuousPhase,
    const dimensionedScalar& alphaMinFriction,
    const volScalarField& alphasMax) const
{
    const volScalarField& alphai = phasei;
    const label& indexi = phasei.index();
    const phaseSystem& fluid = phasei.fluid();

    PtrList<volScalarField> g0_im(fluid.phases().size());

    volScalarField eta2(alphai / phasei.d());

    forAll(fluid.phases(), phaseIdx)
    {
        const phaseModel& phase = fluid.phases()[phaseIdx];
        if ((&phase != &continuousPhase) and !(phaseIdx == indexi))
        {
            eta2 += phase / phase.d();
        }
    }

    const volScalarField& denominatorTerm = continuousPhase;

    forAll(g0_im, iter)
    {
        const phaseModel& phasem = fluid.phases()[iter];

        if (&phasem != &continuousPhase)
        {
            const volScalarField di(phasei.d());
            const volScalarField dm(phasem.d());
            const dimensionedScalar smallD("smallD", dimLength, ROOTVSMALL);
            volScalarField term_d(di * dm / (di + dm + smallD));

            g0_im.set(iter,
                      new volScalarField(
                          "g0_im" + phasei.name() + "_" + phasem.name(),
                          1.0 / denominatorTerm
                              + 3.0 * term_d * eta2 / sqr(denominatorTerm)
                              + 2.0 * sqr(term_d) * sqr(eta2)
                                    / pow3(denominatorTerm)));
        }
    }

    return g0_im;
}

// ************************************************************************* //
