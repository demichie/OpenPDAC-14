/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2026 OpenFOAM Foundation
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

#include "frictionalStressModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace kineticTheoryModels
{
defineTypeNameAndDebug(frictionalStressModel, 0);

defineRunTimeSelectionTable(frictionalStressModel, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::kineticTheoryModels::frictionalStressModel::frictionalStressModel(
    const dictionary& coeffDict)
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::kineticTheoryModels::frictionalStressModel::~frictionalStressModel() {}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::kineticTheoryModels::frictionalStressModel::read(
    const dictionary& dict)
{
    const dictionary& coeffDict = dict.optionalTypeDict(type());
    return readCoeffs(coeffDict);
}


Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModel::frictionalPressure(
    const phaseModel& phase,
    const phaseModel& continuousPhase,
    const dimensionedScalar& alphaMinFriction,
    const volScalarField& packing) const
{
    const volScalarField solids(1 - continuousPhase);
    return (phase / max(solids, scalar(SMALL)))
         * totalPressure(solids, alphaMinFriction, packing);
}


Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModel::frictionalPressurePrime(
    const phaseModel& phase,
    const phaseModel& continuousPhase,
    const dimensionedScalar& alphaMinFriction,
    const volScalarField& packing) const
{
    const volScalarField solids(1 - continuousPhase);
    const volScalarField denominator(max(solids, scalar(SMALL)));
    const volScalarField fraction(phase / denominator);

    return (1 - fraction * pos(solids - scalar(SMALL)))
             * totalPressure(solids, alphaMinFriction, packing) / denominator
         + fraction * totalPressureSlope(solids, alphaMinFriction, packing);
}


// ************************************************************************* //
