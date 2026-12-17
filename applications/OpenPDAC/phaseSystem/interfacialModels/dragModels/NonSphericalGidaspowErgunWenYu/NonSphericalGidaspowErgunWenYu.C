/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2025 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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

#include "NonSphericalGidaspowErgunWenYu.H"
#include "NonSphericalErgun.H"
#include "NonSphericalWenYu.H"
#include "addToRunTimeSelectionTable.H"
#include "../HuilinGidaspow.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace dragModels
{
defineTypeNameAndDebug(NonSphericalGidaspowErgunWenYu, 0);
addToRunTimeSelectionTable(dragModel,
                           NonSphericalGidaspowErgunWenYu,
                           dictionary);
// Compatibility spelling for cases prepared with the research plugin.
addNamedToRunTimeSelectionTable(dragModel,
                                NonSphericalGidaspowErgunWenYu,
                                dictionary,
                                NonSphericalGidaspowErgunWenYuBlend);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::dragModels::NonSphericalGidaspowErgunWenYu::
    NonSphericalGidaspowErgunWenYu(const dictionary& dict,
                                   const phaseInterface& interface,
                                   const bool registerObject)
: dispersedDragModel(dict, interface, registerObject),
  sphericity_("sphericity", dimless, dict),
  NonSphericalErgun_(dict, interface, false),
  NonSphericalWenYu_(dict, interface, false)
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dragModels::NonSphericalGidaspowErgunWenYu::
    ~NonSphericalGidaspowErgunWenYu()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::dragModels::NonSphericalGidaspowErgunWenYu::CdRe() const
{
    const volScalarField w(wenYuWeight(interface_.continuous()));
    return (scalar(1) - w) * NonSphericalErgun_.CdRe()
         + w * NonSphericalWenYu_.CdRe();
}


// ************************************************************************* //
