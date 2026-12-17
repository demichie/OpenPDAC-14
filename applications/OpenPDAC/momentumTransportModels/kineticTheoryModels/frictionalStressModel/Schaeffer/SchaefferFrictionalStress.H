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

Class
    Foam::kineticTheoryModels::frictionalStressModels::Schaeffer

Description

SourceFiles
    SchaefferFrictionalStress.C

\*---------------------------------------------------------------------------*/

#ifndef SchaefferFrictionalStress_H
#define SchaefferFrictionalStress_H

#include "frictionalStressModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace kineticTheoryModels
{
namespace frictionalStressModels
{

/*---------------------------------------------------------------------------*\
                          Class Schaeffer Declaration
\*---------------------------------------------------------------------------*/

class Schaeffer : public frictionalStressModel
{
    // Private Data

    //- Angle of internal friction
    dimensionedScalar phi_;
    dimensionedScalar gammaDot0_;


    // Private Member Functions

    //- Read the coefficients from coeffDict
    virtual bool readCoeffs(const dictionary& coeffDict);


public:
    //- Runtime type information
    TypeName("Schaeffer");


    // Constructors

    //- Construct from the coefficients dictionary
    Schaeffer(const dictionary& coeffDict);


    //- Destructor
    virtual ~Schaeffer();


    // Member Functions

    tmp<volScalarField>
    totalPressure(const volScalarField& solids,
                  const dimensionedScalar& alphaMinFriction,
                  const volScalarField& packing) const override;

    tmp<volScalarField>
    totalPressureSlope(const volScalarField& solids,
                       const dimensionedScalar& alphaMinFriction,
                       const volScalarField& packing) const override;

    virtual tmp<volScalarField> nu(const phaseModel& phase,
                                   const phaseModel& continuousPhase,
                                   const dimensionedScalar& alphaMinFriction,
                                   const volScalarField& alphasMax,
                                   const volScalarField& pf,
                                   const volScalarField& rho,
                                   const volSymmTensorField& D,
                                   const volScalarField& nuLimit) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace frictionalStressModels
} // End namespace kineticTheoryModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
