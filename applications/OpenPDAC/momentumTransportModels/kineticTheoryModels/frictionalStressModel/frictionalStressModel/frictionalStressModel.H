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
    Foam::kineticTheoryModels::frictionalStressModel

SourceFiles
    frictionalStressModel.C

\*---------------------------------------------------------------------------*/

#ifndef frictionalStressModel_H
#define frictionalStressModel_H

#include "dictionary.H"
#include "volFields.H"
#include "dimensionedTypes.H"
#include "runTimeSelectionTables.H"
#include "phaseModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace kineticTheoryModels
{

/*---------------------------------------------------------------------------*\
                    Class frictionalStressModel Declaration
\*---------------------------------------------------------------------------*/

class frictionalStressModel
{
    // Private Member Functions

    //- Read the coefficients from coeffDict
    virtual bool readCoeffs(const dictionary& coeffDict) { return true; }


public:
    //- Runtime type information
    TypeName("frictionalStressModel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable(autoPtr,
                                 frictionalStressModel,
                                 dictionary,
                                 (const dictionary& dict),
                                 (dict));


    // Constructors

    //- Construct from the coefficients dictionary
    frictionalStressModel(const dictionary& coeffDict);

    //- Disallow default bitwise copy construction
    frictionalStressModel(const frictionalStressModel&) = delete;


    // Selectors

    static autoPtr<frictionalStressModel> New(const dictionary& dict);


    //- Destructor
    virtual ~frictionalStressModel();


    // Member Functions

    //- Read the coefficients from the optional model sub-dictionary
    //  of the given dictionary
    bool read(const dictionary& dict);

    //- Coefficients of the total pressure law (excluding shared mixture
    // fields).
    virtual scalarList pressureLawCoeffs() const { return {}; }

    virtual tmp<volScalarField>
    totalPressure(const volScalarField& solids,
                  const dimensionedScalar& alphaMinFriction,
                  const volScalarField& packing) const = 0;

    virtual tmp<volScalarField>
    totalPressureSlope(const volScalarField& solids,
                       const dimensionedScalar& alphaMinFriction,
                       const volScalarField& packing) const = 0;

    tmp<volScalarField>
    frictionalPressure(const phaseModel& phase,
                       const phaseModel& continuousPhase,
                       const dimensionedScalar& alphaMinFriction,
                       const volScalarField& alphasMax) const;

    tmp<volScalarField>
    frictionalPressurePrime(const phaseModel& phase,
                            const phaseModel& continuousPhase,
                            const dimensionedScalar& alphaMinFriction,
                            const volScalarField& alphasMax) const;

    virtual tmp<volScalarField> nu(const phaseModel& phase,
                                   const phaseModel& continuousPhase,
                                   const dimensionedScalar& alphaMinFriction,
                                   const volScalarField& alphasMax,
                                   const volScalarField& pf,
                                   const volScalarField& rho,
                                   const volSymmTensorField& D,
                                   const volScalarField& nuLimit) const = 0;


    // Member Operators

    //- Disallow default bitwise assignment
    void operator=(const frictionalStressModel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace kineticTheoryModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
