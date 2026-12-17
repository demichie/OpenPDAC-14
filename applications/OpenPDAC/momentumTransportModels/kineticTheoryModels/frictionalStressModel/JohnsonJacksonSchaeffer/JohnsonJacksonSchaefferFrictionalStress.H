/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2016-2026 OpenFOAM Foundation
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
    Foam::kineticTheoryModels::frictionalStressModels::JohnsonJacksonSchaeffer

Description

SourceFiles
    JohnsonJacksonSchaefferFrictionalStress.C

\*---------------------------------------------------------------------------*/

#ifndef JohnsonJacksonSchaefferFrictionalStress_H
#define JohnsonJacksonSchaefferFrictionalStress_H

#include "frictionalStressModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace kineticTheoryModels
{
namespace frictionalStressModels
{

/*---------------------------------------------------------------------------*\
                   Class JohnsonJacksonSchaeffer Declaration
\*---------------------------------------------------------------------------*/

class JohnsonJacksonSchaeffer : public frictionalStressModel
{
    // Private Data

    //- Material constant for frictional normal stress
    dimensionedScalar Fr_;

    //- Material constant for frictional normal stress
    dimensionedScalar eta_;

    //- Material constant for frictional normal stress
    dimensionedScalar p_;

    //- Angle of internal friction
    dimensionedScalar phi_;
    dimensionedScalar gammaDot0_;

    //- Lower limit for (alphaMax - alpha1)
    dimensionedScalar alphaDeltaMin_;


    // Private Member Functions

    //- Read the coefficients from coeffDict
    virtual bool readCoeffs(const dictionary& coeffDict);


public:
    const dimensionedScalar& gammaDot0() const { return gammaDot0_; }
    scalar frictionAngle() const { return phi_.value(); }
    //- Runtime type information
    TypeName("JohnsonJacksonSchaeffer");


    // Constructors

    //- Construct from the coefficients dictionary
    JohnsonJacksonSchaeffer(const dictionary& coeffDict);


    //- Destructor
    virtual ~JohnsonJacksonSchaeffer();


    // Member Functions

    scalarList pressureLawCoeffs() const override
    {
        return {Fr_.value(), eta_.value(), p_.value(), alphaDeltaMin_.value()};
    }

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
