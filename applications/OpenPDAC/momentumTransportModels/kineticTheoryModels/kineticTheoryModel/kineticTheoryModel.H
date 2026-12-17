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

Class
    Foam::RASModels::kineticTheoryModel

Description
    Kinetic theory particle phase RAS model

    Reference:
    \verbatim
        van Wachem, B. G. M. (2000).
        Derivation, implementation, and validation of computer simulation models
        for gas-solid fluidised beds.
        PhD Thesis, TU Delft.
    \endverbatim

    There are no default model coefficients.

SourceFiles
    kineticTheoryModel.C

\*---------------------------------------------------------------------------*/

#ifndef kineticTheoryModel_H
#define kineticTheoryModel_H

#include "RASModel.H"
#include "eddyViscosity.H"
#include "phaseCompressibleMomentumTransportModel.H"
#include "phaseModel.H"
#include "dragModel.H"
#include "kineticTheoryViscosityModel.H"
#include "conductivityModel.H"
#include "radialModel.H"
#include "granularPressureModel.H"
#include "frictionalStressModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

/*---------------------------------------------------------------------------*\
                     Class kineticTheoryModel Declaration
\*---------------------------------------------------------------------------*/

class kineticTheoryModel
: public eddyViscosity<RASModel<phaseCompressible::momentumTransportModel>>,
    public phasePressureGradientModel,
    public phasePressureStabilizationModel
{
    // Private Data

    const phaseModel& phase_;

    //- Name of the continuous phase
    word continuousPhaseName_;

    // Sub-models

    //- Run-time selected viscosity model
    autoPtr<kineticTheoryModels::viscosityModel> viscosityModel_;

    //- Run-time selected conductivity model
    autoPtr<kineticTheoryModels::conductivityModel> conductivityModel_;

    //- Run-time selected granular pressure model
    autoPtr<kineticTheoryModels::granularPressureModel> granularPressureModel_;

    //- Run-time selected frictional stress model
    autoPtr<kineticTheoryModels::frictionalStressModel> frictionalStressModel_;

    //  switch for frictional regime in granular temperature equation
    Switch frictInTheta_;

    //  switch for modified formulation
    //- Use multiparticle formulation
    Switch multiParticles_;


    // Kinetic Theory Model coefficients

    //- Use equilibrium approximation: generation == dissipation
    Switch equilibrium_;

    //- Coefficient of restitution
    dimensionedScalar e_;

    //- Residual phase fraction
    dimensionedScalar residualAlpha_;

    //- Maximum turbulent viscosity
    dimensionedScalar maxNut_;

    //- Residual phase fraction
    dimensionedScalar residualTheta_;

    // Kinetic Theory Model Fields

    //- The granular energy/temperature
    volScalarField Theta_;

    //- The granular bulk viscosity
    volScalarField lambda_;

    //- The granular radial distribution
    volScalarField gs0_;

    //- The total granular radial distribution
    volScalarField sumAlphaGs0_;

    //- The granular "thermal" conductivity
    volScalarField kappa_;

    //- The frictional viscosity
    volScalarField nuFric_;
    volScalarField wallPf_;

    //- The total solid viscosity
    volScalarField nus_;

    //- The total solid viscosity
    volScalarField pfCoeff_;


    // Private Member Functions

    void faceFriction
    (
        const volVectorField& U,
        surfaceScalarField& mu,
        surfaceVectorField& correction
    ) const;

    void correctNut() {}

    //- Return the continuous phase model
    //  which for two-phases is the "other" phase
    //  and for more than two phases must be specified
    const phaseModel& continuousPhase() const;

    //- Return the phase-pressure'
    // (derivative of phase-pressure w.r.t. phase-fraction)
    tmp<volScalarField> pPrime() const;

    //- Kinetic-collisional pressure coefficient for the current phase
    tmp<volScalarField> granularPressurePrime
    (
        const phaseModel& continuousPhase,
        const volScalarField& alphasMax
    ) const;


    PtrList<volScalarField> updateContacts(const volScalarField& packing);

public:
    void initialiseBulkViscosity(const bool resume);

    //- Runtime type information
    TypeName("kineticTheory");


    // Constructors

    //- Construct from components
    kineticTheoryModel(const volScalarField& alpha,
                       const volScalarField& rho,
                       const volVectorField& U,
                       const surfaceScalarField& alphaRhoPhi,
                       const surfaceScalarField& phi,
                       const viscosity& viscosity,
                       const word& type = typeName);

    //- Disallow default bitwise copy construction
    kineticTheoryModel(const kineticTheoryModel&) = delete;

    //- Return the radial distribution function at contact
    const volScalarField& gs0() const { return gs0_; }

    //- Return the multi-solid crowding term Sigma_s = sum_j(alpha_j*g0_sj)
    const volScalarField& sumAlphaGs0() const { return sumAlphaGs0_; }

    //- Return the continuous phase associated with this kinetic-theory model
    const phaseModel& continuousPhaseModel() const { return continuousPhase(); }

    //- Destructor
    virtual ~kineticTheoryModel();


    // Member Functions

    //- Re-read model coefficients if they have changed
    virtual bool read();

    //- Return the effective viscosity
    virtual tmp<volScalarField> nuEff() const { return this->nut(); }

    //- Return the effective viscosity on patch
    virtual tmp<scalarField> nuEff(const label patchi) const
    {
        return this->nut(patchi);
    }

    //- Return the turbulence kinetic energy
    virtual tmp<volScalarField> k() const;

    //- Return the turbulence kinetic energy dissipation rate
    virtual tmp<volScalarField> epsilon() const;

    //- Return the turbulence specific dissipation rate
    virtual tmp<volScalarField> omega() const;

    //- Return the stress tensor [m^2/s^2]
    virtual tmp<volSymmTensorField> R() const;

    //- Return the face-phase-pressure'
    // (derivative of phase-pressure w.r.t. phase-fraction)
    virtual tmp<surfaceScalarField> pPrimef() const;

    tmp<volScalarField> kineticPressureCoefficient
    (
        const volScalarField& packing
    ) const override;

    const kineticTheoryModels::frictionalStressModel&
        frictionalStress() const override
    {
        return frictionalStressModel_();
    }

    //- Face-normal gradient including the full partitioned frictional pressure
    virtual tmp<surfaceScalarField> phasePressureGradient() const override;

    //- Return the effective stress
    virtual tmp<surfaceVectorField> devTau() const;

    //- Return the source term for the momentum equation
    virtual tmp<fvVectorMatrix> divDevTau(volVectorField& U) const;

    //- Solve the kinetic theory equations and correct the viscosity
    virtual void correct();


    // Member Operators

    //- Disallow default bitwise assignment
    void operator=(const kineticTheoryModel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
