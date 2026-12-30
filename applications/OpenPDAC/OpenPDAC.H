/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2022-2026 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenPDAC.
    This file was derived from the multiphaseEuler solver in OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
    Public License for more details.

    You should have received a copy of the GNU General Public License along
    with this program. If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::solvers::OpenPDAC

Description
    Solver module for a system of any number of compressible fluid phases with a
    common pressure, but otherwise separate properties. The type of phase model
    is run time selectable and can optionally represent multiple species and
    in-phase reactions. The phase system is also run time selectable and can
    optionally represent different types of momentum, heat and mass transfer.

    Uses the flexible PIMPLE (PISO-SIMPLE) solution for time-resolved and
    pseudo-transient and steady simulations.

    Optional fvModels and fvConstraints are provided to enhance the simulation
    in many ways including adding various sources, Lagrangian
    particles, surface film etc. and constraining or limiting the solution.

SourceFiles
    OpenPDAC.C

See also
    Foam::solvers::compressibleVoF
    Foam::solvers::basicFluidSolver
    Foam::solvers::incompressibleFluid

\*---------------------------------------------------------------------------*/

#ifndef OpenPDAC_H
#define OpenPDAC_H

#include "basicFluidSolver.H"
#include "momentumTransferSystem.H"
#include "heatTransferSystem.H"
#include "phaseCompressibleMomentumTransportModel.H"
#include "buoyancy.H"
#include "pressureReference.H"
#include "parcelCloudList.H"
#include "parcelClouds.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class OpenPDAC Declaration
\*---------------------------------------------------------------------------*/

class OpenPDAC : public basicFluidSolver
{

protected:
    // Controls

    //- Momentum equation predictor switch
    //  Defaults to false
    Switch predictMomentum;

    //- Cell/face momentum equation switch
    //  Defaults to false, i.e. uses the cell momentum equation
    Switch faceMomentum;

    //- Cell/face drag correction for cell momentum corrector
    //  Defaults to false
    Switch dragCorrection;

    //- Number of energy correctors
    //  Used to improve stability of phase-change simulations
    //  Defaults to 1
    int nEnergyCorrectors;

    phaseSystem::alphaControl alphaControls;

    //- Optional LTS reciprocal time-step field
    tmp<volScalarField> trDeltaT;

    //- Optional LTS reciprocal face time-step field
    tmp<surfaceScalarField> trDeltaTf;

    //- set dispersed phase temperature as continuum when alpha<residual
    //  Defaults to false
    Switch correctTdispersed;

    dictionary energyControlDict;

    //- Time-step correction based on the accepted pressure field
    //  Defaults to false
    Switch lowPressureTimestepCorrection;

    //- Timestep control based on temperature oscillations
    //  Defaults to false
    Switch tempOscillationControl_;
    scalar maxTempOscillation_;
    scalar tempOscillationFactor_;

    scalar innerResidual;

    scalar nonOrthogonalResidual;

    // A zero threshold disables the corresponding stagnation check.
    scalar pressureRatioLimit_ = 0, massRatioLimit_ = 0;
    scalar pressureAbsTol_ = 0, pressureRelTol_ = 0;
    scalar currentPressureError_ = 0, firstPressureError_ = 0;
    scalar prevPimpleInitialResidual_ = 0;
    label pressureStreak_ = 0, massStreak_ = 0;
    bool forceFinalPimpleIter_ = false;
    bool skipCurrentOuter_ = false;
    label skippedOuter_ = 0;

    void checkStagnation(const scalar previousMass, const bool massPassed);
    label pimpleIter;
    autoPtr<volScalarField> massBalance_;
    scalar massAbsTol_ = 0, massRelTol_ = 0, firstMassError_ = 0;
    void configureOuterControls();
    bool reportMassBalance(bool verify = false);
    void finishOuterCorrections();
    bool checkingFinal_ = false;
    bool finalMassChecked_ = false;
    scalar lastOuterMassError_ = 0;
    label minOuterCorrectors_ = 1;

    //- Temperature oscillation tracking
    List<scalar> minTempMin_;
    List<scalar> maxTempMin_;
    List<scalar> sumTempMin_;
    List<label> pimpleTempIterCount_;

    label nMaxEnergyCorrectors;

    //- Switch to enable/disable Aitken's relaxation
    Switch useAitkenRelaxation_;

    //- Flag to indicate mesh is changing in the current time-step
    bool isMeshChanging_ = false;

    //- Upper bound on the step ratio after a topology change
    scalar meshRefinementDeltaTFactor_;

    //- Buoyancy force
    solvers::buoyancy buoyancy;


    // Phase properties

    phaseSystem fluid_;

    phaseSystem::phaseModelList& phases_;

    phaseSystem::phaseModelPartialList& movingPhases_;

    surfaceScalarField& phi_;

    momentumTransferSystem momentumTransferSystem_;

    heatTransferSystem heatTransferSystem_;

    // Thermophysical properties

    volScalarField& p_;

    //- Reference to the buoyant pressure for buoyant cases
    //  otherwise to the pressure
    volScalarField& p_rgh_;

    // mixture density
    volScalarField rho;

    // index of continuous phase
    label carrierIdx;

    // carrier phase viscosity
    // volScalarField muC;

    // mixture viscosity
    volScalarField muMix;

    // mixture velocity
    volVectorField U;

    parcelClouds& clouds;

    //- Pressure ratio of the initial or last accepted state
    scalar p_ratio = 1;

    // Pressure reference

    //- Pressure reference
    Foam::pressureReference pressureReference;


    // Optional models

    const MRFZones& MRF;


    // Cached temporary fields

    //- Temporary phase momentum matrices
    //  shared between the momentum predictor and pressure corrector
    PtrList<fvVectorMatrix> UEqns;

    //- Temporary storage for the reciprocal momentum equation diagonal
    //  Used by the phase-fraction predictor and pressure corrector
    PtrList<volScalarField> rAs;

    //- Stored divU from the previous mesh so that it can be
    //  mapped and used in correctPhi to ensure the corrected phi
    //  has the same divergence
    autoPtr<volScalarField> divU;

    //- Mass transfer rates per phase
    PtrList<volScalarField::Internal> dmdts_;


    // Convergence flag of energy equation
    bool convergenceFlag;

    //- Read controls
    virtual bool read();


private:
    // Private Member Functions

    //- Correct the cached Courant numbers
    void correctCoNum();

    //- Store the pressure correction for the next Courant calculation
    void updatePressureRatio();

    //- Composition predictor
    //  called in prePredictor() after phase-fraction prediction
    void compositionPredictor();

    //- Energy and temperature predictor
    void energyPredictor();

    //- Cell-based momentum equation predictor
    void cellMomentumPredictor();

    //- Face-based momentum equation predictor
    void faceMomentumPredictor();

    //- Remove the discrete hydrostatic reference force on fixed meshes
    void balanceHydrostaticFlux(surfaceScalarField& ghSnGradRho);

    //- Match fixed-flux pressure gradients to the current phase fluxes
    void setPressureFluxGradient
    (
        const PtrList<surfaceScalarField>& alphafs,
        const surfaceScalarField& phiHbyA,
        const surfaceScalarField& rAf
    );

    //- Cell-based pressure equation predictor
    void cellPressureCorrector();

    //- Face-based pressure equation predictor
    void facePressureCorrector();

    //- Return the list of pressure equation compressibility contributions
    PtrList<fvScalarMatrix>
    compressibilityEqns(const PtrList<volScalarField::Internal>& dmdts) const;

    //- Check a scalar field for non-finite values using global min/max
    void checkFiniteField(const volScalarField& fld, const word& where) const;

    //- Check a residual value
    void checkFiniteScalar(const scalar x,
                           const word& name,
                           const word& where) const;

public:
    // Public Data

    //- Reference to the multiphase fluid
    const phaseSystem& fluid;

    //- Reference to the phases
    const phaseSystem::phaseModelList& phases;

    //- Reference to the moving phases
    const phaseSystem::phaseModelPartialList& movingPhases;

    //- Reference to the momentum transfer system
    const momentumTransferSystem& momentumTransfer;

    //- Reference to the heat transfer system
    const heatTransferSystem& heatTransfer;

    //- Reference to the pressure field
    const volScalarField& p;

    //- Reference to the buoyant pressure for buoyant cases
    //  otherwise to the pressure
    const volScalarField& p_rgh;

    //- Reference to the mass-flux field
    const surfaceScalarField& phi;


    //- Runtime type information
    TypeName("OpenPDAC");


    // Constructors

    //- Construct from region mesh
    OpenPDAC(fvMesh& mesh);

    //- Disallow default bitwise copy construction
    OpenPDAC(const OpenPDAC&) = delete;


    //- Destructor
    virtual ~OpenPDAC();


    // Member Functions

    //- Combine the solver time-step limit with the topology-change limit
    virtual scalar maxDeltaT() const;

    //- Called at the start of the time-step, before the PIMPLE loop
    virtual void preSolve();

    //- Called at the start of the PIMPLE loop to move the mesh
    virtual void moveMesh();

    //- Corrections that follow mesh motion
    virtual void motionCorrector();

    //- Called at the start of the PIMPLE loop
    virtual void prePredictor();

    //- Predict the momentum transport
    virtual void momentumTransportPredictor();

    //- Predict thermophysical transport
    virtual void thermophysicalTransportPredictor();

    //- Construct and optionally solve the momentum equation
    virtual void momentumPredictor();

    //- Construct and solve the energy equation,
    //  convert to temperature
    //  and update thermophysical and transport properties
    virtual void thermophysicalPredictor();

    //- Construct and solve the pressure equation in the PISO loop
    virtual void pressureCorrector();

    //- Correct the momentum transport
    virtual void momentumTransportCorrector();

    //- Correct the thermophysical transport
    virtual void thermophysicalTransportCorrector();

    //- Called after the PIMPLE loop at the end of the time-step
    virtual void postSolve();


    // Member Operators

    //- Disallow default bitwise assignment
    void operator=(const OpenPDAC&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
