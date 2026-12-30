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

\*---------------------------------------------------------------------------*/

#include "OpenPDACLog.H"
#include "OpenPDAC.H"
#include "kineticTheoryModel.H"
#include "localEulerDdtScheme.H"
#include "surfaceFields.H"
#include "fvcDiv.H"
#include "fvcSurfaceIntegrate.H"
#include "fvcMeshPhi.H"
#include "addToRunTimeSelectionTable.H"
#include "myHydrostaticInitialisation.H"
#include "atmosphericInitialisation.H"
// #include "polyTopoChangeMap.H"
// #include "polyMeshMap.H"
// #include "collidingCloud.H"
#include "IOobjectList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
defineTypeNameAndDebug(OpenPDAC, 0);
addToRunTimeSelectionTable(solver, OpenPDAC, fvMesh);
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::solvers::OpenPDAC::read()
{
    basicFluidSolver::read();

    predictMomentum =
        pimple.dict().lookupOrDefault<bool>("momentumPredictor", false);

    faceMomentum = pimple.dict().lookupOrDefault<Switch>("faceMomentum", false);

    dragCorrection =
        pimple.dict().lookupOrDefault<Switch>("dragCorrection", false);

    nEnergyCorrectors =
        pimple.dict().lookupOrDefault<int>("nEnergyCorrectors", 1);

    const dictionary& settings = mesh.time().controlDict();
    meshRefinementDeltaTFactor_ =
        settings.lookupOrDefault<scalar>("meshRefinementDeltaTFactor", 0.5);
    if (!std::isfinite(meshRefinementDeltaTFactor_)
        || meshRefinementDeltaTFactor_ <= 0 || meshRefinementDeltaTFactor_ > 1)
    {
        FatalIOErrorInFunction(settings)
            << "meshRefinementDeltaTFactor must be in (0, 1]"
            << exit(FatalIOError);
    }

    const label level = openPDACLogLevel(mesh.time());
    if (level < 0 || level > 2)
    {
        FatalIOErrorInFunction(settings)
            << "openPDACLogLevel must be 0, 1 or 2" << exit(FatalIOError);
    }
    if (settings.lookupOrDefault<scalar>("jjWallMu", 0) < 0)
    {
        FatalIOErrorInFunction(settings)
            << "jjWallMu must be non-negative" << exit(FatalIOError);
    }

    alphaControls.read(mesh.solution().solverDict("alpha"));

    lowPressureTimestepCorrection = pimple.dict().lookupOrDefault<Switch>(
        "lowPressureTimestepCorrection", false);

    tempOscillationControl_ = pimple.dict().lookupOrDefault<Switch>(
        "temperatureOscillationControl", false);

    if (tempOscillationControl_)
    {
        maxTempOscillation_ =
            pimple.dict().lookupOrDefault<scalar>("maxTempOscillation", 0.1);
    }

    correctTdispersed =
        pimple.dict().lookupOrDefault<Switch>("correctTdispersed", false);

    nonOrthogonalResidual =
        pimple.dict().lookupOrDefault<scalar>("nonOrthogonalResidual", 0.0);

    innerResidual = pimple.dict().lookupOrDefault<scalar>("innerResidual", 0.0);

    nMaxEnergyCorrectors =
        pimple.dict().lookupOrDefault<label>("nMaxEnergyCorrectors", 20);

    useAitkenRelaxation_ =
        pimple.dict().lookupOrDefault<Switch>("useAitkenRelaxation", false);

    if (pimple.dict().found("energyControl"))
    {
        energyControlDict = pimple.dict().subDict("energyControl");
    }


    return true;
}


void Foam::solvers::OpenPDAC::updatePressureRatio()
{
    if (!lowPressureTimestepCorrection) return;

    const scalar minP = min(p_).value();
    const scalar meanP = p_.weightedAverage(mesh_.V()).value();
    p_ratio = meanP > 0 ? min(scalar(1), max(scalar(0.01), minP / meanP))
                        : scalar(0.01);
    if (openPDACLogLevel(mesh.time()) >= 2)
    {
        Info << "p_ratio = " << p_ratio << endl;
    }
}


void Foam::solvers::OpenPDAC::correctCoNum()
{
    scalarField sumPhi(fvc::surfaceSum(mag(phi))().primitiveField());

    forAll(movingPhases, movingPhasei)
    {

        const phaseModel& phase = movingPhases[movingPhasei];

        const volScalarField& alpha = phase;

        const surfaceScalarField alphaf(
            fvc::interpolate(max(alpha, scalar(0))));

        const dimensionedScalar alphaRes(
            max(phase.residualAlpha(), dimensionedScalar(dimless, small)));
        const surfaceScalarField wf(min(scalar(1), alphaf / alphaRes));

        sumPhi = max(sumPhi,
                     fvc::surfaceSum(mag(wf * phase.phi()))().primitiveField());

        /*
        sumPhi = max(sumPhi,
                    fvc::surfaceSum(mag(movingPhases[movingPhasei].phi()))()
                    .primitiveField());
        */
    }

    scalar appliedCorrectionFactor = 1.0;

    if (lowPressureTimestepCorrection)
    {
        appliedCorrectionFactor *= p_ratio;
        sumPhi /= sqrt(p_ratio);
    }

    if (tempOscillationControl_ && tempOscillationFactor_ < 1.0)
    {
        Info << "tempOscillationFactor = " << tempOscillationFactor_ << endl;
        appliedCorrectionFactor *= tempOscillationFactor_;
        sumPhi /= sqrt(tempOscillationFactor_);
    }

    CoNum_ =
        0.5 * gMax(sumPhi / mesh.V().primitiveField()) * runTime.deltaTValue();

    const scalar meanCoNum = 0.5
                           * (gSum(sumPhi) / gSum(mesh.V().primitiveField()))
                           * runTime.deltaTValue();

    const bool modifiedTimestep = appliedCorrectionFactor < 1.0;

    if (modifiedTimestep)
    {
        const scalar sqrtAppliedCorrectionFactor =
            sqrt(appliedCorrectionFactor);

        Info << "Courant Number mean: "
             << meanCoNum * sqrtAppliedCorrectionFactor
             << " max: " << CoNum_ * sqrtAppliedCorrectionFactor << endl;

        Info << "Modified Courant Number mean: " << meanCoNum
             << " max: " << CoNum_ << endl;
    }
    else
    {
        Info << "Courant Number mean: " << meanCoNum << " max: " << CoNum_
             << endl;
    }

    if (openPDACLogLevel(mesh.time()) >= 2)
    {
        const word& continuousPhaseName = fluid.continuousPhaseName();
        const tmp<volVectorField> tUc(phases[continuousPhaseName].U());
        const volVectorField& Uc = tUc();

        forAll(movingPhases, movingPhasei)
        {
            const phaseModel& phase = movingPhases[movingPhasei];
            const scalar maxMagU = max(mag(phase.U())).value();

            Info << phase.name() << " velocity: maxMagU = " << maxMagU << endl;

            if (phase.name() != continuousPhaseName)
            {
                const scalar maxMagUr = max(mag(phase.U() - Uc)).value();

                Info << phase.name()
                     << " relativeVelocity: maxMagUr = " << maxMagUr << endl;
            }
        }
    }
}

void Foam::solvers::OpenPDAC::checkFiniteScalar(const scalar x,
                                                const word& name,
                                                const word& where) const
{
    if (!std::isfinite(x))
    {
        FatalErrorInFunction
            << "Non-finite scalar detected: " << name << " = " << x << " at "
            << where << ", time = " << mesh().time().name()
            << ", PIMPLE iter = " << pimpleIter << exit(FatalError);
    }
}


void Foam::solvers::OpenPDAC::checkFiniteField(const volScalarField& fld,
                                               const word& where) const
{
    const scalar fMin = min(fld).value();
    const scalar fMax = max(fld).value();

    if (!std::isfinite(fMin) || !std::isfinite(fMax))
    {
        FatalErrorInFunction
            << "Non-finite field detected: " << fld.name() << " at " << where
            << ", min = " << fMin << ", max = " << fMax
            << ", time = " << mesh().time().name()
            << ", PIMPLE iter = " << pimpleIter << exit(FatalError);
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::OpenPDAC::OpenPDAC(fvMesh& mesh)
: basicFluidSolver(mesh),

  predictMomentum(
      pimple.dict().lookupOrDefault<Switch>("momentumPredictor", false)),

  faceMomentum(pimple.dict().lookupOrDefault<Switch>("faceMomentum", false)),

  dragCorrection(
      pimple.dict().lookupOrDefault<Switch>("dragCorrection", false)),

  nEnergyCorrectors(pimple.dict().lookupOrDefault<int>("nEnergyCorrectors", 1)),

  trDeltaT(LTS ? new volScalarField(
                     IOobject(fv::localEulerDdt::rDeltaTName,
                              runTime.name(),
                              mesh,
                              IOobject::READ_IF_PRESENT,
                              IOobject::AUTO_WRITE),
                     mesh,
                     dimensionedScalar(dimless / dimTime, 1),
                     extrapolatedCalculatedFvPatchScalarField::typeName)
               : nullptr),

  lowPressureTimestepCorrection(pimple.dict().lookupOrDefault<Switch>(
      "lowPressureTimestepCorrection", false)),

  tempOscillationControl_(false),

  maxTempOscillation_(0.1),

  tempOscillationFactor_(1.0),

  buoyancy(mesh),

  fluid_(mesh),

  phases_(fluid_.phases()),

  movingPhases_(fluid_.movingPhases()),

  phi_(fluid_.phi()),

  momentumTransferSystem_(fluid_),

  heatTransferSystem_(fluid_),

  p_(movingPhases_[0].fluidThermo().p()),

  p_rgh_(buoyancy.p_rgh),

  rho(IOobject(
          "rho", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
      fluid_.rho()),

  carrierIdx(0),

  muMix(IOobject("muMix",
                 runTime.name(),
                 mesh,
                 IOobject::NO_READ,
                 IOobject::AUTO_WRITE),
        mesh),

  U(IOobject(
        "U", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh),

  // Initialize cloud
  clouds(parcelClouds::New(mesh, rho, U, muMix, buoyancy.g)),

  pressureReference(p_, p_rgh_, pimple.dict(), fluid_.incompressible()),

  MRF(fluid_.MRF()),

  dmdts_(fluid_.phases().size()),

  fluid(fluid_), phases(phases_), movingPhases(movingPhases_),
  momentumTransfer(momentumTransferSystem_), heatTransfer(heatTransferSystem_),
  p(p_), p_rgh(p_rgh_), phi(phi_)
{
    // Read the controls
    read();

    if (tempOscillationControl_)
    {
        const label nThermal = fluid_.thermalPhases().size();
        if (nThermal > 0)
        {
            minTempMin_.setSize(nThermal);
            maxTempMin_.setSize(nThermal);
            sumTempMin_.setSize(nThermal);
            pimpleTempIterCount_.setSize(nThermal);
        }
        else
        {
            Info << "temperatureOscillationControl is active, but no thermal "
                 << "phases were found." << endl;
            tempOscillationControl_ = false;
        }
    }

    mesh.schemes().setFluxRequired(p_rgh.name());

    // create ph_rgh (p_rgh for hydrostatic pressure)
    volScalarField& ph_rgh = regIOobject::store(new volScalarField(
        IOobject("ph_rgh", "0", mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh));

    const dictionary& controls = pimple.dict();
    const bool configured = controls.found("atmosphericInitialisation");
    const bool legacyWind = controls.found("windInitialisation");
    if (configured && legacyWind)
        FatalErrorInFunction << "Choose one atmospheric initialisation block" << exit(FatalError);
    const bool atmosphereStart = !mesh.time().restart()
        && (configured || legacyWind)
        && controls.lookupOrDefault<bool>("hydrostaticInitialisation", false);
    if (!mesh.time().restart() && legacyWind && !atmosphereStart)
        FatalErrorInFunction << "Wind requires hydrostatic initialisation" << exit(FatalError);

    // Initialization of hydrostatic pressure profile
    hydrostaticInitialisation(p_rgh_,
                              ph_rgh,
                              p_,
                              buoyancy.g,
                              buoyancy.hRef,
                              buoyancy.gh,
                              buoyancy.ghf,
                              fluid_,
                              controls);

    if (atmosphereStart)
    {
        const dictionary& settings = controls.subDict
        (
            configured ? "atmosphericInitialisation" : "windInitialisation"
        );
        const word mode = configured ? settings.lookup<word>("type") : word("wind");
        initialiseAtmosphere
        (
            fluid_, p_, p_rgh_, buoyancy.gh, buoyancy.ghf, buoyancy.g,
            settings, mode
        );
    }
    else
    {
        fluid_.correctThermo();
    }

    // Pressure correction advances rho including its boundary values.
    // Older checkpoints have no phase density and retain the thermo fallback.
    forAll(movingPhases_, i)
    {
        phaseModel& phase = movingPhases_[i];
        if (phase.incompressible()) continue;
        typeIOobject<volScalarField> io(
            IOobject::groupName("restartRho", phase.name()),
            mesh.time().name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            false);
        if (io.headerOk())
        {
            if (atmosphereStart)
                FatalErrorInFunction << "Atmospheric initialisation requires a fresh case without restartRho" << exit(FatalError);
            const volScalarField saved(io, mesh);
            phase.rho() == saved;
            Info << "Restored " << io.name() << endl;
        }
    }
    rho = fluid_.rho();

    Info << "hRef " << buoyancy.hRef.value() << endl;

    Info << "min p " << min(p_).value() << " max p " << max(p_).value() << endl;

    Info << "min p_rgh " << min(p_rgh).value() << " max p_rgh "
         << max(p_rgh).value() << endl;
    Info << "min rho " << min(rho).value() << " max rho " << max(rho).value()
         << endl;

    // Carrier phase viscosity
    const word& continuousPhaseName = fluid.continuousPhaseName();

    const volScalarField& muC = phases_[continuousPhaseName].fluidThermo().mu();
    Info << "min muC " << min(muC).value() << " max muC " << max(muC).value()
         << endl;

    volScalarField alphasMax(fluid_.alfasMax());
    // Mixture viscosity
    volScalarField alphaS(1.0 - max(0.0, phases[continuousPhaseName]));
    volScalarField base(1.0
                        - min(alphaS / (alphasMax + ROOTVSMALL), 1.0 - 1.0e-6));

    muMix = muC * pow(base, -1.55);

    Info << "min muMix " << min(muMix).value() << " max muMix "
         << max(muMix).value() << endl;

    // Compute mass-weighted mixture velocity
    U = 0.0 * phases_[0].U();
    forAll(phases_, phasei)
    {
        phaseModel& phase = phases_[phasei];
        U += phase * phase.rho() * phase.U() / rho;
    }

    // Initialize dmdts
    forAll(dmdts_, i)
    {
        dmdts_.set(i,
                   new volScalarField::Internal(
                       IOobject("dmdt",
                                runTime.name(),
                                mesh,
                                IOobject::NO_READ,
                                IOobject::NO_WRITE),
                       mesh,
                       dimensionedScalar(dimDensity / dimTime, 0)));
    }

    forAll(clouds, cI)
    {
        clouds[cI].info();
    }

    if (atmosphereStart)
    {
        // No parcel seeding or synthetic time increment in a gas precursor.
        const_cast<Time&>(mesh().time()).writeNow();
    }
    else if (pimple.dict().lookupOrDefault<bool>("hydrostaticInitialisation", false))
    {

        const Time& runTime = mesh().time();
        scalar startTime_ = runTime.startTime().value();
        scalar deltaT = runTime.deltaT().value();

        // set small value for deltaT to evolve particles
        const_cast<Time&>(runTime).setDeltaT(1.e-5 * deltaT);

        // increase time iterator
        const_cast<Time&>(runTime)++;

        // evolve particle cloud
        clouds.evolve();

        // restore startTime
        const_cast<Time&>(runTime).setTime(startTime_, startTime_);

        // restore deltaT
        const_cast<Time&>(runTime).setDeltaT(deltaT);

        // write everything (including lagrangian)
        const_cast<Time&>(runTime).writeNow();
    }

    // The first alpha solve uses the previous PIMPLE mobility.
    if (fluid_.implicitPhasePressure())
    {
        PtrList<volScalarField> history(phases_.size());
        label found = 0;
        forAll(movingPhases_, i)
        {
            const phaseModel& phase = movingPhases_[i];
            typeIOobject<volScalarField> io(
                IOobject::groupName("restartRA", phase.name()),
                mesh.time().name(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false);
            if (io.headerOk())
            {
                history.set(phase.index(), new volScalarField(io, mesh));
                ++found;
            }
        }
        if (found && found == movingPhases_.size())
        {
            rAs.transfer(history);
            // The pressure-corrected flux differs from the interpolated sum.
            phi_
                == surfaceScalarField(IOobject("phi",
                                               mesh.time().name(),
                                               mesh,
                                               IOobject::MUST_READ,
                                               IOobject::NO_WRITE,
                                               false),
                                      mesh);
            forAll(movingPhases_, i)
            {
                phaseModel& phase = movingPhases_[i];
                typeIOobject<volScalarField> io(
                    IOobject::groupName("restartDivU", phase.name()),
                    mesh.time().name(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false);
                phase.divU(tmp<volScalarField>(new volScalarField(io, mesh)));
            }
        }
        else if (found)
        {
            WarningInFunction
                << "Incomplete mobility history, using a fresh start" << endl;
        }
    }

    // All phase models must exist before assembling pair contacts.
    auto models = mesh.lookupClass<RASModels::kineticTheoryModel>();
    for (auto iter = models.begin(); iter != models.end(); ++iter)
    {
        auto* model = iter();
        model->initialiseBulkViscosity(rAs.size() != 0);
    }

    updatePressureRatio();
    correctCoNum();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::OpenPDAC::~OpenPDAC() {}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::solvers::OpenPDAC::maxDeltaT() const
{
    const scalar limit = basicFluidSolver::maxDeltaT();

    // update() also reports redistribution. Only the topology flag covers
    // refinement and unrefinement, including events with zero net cell change.
    if (isMeshChanging_ && mesh.poly().topoChanged())
    {
        return min(limit, meshRefinementDeltaTFactor_ * runTime.deltaTValue());
    }
    return limit;
}


void Foam::solvers::OpenPDAC::preSolve()
{
    // Store divU from the previous mesh so that it can be
    // mapped and used in correctPhi to ensure the corrected phi
    // has the same divergence.
    if (correctPhi || mesh.topoChanging())
    {
        // Construct and register divU for mapping
        divU = new volScalarField(
            "divU0", fvc::div(fvc::absolute(phi, movingPhases[0].U())));
    }

    if (mesh.topoChanging() || mesh.distributing())
    {
        clouds.storeGlobalPositions();
    }

    fvModels().preUpdateMesh();

    isMeshChanging_ = mesh_.update();

    if (isMeshChanging_)
    {
        Info << "MESH UPDATED. Disabling PIMPLE loop early exit for this "
             << "time step." << endl;
    }

    correctCoNum();

    finalMassChecked_ = false;
    configureOuterControls();
    pimpleIter = 0;
    forceFinalPimpleIter_ = false;
    pressureStreak_ = massStreak_ = skippedOuter_ = 0;
    lastOuterMassError_ = prevPimpleInitialResidual_ = 0;

    if (tempOscillationControl_)
    {
        // Initialize temp oscillation stats
        forAll(minTempMin_, i)
        {
            minTempMin_[i] = GREAT;
            maxTempMin_[i] = -GREAT;
            sumTempMin_[i] = 0.0;
            pimpleTempIterCount_[i] = 0;
        }
    }
}


void Foam::solvers::OpenPDAC::prePredictor()
{

    // Count only completed work, excluding bypassed controller slots.
    skipCurrentOuter_ = forceFinalPimpleIter_ && !pimple.finalIter();

    if (skipCurrentOuter_)
    {
        ++skippedOuter_;
        if (openPDACLogLevel(mesh.time()) >= 2)
        {
            Info << "PIMPLE iter: " << pimpleIter + skippedOuter_
                 << " -> Bypassing (waiting for final iteration)." << endl;
        }
        return;
    }

    ++pimpleIter;
    if (pimple.thermophysics() || pimple.flow())
    {
        alphaControls.correct(CoNum);

        fluid_.solve(alphaControls, rAs, momentumTransferSystem_);

        fluid_.correct();

        checkFiniteField(p_rgh_, "prePredictor: after fluid_.solve");
        checkFiniteField(p_, "prePredictor: after fluid_.solve");

        forAll(phases_, phasei)
        {
            const phaseModel& phase = phases_[phasei];
            checkFiniteField(phase, "prePredictor: phase alpha");
            checkFiniteField(phase.rho(), "prePredictor: phase rho");
        }


        /*
        // Reset dmdts to zero
        forAll(dmdts_, i)
        {
            dmdts_[i] = dimensionedScalar(dimDensity / dimTime, 0);
        }

        fluid_.correctContinuityError(dmdts_);
        */

        // Reconstruct dmdts on the current mesh.
        // This is necessary after refinement/unrefinement because
        // volScalarField::Internal may retain the old mesh size.
        forAll(dmdts_, i)
        {
            dmdts_.set(
                i,
                new volScalarField::Internal(
                    IOobject(IOobject::groupName("dmdt", phases_[i].name()),
                             runTime.name(),
                             mesh,
                             IOobject::NO_READ,
                             IOobject::NO_WRITE,
                             false),
                    mesh,
                    dimensionedScalar(dimDensity / dimTime, 0)));
        }

        fluid_.correctContinuityError(dmdts_);
    }
}


void Foam::solvers::OpenPDAC::momentumTransportPredictor()
{

    if (skipCurrentOuter_)
    {
        return;
    }

    fluid_.predictMomentumTransport();
}


void Foam::solvers::OpenPDAC::thermophysicalTransportPredictor()
{
    // Moved inside the nEnergyCorrectors loop in thermophysicalPredictor()
    // fluid_.predictThermophysicalTransport();
}


void Foam::solvers::OpenPDAC::momentumTransportCorrector()
{

    if (skipCurrentOuter_)
    {
        return;
    }

    fluid_.correctMomentumTransport();
}


void Foam::solvers::OpenPDAC::thermophysicalTransportCorrector()
{

    if (skipCurrentOuter_)
    {
        return;
    }

    fluid_.correctThermophysicalTransport();
}


void Foam::solvers::OpenPDAC::postSolve()
{
    if (massBalance_.valid() && !finalMassChecked_)
    {
        FatalErrorInFunction << "Missing final mass check" << exit(FatalError);
    }
    if (massBalance_.valid())
    {
        // Re-evaluate the actual state after both transport corrections.
        fluid_.correctContinuityError(dmdts_);
        reportMassBalance(true);
        if (pimple.dict().lookupOrDefault<Switch>("logMassBalance", false))
        {
            Info << "OpenPDAC accepted outer iterations = " << pimpleIter
                 << endl;
        }
    }
    // The final mass check includes any additional PIMPLE corrections.
    updatePressureRatio();

    if (mesh.time().writeTime())
    {
        forAll(movingPhases_, i)
        {
            const phaseModel& phase = movingPhases_[i];
            if (phase.incompressible()) continue;
            const volScalarField saved(
                IOobject(IOobject::groupName("restartRho", phase.name()),
                         mesh.time().name(),
                         mesh,
                         IOobject::NO_READ,
                         IOobject::NO_WRITE,
                         false),
                phase.rho());
            if (!saved.write())
            {
                FatalErrorInFunction << "Cannot write " << saved.name()
                                     << exit(FatalError);
            }
        }
    }

    if (mesh.time().writeTime() && rAs.size())
    {
        forAll(movingPhases_, i)
        {
            const phaseModel& phase = movingPhases_[i];
            const volScalarField history(
                IOobject(IOobject::groupName("restartRA", phase.name()),
                         mesh.time().name(),
                         mesh,
                         IOobject::NO_READ,
                         IOobject::NO_WRITE,
                         false),
                rAs[phase.index()]);
            if (!history.write())
            {
                FatalErrorInFunction << "Cannot write " << history.name()
                                     << exit(FatalError);
            }
            if (phase.divU().valid())
            {
                const volScalarField dilation(
                    IOobject(IOobject::groupName("restartDivU", phase.name()),
                             mesh.time().name(),
                             mesh,
                             IOobject::NO_READ,
                             IOobject::NO_WRITE,
                             false),
                    phase.divU()());
                if (!dilation.write())
                {
                    FatalErrorInFunction << "Cannot write " << dilation.name()
                                         << exit(FatalError);
                }
            }
        }
    }

    if (tempOscillationControl_)
    {
        // Reset for next timestep
        tempOscillationFactor_ = 1.0;

        // Calculate oscillation metric for each thermal phase and find the
        // minimum ratio
        forAll(fluid_.thermalPhases(), i)
        {
            const phaseModel& phase = fluid_.thermalPhases()[i];
            if (pimpleTempIterCount_[i] > 1)
            {
                scalar T_min_min = minTempMin_[i];
                scalar T_max_min = maxTempMin_[i];
                scalar T_avg_min = sumTempMin_[i] / pimpleTempIterCount_[i];

                if (T_avg_min > ROOTVSMALL)
                {
                    scalar oscillation = (T_max_min - T_min_min) / T_avg_min;
                    if (openPDACLogLevel(mesh.time()) >= 2)
                    {
                        Info << "Phase " << phase.name()
                             << " minTemp oscillation: " << oscillation
                             << " (min: " << T_min_min << ", max: " << T_max_min
                             << ", avg: " << T_avg_min << ")" << endl;
                    }

                    if (oscillation > maxTempOscillation_)
                    {
                        scalar ratio =
                            max(0.01, maxTempOscillation_ / oscillation);
                        tempOscillationFactor_ =
                            min(tempOscillationFactor_, ratio);
                    }
                }
            }
        }
    }

    divU.clear();

    if (mesh.topoChanged())
    {
        muMix.primitiveFieldRef() = 0.0;
    }

    const volScalarField packing(fluid_.alfasMax());
    const word& continuousPhaseName = fluid.continuousPhaseName();

    // Report the final internal fields once per step, after the PIMPLE loop.
    // Use the physical packing limit before applying the viscosity floor.
    if (openPDACLogLevel(mesh.time()) >= 1)
    {
        scalarField gap(-packing.primitiveField());
        forAll(movingPhases, i)
        {
            if (movingPhases[i].name() != continuousPhaseName)
            {
                gap += movingPhases[i].primitiveField();
            }
        }

        const scalarField& volumes = mesh.V();
        const scalar avgGap = gSumProd(gap, volumes) / gSum(volumes);
        Info << "Packing proximity (alphasMax min, max = "
             << gMin(packing.primitiveField()) << ", "
             << gMax(packing.primitiveField())
             << ") sum(alpha) - alfasMax avg, min, max = " << avgGap << ", "
             << gMin(gap) << ", " << gMax(gap) << endl;
    }

    volScalarField alphasMax(max(packing, dimensionedScalar(dimless, 0.01)));
    volScalarField alphaS(1.0
                          - max(0.0, min(1.0, phases[continuousPhaseName])));
    volScalarField base(max(0.01, 1.0 - alphaS / alphasMax));

    const volScalarField& muC(phases[continuousPhaseName].fluidThermo().mu());
    volScalarField muTemp(muC * pow(base, -1.55));

    muMix = max(muTemp, muC);

    muMix.correctBoundaryConditions();

    rho = fluid_.rho();

    U *= 0.0;
    forAll(phases_, phasei)
    {
        phaseModel& phase = phases_[phasei];
        U += phase * phase.rho() * phase.U() / rho;
    }

    clouds.evolve();
}


// ************************************************************************* //
