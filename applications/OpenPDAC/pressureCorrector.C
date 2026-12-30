/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2022-2025 OpenFOAM Foundation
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
#include "fvcDdt.H"
#include "constrainPressure.H"
#include "fixedValueFvPatchFields.H"
#include "fvcSnGrad.H"
#include "fvmLaplacian.H"

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::OpenPDAC::balanceHydrostaticFlux(surfaceScalarField& ghSnGradRho)
{
    const volScalarField& p_rgh = p_rgh_;
    // A fixed reference removes only the face imbalance of the base
    // atmosphere. The original matrix, rAf, EOS and phase forces remain.
    const dictionary& controls = pimple.dict();
    // The top-level switch is read only for pre-atmospheric legacy cases.
    if
    (
        controls.found("atmosphericInitialisation")
     || controls.lookupOrDefault<Switch>("balanceHydroFaces", false)
    )
    {
        if (mesh.dynamic())
            FatalErrorInFunction << "Hydrostatic face balancing needs a fixed mesh" << exit(FatalError);
        const word key("hydroFaceDefect");
        if (!mesh.foundObject<surfaceScalarField>(key))
        {
            const volScalarField baseP
            (
                IOobject("baseHydroP","0",mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh
            );
            const volScalarField baseRho
            (
                IOobject("baseHydroRho","0",mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh
            );
            // Use the transient p_rgh patch types, not those of ph_rgh.
            volScalarField qH("hydroFaceQ",p_rgh);
            // Freeze the hydrostatic reference independently of live pressure
            // conditions. Matrix assembly can refresh prghPressure using the
            // first predictor density, even when the initial flux is zero.
            forAll(qH.boundaryField(), patchi)
            {
                if (qH.boundaryField()[patchi].fixesValue() && !qH.boundaryField()[patchi].coupled())
                {
                    qH.boundaryFieldRef().set
                    (
                        patchi,
                        new fixedValueFvPatchScalarField(mesh.boundary()[patchi], qH)
                    );
                }
            }
            qH == baseP - baseRho*buoyancy.gh;
            const surfaceScalarField gravityH
            (
                "gravityH",buoyancy.ghf*fvc::snGrad(baseRho)*mesh.magSf()
            );
            setSnGrad<fixedFluxPressureFvPatchScalarField>
            (
                qH.boundaryFieldRef(),
                -gravityH.boundaryField()/mesh.magSf().boundaryField()
            );
            // For Gauss linear with scalar face diffusivity, unit
            // diffusivity gives the same pressure flux divided by rAf.
            const surfaceScalarField unitF
            (
                IOobject("hydroUnit",runTime.name(),mesh),
                mesh,dimensionedScalar(dimless,1)
            );
            mesh.schemes().setFluxRequired(qH.name());
            fvScalarMatrix lapH(fvm::laplacian(unitF,qH,"laplacian(rAf,p_rgh)"));
            regIOobject::store(new surfaceScalarField
            (
                IOobject(key,runTime.name(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),
                gravityH + lapH.flux()
            ));
            Info<< "Hydrostatic face balance using reference from 0" << endl;
        }
        ghSnGradRho -= mesh.lookupObject<surfaceScalarField>(key);
    }
}

void Foam::solvers::OpenPDAC::setPressureFluxGradient
(
    const PtrList<surfaceScalarField>& alphafs,
    const surfaceScalarField& phiHbyA,
    const surfaceScalarField& rAf
)
{
    volScalarField& p_rgh = p_rgh_;
    surfaceScalarField::Boundary phib(
        surfaceScalarField::Internal::null(), phi.boundaryField());
    phib = 0;

    forAll(movingPhases, movingPhasei)
    {
        phaseModel& phase = movingPhases_[movingPhasei];

        phib += alphafs[phase.index()].boundaryField()
              * phase.phi()().boundaryField();
    }

    setSnGrad<fixedFluxPressureFvPatchScalarField>(
        p_rgh.boundaryFieldRef(),
        (phiHbyA.boundaryField() - phib)
            / (mesh.magSf().boundaryField() * rAf.boundaryField()));
}

void Foam::solvers::OpenPDAC::configureOuterControls()
{
    const dictionary& dict = pimple.dict();
    const auto limit = [&](const word& key) -> scalar
    {
        if (!dict.found(key, false, false)) return 0;
        const scalar value = dict.lookup<scalar>(key);
        if (!std::isfinite(value) || value <= 0)
        {
            FatalIOErrorInFunction(dict)
                << key << " must be finite and positive" << exit(FatalIOError);
        }
        return value;
    };
    pressureRatioLimit_ = dict.found("residualRatioPressure", false, false)
        ? limit("residualRatioPressure") : limit("residualRatio");
    massRatioLimit_ = limit("residualRatioMass");
    const dictionary controls =
        dict.subOrEmptyDict("outerCorrectorResidualControl");
    const bool massTarget = controls.found("massBalance", false, false);
    if (!massTarget) massBalance_.clear();
    if (!massTarget && !pressureRatioLimit_ && !massRatioLimit_) return;

    minOuterCorrectors_ = dict.lookupOrDefault<label>(
        "minOuterCorrectors", min(label(4), pimple.nCorr()));
    if (minOuterCorrectors_ < 1 || minOuterCorrectors_ > pimple.nCorr())
    {
        FatalIOErrorInFunction(dict)
            << "Require 1 <= minOuterCorrectors <= nOuterCorrectors"
            << exit(FatalIOError);
    }
    if (!pimple.flow())
    {
        FatalIOErrorInFunction(dict)
            << "Outer stagnation and mass checks require flow yes"
            << exit(FatalIOError);
    }
    pressureAbsTol_ = pressureRelTol_ = 0;
    if (pressureRatioLimit_ && massRatioLimit_ && controls.found("p_rgh"))
    {
        const dictionary& p = controls.subDict("p_rgh");
        pressureAbsTol_ = p.lookup<scalar>("tolerance");
        pressureRelTol_ = p.lookup<scalar>("relTol");
    }
    massAbsTol_ = massRelTol_ = 0;
    if (!massTarget) return;
    const dictionary& cfg = controls.subDict("massBalance");
    massAbsTol_ = cfg.lookup<scalar>("tolerance");
    massRelTol_ = cfg.lookup<scalar>("relTol");
    if (!std::isfinite(massAbsTol_) || !std::isfinite(massRelTol_)
        || massAbsTol_ < 0 || massRelTol_ < 0 || massRelTol_ > 1
        || (massAbsTol_ == 0 && massRelTol_ == 0))
    {
        FatalIOErrorInFunction(cfg)
            << "Require tolerance >= 0, relTol in [0,1] and one positive target"
            << exit(FatalIOError);
    }
    if (!massBalance_.valid())
    {
        massBalance_.reset(new volScalarField(IOobject("massBalance",
                                                       mesh().time().name(),
                                                       mesh(),
                                                       IOobject::NO_READ,
                                                       IOobject::NO_WRITE),
                                              mesh(),
                                              dimensionedScalar(dimless, 0)));
    }
}

bool Foam::solvers::OpenPDAC::reportMassBalance(bool verify)
{
    const fvMesh& m = mesh();
    const bool logMass =
        pimple.dict().lookupOrDefault<Switch>("logMassBalance", false);
    const scalarField& V = m.V();
    const scalarField& V0 = m.moving() ? m.V0() : m.V();
    const scalar dt = m.time().deltaTValue();
    scalar worst = 0;
    word limiting("none");
    forAll(phases_, i)
    {
        const phaseModel& phase = phases_[i];
        const volScalarField& a = phase;
        const volScalarField& rhoPhase = phase.rho();
        tmp<volScalarField> residual;
        if (phase.stationary())
        {
            // Fixed phases have no advective flux or continuityError field.
            residual = fvc::ddt(a, rhoPhase);
            if (fvModels().addsSupToField(rhoPhase.name()))
            {
                residual.ref() -= (fvModels().source(a, rhoPhase) & rhoPhase);
            }
            if (dmdts_.set(i)) residual.ref().internalFieldRef() -= dmdts_[i];
        }
        else
        {
            residual = phase.continuityError();
        }
        const scalarField& R = residual().primitiveField();
        const scalarField& a0 = a.oldTime().primitiveField();
        const scalarField& r0 = rhoPhase.oldTime().primitiveField();
        scalar norm = 0, mass = 0, floor = 0;
        forAll(V, c)
        {
            norm += V[c] * mag(R[c]);
            mass += V0[c] * a0[c] * r0[c];
            floor += V0[c] * r0[c] * phase.residualAlpha().value();
        }
        reduce(norm, sumOp<scalar>());
        reduce(mass, sumOp<scalar>());
        reduce(floor, sumOp<scalar>());
        const scalar ref = max(mass, floor);
        const scalar error = ref > 0 ? dt * norm / ref : (norm > 0 ? GREAT : 0);
        checkFiniteScalar(error, "phase mass balance", "reportMassBalance");
        if (error > worst)
        {
            worst = error;
            limiting = phase.name();
        }
        if (!verify && logMass && openPDACLogLevel(m.time()) >= 2)
        {
            Info << "massBalance phase " << phase.name() << " L1 " << error
                 << " oldMass " << mass << " refMass " << ref << nl;
        }
    }
    if (!verify && pimpleIter == 1) firstMassError_ = worst;
    const scalar relative = worst / (firstMassError_ + ROOTVSMALL);
    const bool passed = worst < massAbsTol_ || relative < massRelTol_;
    if (verify)
    {
        if (logMass)
        {
            Info << "massBalance verified " << worst << " relative " << relative
                 << " limiting " << limiting << " passed " << passed << endl;
        }
        // A failed mass target prevents early convergence only. Report
        // both states once, even when transport changes the limiting error.
        const scalar outerError = lastOuterMassError_;
        const bool outerPassed =
            outerError < massAbsTol_
            || outerError / (firstMassError_ + ROOTVSMALL) < massRelTol_;
        if (!outerPassed || !passed)
        {
            WarningInFunction
                << "massBalance target missed at time " << m.time().name()
                << " after " << pimpleIter << "/" << pimple.nCorr()
                << " outer corrections. Before transport = " << outerError
                << ", after transport = " << worst << " (limiting phase "
                << limiting << ")"
                << ", tolerance = " << massAbsTol_
                << ", relTol = " << massRelTol_
                << ". Continuing to the next time step." << endl;
        }
        return passed;
    }
    lastOuterMassError_ = worst;
    // A ratio alone must not register an extra convergence criterion.
    if (!massBalance_.valid()) return false;
    massBalance_() = dimensionedScalar(dimless, worst);
    Residuals<scalar>::append(
        m,
        SolverPerformance<scalar>(
            "continuity", "massBalance", worst, worst, 0, passed, false));
    if (logMass && openPDACLogLevel(mesh().time()) >= 2)
    {
        Info << "massBalance outer " << pimpleIter << " max " << worst
             << " relative " << relative << " limiting " << limiting
             << " passed " << passed << " final " << pimple.finalIter() << endl;
    }
    return passed;
}

// Compare real outer corrections only. Each enabled indicator must
// stagnate twice, unless its own convergence target is already satisfied
// and the other indicator has stagnated.
void Foam::solvers::OpenPDAC::checkStagnation(const scalar previousMass,
                                             const bool massPassed)
{
    const scalar p = currentPressureError_;
    if (pimpleIter == 1) firstPressureError_ = p;
    const scalar previousPressure = prevPimpleInitialResidual_;
    prevPimpleInitialResidual_ = p;
    if (pimpleIter == 1) return;

    const scalar rp = p / max(previousPressure, ROOTVSMALL);
    const scalar rm = lastOuterMassError_ / max(previousMass, ROOTVSMALL);
    if (openPDACLogLevel(mesh().time()) >= 2)
    {
        Info << "residual ratio " << rp << endl;
        if (massRatioLimit_) Info << "mass residual ratio " << rm << endl;
    }
    if (isMeshChanging_ || (!pressureRatioLimit_ && !massRatioLimit_)) return;

    pressureStreak_ = pressureRatioLimit_ && rp > pressureRatioLimit_
        ? pressureStreak_ + 1 : 0;
    massStreak_ = massRatioLimit_ && rm > massRatioLimit_
        ? massStreak_ + 1 : 0;

    if (pimpleIter + 1 < minOuterCorrectors_) return;
    const bool pressurePassed = p < pressureAbsTol_
        || p / (firstPressureError_ + ROOTVSMALL) < pressureRelTol_;
    const bool pressureStalled = pressureStreak_ >= 2;
    const bool massStalled = massStreak_ >= 2;
    if ((pressureStalled && (!massRatioLimit_ || massStalled || massPassed))
        || (massStalled && (!pressureRatioLimit_ || pressurePassed)))
    {
        forceFinalPimpleIter_ = true;
        if (openPDACLogLevel(mesh().time()) >= 2)
        {
            Info << "OpenPDAC stagnation after outer " << pimpleIter;
            if (pressureRatioLimit_) Info << " pressureRatio " << rp;
            if (massRatioLimit_) Info << " massRatio " << rm;
            Info << ". Scheduling jump to final iter." << endl;
        }
    }
}


// foamRun has already scheduled its terminal pass. Complete any additional
// coupled corrections here, before returning to the time/write loop. All
// retries use the actual Final solver and relaxation settings.
void Foam::solvers::OpenPDAC::finishOuterCorrections()
{
    if (checkingFinal_) return;
    checkingFinal_ = true;
    for (;;)
    {
        const bool massOK = !massBalance_.valid() || reportMassBalance();
        const bool enough = pimpleIter >= minOuterCorrectors_;
        // A scheduled stagnation exit still performs the full final pass
        // and post-transport mass verification, without reopening the loop.
        if (enough && (forceFinalPimpleIter_ || !massBalance_.valid()))
        {
            finalMassChecked_ = true;
            break;
        }
        const bool allOK = pimple.corrCriteriaSatisfied();
        if (massOK && enough && allOK)
        {
            finalMassChecked_ = true;
            break;
        }
        if (pimpleIter >= pimple.nCorr())
        {
            if (!enough)
            {
                FatalErrorInFunction
                    << "Outer limit reached before minOuterCorrectors"
                    << exit(FatalError);
            }
            if (massOK && !allOK)
            {
                WarningInFunction << "Mass target met at outer limit, another "
                                     "residual control "
                                  << "was not met" << endl;
            }
            // postSolve reports a mass miss after checking transport.
            finalMassChecked_ = true;
            break;
        }
        if (pimple.dict().lookupOrDefault<Switch>("logMassBalance", false)
            && openPDACLogLevel(mesh().time()) >= 2)
        {
            Info << "OpenPDAC repeat final outer " << pimpleIter + 1
                 << " massOK " << massOK << " minimumOK " << enough
                 << " allControlsOK " << allOK << endl;
        }
        // This was not the last outer correction. Follow the normal
        // transport schedule. foamRun performs the accepted pass's hooks.
        const dictionary& ctrl = pimple.dict();
        const bool onlyFinal = ctrl.lookupOrDefaultBackwardsCompatible<bool>(
            {"transportCorrectionFinal", "turbOnFinalIterOnly"}, true);
        if (!onlyFinal)
        {
            momentumTransportCorrector();
            if (pimple.thermophysics()) thermophysicalTransportCorrector();
        }
        pimple.updateCorrSolveIndex();
        pimple.storePrevIterFields();
        pimple.updateFinal(pimple.isFinal(true));
        moveMesh();
        motionCorrector();
        if (pimple.models()) fvModels().correct();
        prePredictor();
        if (pimple.predictTransport())
        {
            momentumTransportPredictor();
            if (pimple.thermophysics()) thermophysicalTransportPredictor();
        }
        momentumPredictor();
        if (pimple.thermophysics()) thermophysicalPredictor();
        pressureCorrector();
    }
    checkingFinal_ = false;
}

void Foam::solvers::OpenPDAC::pressureCorrector()
{

    const Switch logPressureExtrema(
        pimple.dict().lookupOrDefault<Switch>("logPressureExtrema", false));

    if (forceFinalPimpleIter_ && !pimple.finalIter())
    {
        if (openPDACLogLevel(mesh().time()) >= 2)
        {
            Info << "Bypass p_rgh residual history size before append = "
                 << Residuals<scalar>::field(mesh, "p_rgh").size() << endl;
        }

        // Keep the controller histories aligned during bypass without
        // treating these entries as new measurements of stagnation.

        Residuals<scalar>::append(
            mesh,
            SolverPerformance<scalar>("bypass",
                                      "p_rgh",
                                      prevPimpleInitialResidual_,
                                      prevPimpleInitialResidual_,
                                      0,
                                      false,
                                      false));

        if (massBalance_.valid())
        {
            Residuals<scalar>::append(
                mesh, SolverPerformance<scalar>("bypass", "massBalance",
                    lastOuterMassError_, lastOuterMassError_, 0, false, false));
        }

        if (openPDACLogLevel(mesh().time()) >= 2)
        {
            Info << "Bypass p_rgh residual history size after append = "
                 << Residuals<scalar>::field(mesh, "p_rgh").size()
                 << ", copied initial residual = " << prevPimpleInitialResidual_
                 << endl;
        }

        return;
    }


    if (faceMomentum)
    {
        facePressureCorrector();
    }
    else
    {
        cellPressureCorrector();
    }

    if (logPressureExtrema)
    {
        const volScalarField& p = p_;
        // const volScalarField& p = p_rgh_;  // Use this instead for p_rgh
        // extrema

        const scalarField& pCells = p.primitiveField();
        const vectorField& cellCentres = mesh.C().primitiveField();

        scalar localMinP = GREAT;
        scalar localMaxP = -GREAT;
        label localMinCell = -1;
        label localMaxCell = -1;

        forAll(pCells, celli)
        {
            if (pCells[celli] < localMinP)
            {
                localMinP = pCells[celli];
                localMinCell = celli;
            }

            if (pCells[celli] > localMaxP)
            {
                localMaxP = pCells[celli];
                localMaxCell = celli;
            }
        }

        scalar globalMinP = localMinP;
        scalar globalMaxP = localMaxP;

        reduce(globalMinP, minOp<scalar>());
        reduce(globalMaxP, maxOp<scalar>());

        const scalar minTol = small * (1 + mag(globalMinP));
        const scalar maxTol = small * (1 + mag(globalMaxP));

        label minProc =
            (localMinCell >= 0 && mag(localMinP - globalMinP) <= minTol
                 ? Pstream::myProcNo()
                 : labelMax);

        label maxProc =
            (localMaxCell >= 0 && mag(localMaxP - globalMaxP) <= maxTol
                 ? Pstream::myProcNo()
                 : labelMax);

        reduce(minProc, minOp<label>());
        reduce(maxProc, minOp<label>());

        label globalMinCell = Pstream::myProcNo() == minProc ? localMinCell : 0;
        label globalMaxCell = Pstream::myProcNo() == maxProc ? localMaxCell : 0;

        vector globalMinC = Zero;
        vector globalMaxC = Zero;

        if (Pstream::myProcNo() == minProc)
        {
            globalMinC = cellCentres[localMinCell];
        }

        if (Pstream::myProcNo() == maxProc)
        {
            globalMaxC = cellCentres[localMaxCell];
        }

        reduce(globalMinCell, sumOp<label>());
        reduce(globalMaxCell, sumOp<label>());
        reduce(globalMinC, sumOp<vector>());
        reduce(globalMaxC, sumOp<vector>());

        if (Pstream::master())
        {
            Info << "Pressure extrema for " << p.name() << ": "
                 << "min = " << globalMinP << " in cell " << globalMinCell
                 << " on processor " << minProc << " at " << globalMinC
                 << ", max = " << globalMaxP << " in cell " << globalMaxCell
                 << " on processor " << maxProc << " at " << globalMaxC << endl;
        }
    }

    fluid_.correctContinuityError(dmdts_);

    fluid_.correctKinematics();
    if (checkingFinal_) return;
    const bool testRatio = pressureRatioLimit_ || massRatioLimit_;
    if (pimple.finalIter())
    {
        if (massBalance_.valid() || testRatio) finishOuterCorrections();
        return;
    }
    const scalar previousMass = lastOuterMassError_;
    const bool massPassed = (massBalance_.valid() || massRatioLimit_)
        && reportMassBalance();
    // Keep the pressure ratio diagnostic even with both switches absent.
    checkStagnation(previousMass, massPassed);
}


// ************************************************************************* //
