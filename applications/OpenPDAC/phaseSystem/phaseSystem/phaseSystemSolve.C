/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2013-2025 OpenFOAM Foundation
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

#include "OpenPDACLog.H"
#include "phaseSystem.H"
#include "momentumTransferSystem.H"

#include "subCycle.H"

#include "fvcDdt.H"
#include "fvcDiv.H"
#include "fvcSnGrad.H"
#include "fvcFlux.H"
#include "fvcMeshPhi.H"
#include "fvcSup.H"

#include "fvmDdt.H"
#include "fvmLaplacian.H"
#include "fvmSup.H"

#include "upwind.H"

#include "CMULES.H"
#include <limits>

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::phaseSystem::implicitPhasePressure() const
{
    forAll(phases(), phasei)
    {
        if (mesh()
                .solution()
                .solverDict(phases()[phasei].volScalarField::name())
                .lookupOrDefault<Switch>("implicitPhasePressure", false))
        {
            return true;
        }
    }

    return false;
}


void Foam::phaseSystem::solve(const alphaControl& alphaControls,
                              const PtrList<volScalarField>& rAs,
                              const momentumTransferSystem& mts)
{
    const bool boundedPredictor = !alphaControls.MULES.globalBounds
                               && alphaControls.MULES.extremaCoeff == 0;

    MULES::control MULESBD(alphaControls.MULES);
    MULESBD.globalBounds = true;

    const label nAlphaSubCycles = alphaControls.nAlphaSubCycles;
    const bool LTS = fv::localEulerDdt::enabled(mesh_);

    // Optional reference phase which is not solved for
    // but obtained from the sum of the other phases
    phaseModel* referencePhasePtr = nullptr;

    // The phases which are solved
    // i.e. the moving phases less the optional reference phase
    phaseModelPartialList solvePhases;
    labelList solveMovingPhaseIndices;
    label referenceMovingPhaseIndex = -1;

    if (referencePhaseName_ != word::null)
    {
        referencePhasePtr = &phases()[referencePhaseName_];

        solvePhases.setSize(movingPhases().size() - 1);
        solveMovingPhaseIndices.setSize(solvePhases.size());

        label solvePhasesi = 0;
        forAll(movingPhases(), movingPhasei)
        {
            if (&movingPhases()[movingPhasei] != referencePhasePtr)
            {
                solveMovingPhaseIndices[solvePhasesi] = movingPhasei;
                solvePhases.set(solvePhasesi++, &movingPhases()[movingPhasei]);
            }
            else
            {
                referenceMovingPhaseIndex = movingPhasei;
            }
        }
    }
    else
    {
        solvePhases = movingPhases();
        solveMovingPhaseIndices = identityMap(solvePhases.size());
    }

    forAll(phases(), phasei)
    {
        phases()[phasei].correctBoundaryConditions();
    }

    // Create sub-list of alphas and phis for the moving phases
    UPtrList<const volScalarField> alphasMoving(movingPhases().size());
    UPtrList<const surfaceScalarField> phisMoving(movingPhases().size());
    forAll(movingPhases(), movingPhasei)
    {
        alphasMoving.set(movingPhasei, &movingPhases()[movingPhasei]);
        phisMoving.set(movingPhasei, &movingPhases()[movingPhasei].phi()());
    }

    // Calculate the void fraction
    volScalarField alphaVoid(IOobject("alphaVoid", mesh_.time().name(), mesh_),
                             mesh_,
                             dimensionedScalar(dimless, 1));
    forAll(stationaryPhases(), stationaryPhasei)
    {
        alphaVoid -= stationaryPhases()[stationaryPhasei];
    }

    // Sum the transported fractions before subtracting them from the
    // available volume, especially when individual dilute fractions round
    // away in successive subtractions from a nearly pure reference phase.
    const auto reconstructReferenceAlpha = [&](volScalarField& referenceAlpha)
    {
        if (solvePhases.size() == 1)
        {
            referenceAlpha = alphaVoid - solvePhases[0];
            return;
        }

        volScalarField solvedSum(0*alphaVoid);
        forAll(solvePhases, solvePhasei)
        {
            solvedSum += solvePhases[solvePhasei];
        }
        referenceAlpha = alphaVoid - solvedSum;
    };

    const bool auditAlpha =
        mesh_.time().controlDict().lookupOrDefault<Switch>
        (
            "auditFractionClosure", false
        );
    const auto auditSum = [&](const char* stage)
    {
        if (!auditAlpha) return;
        scalarField err(mesh_.nCells(), -1);
        forAll(phases(), i) err += phases()[i].primitiveField();
        Info<< "FractionClosure " << mesh_.time().value() << ' '
            << stage << ' ' << gMax(mag(err)) << nl;
    };

    // Calculate the effective flux of the moving phases
    tmp<surfaceScalarField> tphiMoving(phi_);
    if (stationaryPhases().size())
    {
        tphiMoving = phi_ / upwind<scalar>(mesh_, phi_).interpolate(alphaVoid);
    }
    const surfaceScalarField& phiMoving = tphiMoving();

    bool dilatation = false;
    forAll(movingPhases(), movingPhasei)
    {
        if (movingPhases()[movingPhasei].divU().valid())
        {
            dilatation = true;
            break;
        }
    }

    // Use a split-invariant dilatation-source linearisation for the model
    // consisting of one compressible continuous gas and any number of pure,
    // constant-density dispersed phases. The solids may have DIFFERENT
    // diameters, densities, velocities and constitutive properties: only
    // their density independence is required here.
    //
    // For this model, the phase dilatation rates are Dg for the gas and zero
    // for the solids. Therefore vDot.g = alphaSolids*Dg and
    // vDot.si = -alpha.si*Dg, independently of the solid phase properties.
    //
    // A non-zero solid divU (e.g. from mass sources) or a moving/stationary
    // phase configuration outside this model retains the original general
    // source treatment below; such cases need a separate derivation.
    bool splitConsistentDilatation =
        dilatation
     && !mesh_.moving()
     && stationaryPhases().size() == 0
     && continuousPhaseName_ != word::null;

    const phaseModel* gasPhase = nullptr;

    if (splitConsistentDilatation)
    {
        gasPhase = &phases()[continuousPhaseName_];

        splitConsistentDilatation =
            !gasPhase->stationary()
         && !gasPhase->isochoric()
         && !gasPhase->incompressible()
         && gasPhase->divU().valid();

        if (splitConsistentDilatation)
        {
            forAll(phases(), phasei)
            {
                const phaseModel& phase = phases()[phasei];

                if (&phase == gasPhase)
                {
                    continue;
                }

                if
                (
                    phase.stationary()
                 || !phase.pure()
                 || !phase.isochoric()
                 ||
                    (
                        phase.divU().valid()
                     && max(mag(phase.divU()())).value() > 0
                    )
                )
                {
                    splitConsistentDilatation = false;
                    break;
                }
            }
        }
    }

    PtrList<volScalarField::Internal> Sps(phases().size());
    PtrList<volScalarField::Internal> Sus(phases().size());

    forAll(movingPhases(), movingPhasei)
    {
        const phaseModel& phase = movingPhases()[movingPhasei];
        const volScalarField& alpha = phase;
        const label phasei = phase.index();

        Sps.set(phasei,
                new volScalarField::Internal(
                    IOobject(IOobject::groupName("Sp", phase.name()),
                             mesh_.time().name(),
                             mesh_),
                    mesh_,
                    dimensionedScalar(dimless / dimTime, 0)));

        Sus.set(phasei,
                new volScalarField::Internal(
                    IOobject::groupName("Su", phase.name()),
                    min(alpha.v(), scalar(1))
                        * fvc::div(fvc::absolute(phi_, phase.U()))->v()));

        if (dilatation && !splitConsistentDilatation)
        {
            // General dilatation source for configurations not covered by
            // the split-invariant gas/constant-density-solid linearisation.
            volScalarField::Internal vDot(volScalarField::Internal::New(
                "vDot", mesh_, dimensionedScalar(dimless / dimTime, 0)));

            forAll(phases(), phasej)
            {
                const phaseModel& phase2 = phases()[phasej];
                const volScalarField& alpha2 = phase2;

                if (&phase2 != &phase)
                {
                    if (!phase.stationary() && phase.divU().valid())
                    {
                        vDot += alpha2() * phase.divU()()();
                    }

                    if (!phase2.stationary() && phase2.divU().valid())
                    {
                        vDot -= alpha() * phase2.divU()()();
                    }
                }
            }

            volScalarField::Internal& Sp = Sps[phasei];
            volScalarField::Internal& Su = Sus[phasei];

            forAll(vDot, celli)
            {
                if (vDot[celli] > 0)
                {
                    Sp[celli] -= vDot[celli]
                               / max(1 - alpha[celli],
                                     alphaControls.vDotResidualAlpha);
                    Su[celli] += vDot[celli]
                               / max(1 - alpha[celli],
                                     alphaControls.vDotResidualAlpha);
                }
                else if (vDot[celli] < 0)
                {
                    Sp[celli] +=
                        vDot[celli]
                        / max(alpha[celli], alphaControls.vDotResidualAlpha);
                }
            }
        }
    }

    if (splitConsistentDilatation)
    {
        // Sum the fractions of ALL phases, including different solid species.
        // This is a local mixture property, not a phase-splitting group.
        volScalarField::Internal alphaTotal
        (
            IOobject("vDotAlphaTotal", mesh_.time().name(), mesh_),
            mesh_,
            dimensionedScalar(dimless, 0)
        );

        forAll(phases(), phasei)
        {
            alphaTotal += phases()[phasei]();
        }

        const volScalarField& alphaGas = *gasPhase;
        const volScalarField::Internal& Dg = gasPhase->divU()()();

        // The original vDot contribution satisfies
        //   vDot.g  = alphaSolids*Dg,
        //   vDot.si = -alpha.si*Dg.
        // Linearise it with a COMMON non-positive Sp for all phases:
        //   lambda = max(Dg,0) + max(-Dg,0)*alphaSolids/alphaGas.
        // For Dg>=0: Su.g = Dg*alphaTotal, Su.si = 0.
        // For Dg< 0: Su.g = 0,
        //             Su.si = (-Dg)*alphaTotal*alpha.si/alphaGas.
        //
        // Since lambda depends only on the gas and TOTAL solids, splitting
        // any one solid into identical sub-phases leaves lambda unchanged.
        // The solid Su terms add linearly, even if OTHER solid phases have
        // different properties. Moreover, sum(Su) = lambda*alphaTotal,
        // so the linearised vDot source has zero mixture sum.
        //
        // vDotResidualAlpha now protects ONLY the gas denominator in this
        // branch. With a small configured floor and physical maximum packing it is inactive.
        forAll(alphaTotal, celli)
        {
            const scalar gasAlpha = alphaGas[celli];
            const scalar solidsAlpha = alphaTotal[celli] - gasAlpha;
            const scalar gasExpansion = max(Dg[celli], scalar(0));
            const scalar gasCompression = max(-Dg[celli], scalar(0));
            const scalar gasDenominator =
                max(gasAlpha, alphaControls.vDotResidualAlpha);

            const scalar compressionByGasAlpha =
                gasCompression/gasDenominator;

            const scalar lambda =
                gasExpansion + compressionByGasAlpha*solidsAlpha;

            forAll(movingPhases(), movingPhasei)
            {
                const phaseModel& phase = movingPhases()[movingPhasei];
                const label phasei = phase.index();

                Sps[phasei][celli] -= lambda;

                if (&phase == gasPhase)
                {
                    Sus[phasei][celli] += gasExpansion*alphaTotal[celli];
                }
                else
                {
                    Sus[phasei][celli] +=
                        compressionByGasAlpha
                       *alphaTotal[celli]*phase[celli];
                }
            }
        }
    }

    tmp<volScalarField> trSubDeltaT;

    if (LTS && nAlphaSubCycles > 1)
    {
        trSubDeltaT =
            fv::localEulerDdt::localRSubDeltaT(mesh_, nAlphaSubCycles);
    }

    // Cache a list of phase-fractions
    UPtrList<volScalarField> alphas(phases().size());
    forAll(phases(), phasei)
    {
        alphas.set(phasei, &phases()[phasei]);
    }


    // Keep the legacy sign limiter for physical imbalances and patch fluxes.
    // On internal faces, let the reconstructed gas close a roundoff-sized
    // residual rather than switching which class of corrections is reduced.
    const bool roundoffFluxClosure =
        referencePhasePtr
     && referencePhasePtr->name() == continuousPhaseName()
     && solvePhases.size() > 1
     && stationaryPhases().size() == 0;
    const auto limitPhaseFluxSum =
        [&](PtrList<surfaceScalarField>& fluxes)
        {
            if (!roundoffFluxClosure)
            {
                MULES::limitSum(alphasMoving, fluxes, phiMoving);
                return;
            }

            PtrList<surfaceScalarField> upwindFluxes(fluxes.size());
            List<scalarField> originalFluxes(fluxes.size());
            forAll(fluxes, phasei)
            {
                upwindFluxes.set
                (
                    phasei,
                    upwind<scalar>(mesh_, phiMoving).flux(alphasMoving[phasei])
                );
                originalFluxes[phasei] = fluxes[phasei].primitiveField();
            }

            // The comparison is made on the actual operands of limitSum,
            // including the large gas flux in the tiny-correction limit.
            const scalar tolerance = 128*std::numeric_limits<scalar>::epsilon();
            const scalarField& mixture = phiMoving.primitiveField();
            MULES::limitSum(alphasMoving, upwindFluxes, fluxes, phiMoving);

            forAll(mixture, facei)
            {
                scalar residual = 0;
                scalar transportedFlux = 0;
                scalar scale = mag(mixture[facei]);
                forAll(fluxes, phasei)
                {
                    const scalar flux = originalFluxes[phasei][facei];
                    const scalar baseline = upwindFluxes[phasei][facei];
                    residual += flux - baseline;
                    scale = max(scale, max(mag(flux), mag(baseline)));
                    if (phasei != referenceMovingPhaseIndex)
                    {
                        transportedFlux += flux;
                    }
                }
                const scalar referenceFlux = mixture[facei] - transportedFlux;
                const scalar gasShift =
                    referenceFlux - originalFluxes[referenceMovingPhaseIndex][facei];
                const bool roundoff =
                    mag(residual) <= tolerance*scale
                 && mag(gasShift) <= tolerance*scale;

                if (roundoff)
                {
                    forAll(fluxes, phasei)
                    {
                        fluxes[phasei].primitiveFieldRef()[facei] =
                            phasei == referenceMovingPhaseIndex
                          ? referenceFlux
                          : originalFluxes[phasei][facei];
                    }
                }
            }
        };

    // Optional current phase-pressure diffusion fluxes
    PtrList<surfaceScalarField> alphaPhiDByA(movingPhases().size());

    if (implicitPhasePressure() && rAs.size())
    {
        // Cache the phase-pressure diffusion coefficient
        const surfaceScalarField alphaDByAf(mts.alphaDByAf(rAs));

        forAll(movingPhases(), movingPhasei)
        {
            const phaseModel& phase = movingPhases()[movingPhasei];
            const volScalarField& alpha = phase;

            alphaPhiDByA.set(movingPhasei,
                             alphaDByAf * fvc::snGrad(alpha, "bounded")
                                 * mesh_.magSf());
        }
    }

    for (subCycle<volScalarField, subCycleFields> alphaSubCycle(
             alphas, nAlphaSubCycles);
         !(++alphaSubCycle).end();)
    {
        // Bounded implicit predictor phase-fractions
        PtrList<volScalarField> alphaPreds(movingPhases().size());

        // Bounded implicit predictor phase-fluxes
        PtrList<surfaceScalarField> alphaPhiPreds(movingPhases().size());

        if (alphaControls.MULESCorr)
        {
            forAll(solvePhases, solvePhasei)
            {
                phaseModel& phase = solvePhases[solvePhasei];
                volScalarField& alpha = phase;

                // Bounded implicit predictor matrix using the mean-flux only
                // to ensure boundedness and phase-consistency
                fvScalarMatrix alphaEqn(
                    (LTS ? fv::localEulerDdtScheme<scalar>(mesh_).fvmDdt(alpha)
                         : fv::EulerDdtScheme<scalar>(mesh_).fvmDdt(alpha))
                        + fv::gaussConvectionScheme<scalar>(
                              mesh_,
                              phiMoving,
                              upwind<scalar>(mesh_, phiMoving))
                              .fvmDiv(phiMoving, alpha)
                    == Sus[phase.index()] + fvm::Sp(Sps[phase.index()], alpha));

                alphaEqn.solve();

                alphaPreds.set(solveMovingPhaseIndices[solvePhasei], alpha);

                alphaPhiPreds.set(solveMovingPhaseIndices[solvePhasei],
                                  alphaEqn.flux());

                if (openPDACLogLevel(mesh_.time()) >= 2)
                {
                    Info << phase.name() << " predicted fraction, min, max = "
                         << phase.weightedAverage(mesh_.Vsc()).value() << ' '
                         << min(phase).value() << ' ' << max(phase).value() << endl;
                }
            }

            // Calculate the optional reference phase fraction and flux
            // from the sum of the other phases
            if (referencePhasePtr)
            {
                volScalarField& referenceAlpha = *referencePhasePtr;
                reconstructReferenceAlpha(referenceAlpha);

                alphaPreds.set(referenceMovingPhaseIndex, referenceAlpha);

                alphaPhiPreds.set(referenceMovingPhaseIndex, phi_);

                forAll(solvePhases, solvePhasei)
                {
                    alphaPhiPreds[referenceMovingPhaseIndex] -=
                        alphaPhiPreds[solveMovingPhaseIndices[solvePhasei]];
                }
            }

            // Cache the initial predicted phase-fluxes in the phase
            forAll(solvePhases, solvePhasei)
            {
                phaseModel& phase = solvePhases[solvePhasei];
                const label movingPhasei = solveMovingPhaseIndices[solvePhasei];

                if (alphaSubCycle.index() == 1)
                {
                    phase.alphaPhiRef() = alphaPhiPreds[movingPhasei];
                }
                else
                {
                    phase.alphaPhiRef() += alphaPhiPreds[movingPhasei];
                }
            }
        }

        // Corrector loop
        for (int acorr = 0; acorr < alphaControls.nAlphaCorr; acorr++)
        {
            // High-order transport and optional compression phase-fluxes
            PtrList<surfaceScalarField> alphaPhis(movingPhases().size());

            // Bounded phase-fluxes
            PtrList<surfaceScalarField> alphaPhiBDs(movingPhases().size());

            forAll(movingPhases(), movingPhasei)
            {
                const phaseModel& phase = movingPhases()[movingPhasei];
                const volScalarField& alpha = phase;

                alphaPhis.set
                (
                    movingPhasei,
                    surfaceScalarField::New
                    (
                        IOobject::groupName("alphaPhi", phase.name()),
                        fvc::flux
                        (
                            phase.phi()(),
                            alpha,
                            "div(phi," + alpha.name() + ')'
                        ),
                        phase.alphaPhi()().boundaryField().types()
                    )
                );

                surfaceScalarField& alphaPhi = alphaPhis[movingPhasei];

                if (!cAlphas_.empty())
                {
                    forAll(phases(), phasei)
                    {
                        const phaseModel& phase2 = phases()[phasei];
                        const volScalarField& alpha2 = phase2;

                        if (&phase2 == &phase) continue;

                        cAlphaTable::const_iterator cAlpha(
                            cAlphas_.find(phaseInterface(phase, phase2)));

                        if (cAlpha != cAlphas_.end())
                        {
                            const surfaceScalarField phir(phase.phi()
                                                          - phase2.phi());

                            const surfaceScalarField phic(
                                (mag(phi_) + mag(phir)) / mesh_.magSf());

                            const surfaceScalarField phirc(
                                min(cAlpha() * phic, max(phic))
                                * nHatf(alpha, alpha2));

                            const word phirScheme("div(phir," + alpha2.name()
                                                  + ',' + alpha.name() + ')');

                            alphaPhi += fvc::flux(
                                -fvc::flux(-phirc, alpha2, phirScheme),
                                alpha,
                                phirScheme);
                        }
                    }
                }

                // Add the optional phase-pressure diffusion flux
                if (alphaPhiDByA.set(movingPhasei))
                {
                    alphaPhi += alphaPhiDByA[movingPhasei];
                }

                // Correct the inflow and outflow boundary conditions
                // of the phase flux
                phase.correctInflowOutflow(alphaPhi);

                // Construct the optional bounded phase-flux
                if (boundedPredictor)
                {
                    alphaPhiBDs.set
                    (
                        movingPhasei,
                        surfaceScalarField::New
                        (
                            IOobject::groupName("alphaPhiBD", phase.name()),
                            upwind<scalar>(mesh_, phase.phi()()).flux(alpha),
                            phase.alphaPhi()().boundaryField().types()
                        )
                    );

                    const surfaceScalarField::Boundary& alphaPhiBf =
                        alphaPhi.boundaryField();

                    surfaceScalarField::Boundary& alphaPhiBDBf =
                        alphaPhiBDs[movingPhasei].boundaryFieldRef();

                    // For non-coupled boundaries
                    // set the bounded flux to the high-order flux
                    forAll(alphaPhiBDBf, patchi)
                    {
                        fvsPatchScalarField& alphaPhiBDPf =
                            alphaPhiBDBf[patchi];

                        if (!alphaPhiBDPf.coupled())
                        {
                            alphaPhiBDPf = alphaPhiBf[patchi];
                        }
                    }
                }
            }


            if (alphaControls.MULESCorr)
            {
                // Set local reference to the bounded or high-order phase-fluxes
                PtrList<surfaceScalarField>& alphaPhiCorrs =
                    boundedPredictor ? alphaPhiBDs : alphaPhis;

                forAll(movingPhases(), movingPhasei)
                {
                    const phaseModel& phase = movingPhases()[movingPhasei];
                    const volScalarField& alpha = phase;

                    // Calculate the phase-flux correction
                    // with respect to the bounded implicit prediction
                    alphaPhiCorrs[movingPhasei] ==
                        alphaPhiCorrs[movingPhasei]
                      - alphaPhiPreds[movingPhasei];

                    // Limit the phase-flux correction
                    MULES::limitCorr(boundedPredictor ? MULESBD
                                                      : alphaControls.MULES,
                                     geometricOneField(),
                                     alpha,
                                     alphaPhiPreds[movingPhasei],
                                     alphaPhiCorrs[movingPhasei],
                                     Sps[phase.index()],
                                     min(alphaVoid.primitiveField(), 1.0)(),
                                     zeroField());
                }

                // Limit the flux corrections of the phases
                // to ensure the phase fractions sum to 1
                MULES::limitSumCorr(alphasMoving, alphaPhiCorrs, phiMoving);

                // Correct the phase-fractions from the phase-flux corrections
                forAll(solvePhases, solvePhasei)
                {
                    phaseModel& phase = solvePhases[solvePhasei];
                    volScalarField& alpha = phase;
                    const label movingPhasei =
                        solveMovingPhaseIndices[solvePhasei];

                    const surfaceScalarField& alphaPhiCorr =
                        alphaPhiCorrs[movingPhasei];

                    MULES::correct(geometricOneField(),
                                   alpha,
                                   alphaPhiCorr,
                                   Sps[phase.index()]);
                }
            }
            else
            {
                forAll(movingPhases(), movingPhasei)
                {
                    const phaseModel& phase = movingPhases()[movingPhasei];
                    const volScalarField& alpha = phase;

                    MULES::limit(boundedPredictor ? MULESBD
                                                  : alphaControls.MULES,
                                 geometricOneField(),
                                 alpha,
                                 phiMoving,
                                 boundedPredictor ? alphaPhiBDs[movingPhasei]
                                                  : alphaPhis[movingPhasei],
                                 Sps[phase.index()],
                                 Sus[phase.index()],
                                 min(alphaVoid.primitiveField(), 1.0)(),
                                 zeroField(),
                                 false);
                }


                // Limit the flux of the phases
                // to ensure the phase fractions sum to 1
                limitPhaseFluxSum(boundedPredictor ? alphaPhiBDs : alphaPhis);


                forAll(solvePhases, solvePhasei)
                {
                    phaseModel& phase = solvePhases[solvePhasei];
                    volScalarField& alpha = phase;

                    const surfaceScalarField& alphaPhi =
                        (boundedPredictor
                             ? alphaPhiBDs
                             : alphaPhis)[solveMovingPhaseIndices[solvePhasei]];

                    MULES::explicitSolve(geometricOneField(),
                                         alpha,
                                         alphaPhi,
                                         Sps[phase.index()],
                                         Sus[phase.index()]);
                }
            }


            // Update the phase-fraction of the reference phase
            if (referencePhasePtr)
            {
                volScalarField& referenceAlpha = *referencePhasePtr;
                reconstructReferenceAlpha(referenceAlpha);
            }


            if (boundedPredictor)
            {
                // Limit the high-order phase-fluxes
                // to ensure the phase fractions sum to 1
                limitPhaseFluxSum(alphaPhis);

                // Calculate the phase-flux corrections
                // with respect to the current prediction
                if (alphaControls.MULESCorr)
                {
                    forAll(movingPhases(), movingPhasei)
                    {
                        alphaPhis[movingPhasei] -=
                            (alphaPhiPreds[movingPhasei]
                             + alphaPhiBDs[movingPhasei]);
                    }
                }
                else
                {
                    forAll(movingPhases(), movingPhasei)
                    {
                        alphaPhis[movingPhasei] -= alphaPhiBDs[movingPhasei];
                    }
                }

                // Limit the phase-flux corrections
                forAll(movingPhases(), movingPhasei)
                {
                    const phaseModel& phase = movingPhases()[movingPhasei];
                    const volScalarField& alpha = phase;

                    MULES::limitCorr(alphaControls.MULES,
                                     geometricOneField(),
                                     alpha,
                                     alphaControls.MULESCorr
                                         ? alphaPhiPreds[movingPhasei]
                                         : alphaPhiBDs[movingPhasei],
                                     alphaPhis[movingPhasei],
                                     Sps[phase.index()],
                                     min(alphaVoid.primitiveField(), 1.0)(),
                                     zeroField());
                }

                // Limit the flux corrections of the phases
                // to ensure the phase fractions sum to 1
                MULES::limitSumCorr(alphasMoving, alphaPhis, phiMoving);


                // Correct the phase-fractions from the phase-flux corrections
                forAll(solvePhases, solvePhasei)
                {
                    phaseModel& phase = solvePhases[solvePhasei];
                    volScalarField& alpha = phase;

                    const surfaceScalarField& alphaPhi =
                        alphaPhis[solveMovingPhaseIndices[solvePhasei]];

                    MULES::correct(geometricOneField(),
                                   alpha,
                                   alphaPhi,
                                   Sps[phase.index()]);
                }
            }


            auditSum("beforeImplicit");
            // Add the optional implicit phase pressure contribution
            if (implicitPhasePressure() && rAs.size())
            {
                // Cache the phase-pressure diffusion coefficient
                const surfaceScalarField alphaDByAf(mts.alphaDByAf(rAs));

                // Add the implicit phase-pressure diffusion contribution
                // to the phase-fractions and phase-fluxes
                forAll(solvePhases, solvePhasei)
                {
                    phaseModel& phase = solvePhases[solvePhasei];
                    volScalarField& alpha = phase;

                    fvScalarMatrix alphaEqn(
                        fvm::ddt(alpha) - fvc::ddt(alpha)
                        - fvm::laplacian(alphaDByAf, alpha, "bounded"));

                    alphaEqn.solve(
                        mesh_.solution().solverDict("alpha").optionalSubDict(
                            "phasePressure"));

                    alphaPhis[solveMovingPhaseIndices[solvePhasei]] +=
                        alphaEqn.flux();
                }
            }

            auditSum("beforeClip");

            // Report the phase fractions and the phase fraction sum
            forAll(solvePhases, solvePhasei)
            {
                const phaseModel& phase = solvePhases[solvePhasei];

                if (openPDACLogLevel(mesh_.time()) >= 2)
                {
                    Info << phase.name() << " fraction: avg, min, max = "
                         << phase.weightedAverage(mesh_.Vsc()).value() << ' '
                         << min(phase).value() << ' ' << max(phase).value() << endl;
                }
            }

            // Calculate the reference phase-fraction from the other phases
            // or re-scale all the phase fractions to sum to alphaVoid exactly.
            if (referencePhasePtr)
            {
                volScalarField& referenceAlpha = *referencePhasePtr;
                reconstructReferenceAlpha(referenceAlpha);
            }
            else
            {
                volScalarField::Internal sumAlphaMoving(
                    IOobject("sumAlphaMoving", mesh_.time().name(), mesh_),
                    mesh_,
                    dimensionedScalar(dimless, 0));

                // Added clip before normalization
                forAll(solvePhases, solvePhasei)
                {
                    phaseModel& phase = solvePhases[solvePhasei];
                    volScalarField& alpha = phase;
                    if (alphaControls.clip)
                    {
                        // Clip the phase-fractions between 0 and alphaMax
                        alpha.maxMin(0, 1);
                    }
                }

                forAll(movingPhases(), movingPhasei)
                {
                    sumAlphaMoving += movingPhases()[movingPhasei];
                }

                if (openPDACLogLevel(mesh_.time()) >= 2)
                {
                    Info << "Phase-sum volume fraction: avg, min, max = "
                         << (sumAlphaMoving + 1 - alphaVoid())()
                                .weightedAverage(mesh_.Vsc())
                                .value()
                         << ' ' << min(sumAlphaMoving + 1 - alphaVoid()).value()
                         << ' ' << max(sumAlphaMoving + 1 - alphaVoid()).value()
                         << endl;
                }

                if (alphaControls.clip)
                {
                    // Scale moving phase-fractions to sum to alphaVoid
                    forAll(movingPhases(), movingPhasei)
                    {
                        movingPhases()[movingPhasei].internalFieldRef() *=
                            alphaVoid() / sumAlphaMoving;
                    }
                }
            }

            if (alphaControls.MULESCorr)
            {
                // For the semi-implicit algorithm relax the phase-fractions
                // and the phase-flux accumulation
                if (boundedPredictor)
                {
                    forAll(movingPhases(), movingPhasei)
                    {
                        phaseModel& phase = movingPhases()[movingPhasei];
                        volScalarField& alpha = phase;

                        alpha += (1 - alphaControls.MULESCorrRelax)
                               * (alphaPreds[movingPhasei] - alpha);

                        alphaPreds[movingPhasei] = alpha;

                        const surfaceScalarField alphaPhiInc(
                            alphaControls.MULESCorrRelax
                            * (alphaPhiBDs[movingPhasei]
                               + alphaPhis[movingPhasei]));
                        phase.alphaPhiRef() += alphaPhiInc;
                        alphaPhiPreds[movingPhasei] += alphaPhiInc;
                    }
                }
                else
                {
                    forAll(movingPhases(), movingPhasei)
                    {
                        phaseModel& phase = movingPhases()[movingPhasei];
                        volScalarField& alpha = phase;

                        alpha += alphaControls.MULESCorrRelax
                               * (alphaPreds[movingPhasei] - alpha);

                        alphaPreds[movingPhasei] = alpha;

                        const surfaceScalarField alphaPhiInc(
                            alphaControls.MULESCorrRelax
                            * alphaPhis[movingPhasei]);
                        phase.alphaPhiRef() += alphaPhiInc;
                        alphaPhiPreds[movingPhasei] += alphaPhiInc;
                    }
                }
            }
            else if (acorr == alphaControls.nAlphaCorr - 1)
            {
                // Accumulate the phase-fluxes
                if (boundedPredictor)
                {
                    forAll(movingPhases(), movingPhasei)
                    {
                        phaseModel& phase = movingPhases()[movingPhasei];

                        if (alphaSubCycle.index() == 1)
                        {
                            phase.alphaPhiRef() = alphaPhiBDs[movingPhasei];
                            phase.alphaPhiRef() += alphaPhis[movingPhasei];
                        }
                        else
                        {
                            phase.alphaPhiRef() += alphaPhiBDs[movingPhasei];
                            phase.alphaPhiRef() += alphaPhis[movingPhasei];
                        }
                    }
                }
                else
                {
                    forAll(movingPhases(), movingPhasei)
                    {
                        phaseModel& phase = movingPhases()[movingPhasei];

                        if (alphaSubCycle.index() == 1)
                        {
                            phase.alphaPhiRef() = alphaPhis[movingPhasei];
                        }
                        else
                        {
                            phase.alphaPhiRef() += alphaPhis[movingPhasei];
                        }
                    }
                }
            }
        }
    }

    if (nAlphaSubCycles > 1)
    {
        forAll(solvePhases, solvePhasei)
        {
            solvePhases[solvePhasei].alphaPhiRef() /= nAlphaSubCycles;
        }
    }

    // Packing enters constitutive laws. Do not rescale transported solids.
    forAll(solvePhases, solvePhasei)
    {
        phaseModel& phase = solvePhases[solvePhasei];
        volScalarField& alpha = phase;

        phase.alphaRhoPhiRef() =
            fvc::interpolate(phase.rho()) * phase.alphaPhi();


        if (alphaControls.clip)
        {
            // Only enforce positivity here.
            alpha.max(0);

            if (stationaryPhases().size())
            {
                alpha = min(alpha, alphaVoid);
            }

            if (openPDACLogLevel(mesh_.time()) >= 2)
            {
                Info << phase.name() << " after clip fraction: avg, min, max = "
                     << phase.weightedAverage(mesh_.Vsc()).value() << ' '
                     << min(phase).value() << ' ' << max(phase).value() << endl;
            }
        }
    }

    // Calculate the optional reference phase fraction and flux
    // from the sum of the other phases
    if (referencePhasePtr)
    {
        phaseModel& referencePhase = *referencePhasePtr;

        referencePhase.alphaPhiRef() = phi_;

        forAll(solvePhases, solvePhasei)
        {
            referencePhase.alphaPhiRef() -= solvePhases[solvePhasei].alphaPhi();
        }

        referencePhase.alphaRhoPhiRef() =
            fvc::interpolate(referencePhase.rho()) * referencePhase.alphaPhi();

        volScalarField& referenceAlpha = referencePhase;
        reconstructReferenceAlpha(referenceAlpha);
    }

    // ADDED 20260602
    // Synchronise phase fractions after the alpha/MULES solve.
    // This is required in parallel because subsequent momentum/pressure
    // corrections use the coupled/processor patch values of the phase fields.
    forAll(phases(), phasei)
    {
        phases()[phasei].correctBoundaryConditions();
    }
    // END ADDED 20260602
    auditSum("exit");
}


// ************************************************************************* //
