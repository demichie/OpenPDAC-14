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
#include "fvcDdt.H"
#include "fvmSup.H"

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::solvers::OpenPDAC::cellMomentumPredictor()
{
    if (openPDACLogLevel(mesh().time()) >= 2)
    {
        Info << "Constructing momentum equations" << endl;
    }

    forAll(movingPhases, movingPhasei)
    {
        phaseModel& phase = movingPhases_[movingPhasei];

        const volScalarField& alpha = phase;
        const volScalarField& rho = phase.rho();
        volVectorField& U = phase.URef();

        UEqns.set(phase.index(),
                  new fvVectorMatrix(phase.UEqn()
                                     == fvModels().source(alpha, rho, U)));

        if (massBalance_.valid()
            && pimple.dict().lookupOrDefault<Switch>("logMassRelaxation",
                                                     false))
        {
            Info << "massRelax " << pimpleIter << " " << phase.name()
                 << " factor " << UEqns[phase.index()].relaxationFactor()
                 << " final " << pimple.finalIter() << endl;
        }
        UEqns[phase.index()].relax();
        fvConstraints().constrain(UEqns[phase.index()]);
        U.correctBoundaryConditions();
        fvConstraints().constrain(U);
    }
}


void Foam::solvers::OpenPDAC::faceMomentumPredictor()
{
    if (openPDACLogLevel(mesh().time()) >= 2)
    {
        Info << "Constructing face momentum equations" << endl;
    }


    // Assemble the auxiliary cell diagonal only for fraction stabilization.
    if (fluid.implicitPhasePressure())
    {
        rAs.clear();
        rAs.setSize(phases.size());
    }

    forAll(movingPhases, movingPhasei)
    {
        phaseModel& phase = movingPhases_[movingPhasei];

        const volScalarField& alpha = phase;
        const volScalarField& rho = phase.rho();
        volVectorField& U = phase.URef();

        UEqns.set(phase.index(),
                  new fvVectorMatrix(phase.UfEqn()
                                     == fvModels().source(alpha, rho, U)));

        if (fluid.implicitPhasePressure())
        {
            // Only the fraction stabilizer uses this diagonal. Preserve
            // the face equation for the pressure and velocity correction.
            fvVectorMatrix aux(UEqns[phase.index()]);
            const volScalarField ce(phase.continuityError());
            const dimensionedScalar zero(ce.dimensions(), 0);
            const volScalarField change(max(-ce, zero)
                                        - max(fvc::ddt(alpha, rho) - ce, zero));
            aux += fvm::Sp(change, U);
            aux += fvm::Sp(byDt(alpha * rho), U);
            aux.relax();
            fvConstraints().constrain(aux);
            volScalarField mobilityA(aux.A());
            mobilityA +=
                byDt(max(phase.residualAlpha() - alpha, scalar(0)) * rho);
            rAs.set(phase.index(),
                    new volScalarField(IOobject::groupName("rA", phase.name()),
                                       1 / mobilityA));
        }

        if (massBalance_.valid()
            && pimple.dict().lookupOrDefault<Switch>("logMassRelaxation",
                                                     false))
        {
            Info << "massRelax " << pimpleIter << " " << phase.name()
                 << " factor " << UEqns[phase.index()].relaxationFactor()
                 << " final " << pimple.finalIter() << endl;
        }
        UEqns[phase.index()].relax();
        fvConstraints().constrain(UEqns[phase.index()]);
        U.correctBoundaryConditions();
        fvConstraints().constrain(U);
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::OpenPDAC::momentumPredictor()
{

    if (forceFinalPimpleIter_ && !pimple.finalIter())
    {
        return;
    }

    UEqns.setSize(phases.size());

    if (faceMomentum)
    {
        faceMomentumPredictor();
    }
    else
    {
        cellMomentumPredictor();
    }
}


// ************************************************************************* //
