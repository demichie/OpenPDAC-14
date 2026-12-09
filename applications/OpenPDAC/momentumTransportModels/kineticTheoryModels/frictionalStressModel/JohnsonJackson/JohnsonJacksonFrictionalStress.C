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

\*---------------------------------------------------------------------------*/

#include "JohnsonJacksonFrictionalStress.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"
#include "phaseSystem.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace kineticTheoryModels
{
namespace frictionalStressModels
{
defineTypeNameAndDebug(JohnsonJackson, 0);

addToRunTimeSelectionTable(frictionalStressModel, JohnsonJackson, dictionary);
}
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::
    readCoeffs(const dictionary& coeffDict)
{
    Fr_.read(coeffDict);
    eta_.read(coeffDict);
    p_.read(coeffDict);

    phi_.read(coeffDict);
    phi_ *= constant::mathematical::pi / 180.0;

    alphaDeltaMin_.read(coeffDict);

    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::
    JohnsonJackson(const dictionary& coeffDict)
: frictionalStressModel(coeffDict),
  Fr_("Fr", dimensionSet(1, -1, -2, 0, 0), coeffDict),
  eta_("eta", dimless, coeffDict), p_("p", dimless, coeffDict),
  phi_("phi", dimless, coeffDict),
  alphaDeltaMin_("alphaDeltaMin", dimless, coeffDict)
{
    phi_ *= constant::mathematical::pi / 180.0;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::
    ~JohnsonJackson()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// -------------------------------------------------------------------------
// Split-invariance correction for Johnson-Jackson frictional pressure
//
// Original behaviour:
//   The frictional pressure law was evaluated from the total solid volume
//   fraction alphaTot and the same pf value was returned for every solid phase.
//
// Problem:
//   If one solid phase is artificially split into two identical phases,
//   each phase receives the same total frictional pressure contribution,
//   so the sum of the per-phase contributions is no longer consistent with
//   the single-phase case.
//
// Correction introduced here:
//   pf_s = (alpha_s / alphaTot) * pfTot(alphaTot)
//
// Rationale:
//   This preserves the original model in the single-solid-phase limit
//   (alpha_s = alphaTot), while distributing the total frictional pressure
//   consistently among identical solid phases in split-phase simulations.
//
// Momentum uses the full face-normal gradient of the partitioned pressure.
// The local derivative returned below contributes to pPrime() for the
// optional implicit phase-pressure correction of the volume fractions.
// -------------------------------------------------------------------------

Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::
    frictionalPressure(const phaseModel& phase,
                       const phaseModel& continuousPhase,
                       const dimensionedScalar& alphaMinFriction,
                       const volScalarField& alphasMax) const
{
    // alpha    = volume fraction of the current solid phase "s"
    // alphaTot = total solid volume fraction
    //
    // Original behaviour:
    //   the Johnson-Jackson frictional pressure law was evaluated as a
    //   function of the total solids fraction alphaTot, and the same pf value
    //   was returned for every solid phase.
    //
    // This is not consistent with a phase-splitting test:
    //
    //   case A: one solid phase      -> pf = pfTot(alphaTot)
    //   case B: two identical phases -> pf1 = pf2 = pfTot(alphaTot)
    //
    // In case B, the sum of the per-phase frictional contributions no longer
    // matches the single-phase result.
    //
    // To restore consistency, the total frictional pressure is first computed
    // from alphaTot and then partitioned among the solid phases according to
    // their relative volume fraction:
    //
    //   pf_s = (alpha_s / alphaTot) * pfTot(alphaTot)
    //
    // This guarantees that:
    // - for a single solid phase, alpha_s = alphaTot and the original
    //   formulation is recovered exactly;
    // - for two identical split phases, each phase receives only its proper
    //   share of the total frictional pressure.
    const volScalarField& alpha = phase;
    const volScalarField alphaTot(1.0 - continuousPhase);

    // Numerical safeguard to avoid division by zero in nearly empty cells.
    const dimensionedScalar alphaTotSmall("alphaTotSmall", dimless, SMALL);
    const volScalarField alphaTotEff(max(alphaTot, alphaTotSmall));

    // Original Johnson-Jackson total frictional pressure law, evaluated
    // using the total solids fraction.
    const volScalarField alphaDiff(max(alphaTot - alphaMinFriction, scalar(0)));
    const volScalarField gap(max(alphasMax - alphaTot, alphaDeltaMin_));

    const volScalarField pfTot(Fr_ * pow(alphaDiff, eta_) / pow(gap, p_));

    // Per-species partition of the total frictional pressure.
    return (alpha / alphaTotEff) * pfTot;
}


Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::
    frictionalPressurePrime(const phaseModel& phase,
                            const phaseModel& continuousPhase,
                            const dimensionedScalar& alphaMinFriction,
                            const volScalarField& alphasMax) const
{
    // alpha    = volume fraction of the current solid phase "s"
    // alphaTot = total solid volume fraction
    const volScalarField& alpha = phase;
    const volScalarField alphaTot(1.0 - continuousPhase);

    // Numerical safeguard to avoid division by zero in alpha/alphaTot and
    // in terms involving alphaTot^2 in the denominator.
    const dimensionedScalar alphaTotSmall("alphaTotSmall", dimless, SMALL);
    const volScalarField alphaTotEff(max(alphaTot, alphaTotSmall));

    const volScalarField excess(max(alphaTot - alphaMinFriction, scalar(0)));
    const volScalarField gap(max(alphasMax - alphaTot, alphaDeltaMin_));
    const volScalarField pfTot(Fr_*pow(excess, eta_)/pow(gap, p_));

    // With x = max(alphaTot - alphaMinFriction, 0) and
    // g = max(alphasMax - alphaTot, alphaDeltaMin), pfTot = Fr*x^eta/g^p.
    // The numerator derivative is active only for x > 0. The contribution
    // from differentiating g is active only above the gap's lower bound.
    const volScalarField pfTotPrime
    (
        Fr_/pow(gap, p_)
       *(
            eta_*pos(excess)*pow(excess + neg0(excess), eta_ - 1)
          + p_*pow(excess, eta_)*pos(alphasMax - alphaTot - alphaDeltaMin_)/gap
        )
    );

    // Differentiate the partition with the other solid fractions and maximum
    // packing fixed, so d(alphaTot)/d(alpha_s) = 1. Define
    //
    //   A = max(alphaTot, SMALL), w_s = alpha_s/A,
    //   pf_s = w_s * pfTot(alphaTot).
    //
    // The product rule gives
    //
    //   d(pf_s)/d(alpha_s)
    //     = ((1 - w_s*dA/d(alpha_s))/A) * pfTot + w_s * pfTotPrime.
    //
    // dA/d(alpha_s) = 1 above the floor and 0 at or below it. Without the
    // floor, the first coefficient is (alphaTot - alpha_s)/alphaTot^2.
    //
    // The momentum force uses snGrad(pf_s), which includes changes in the
    // other solid fractions. This local partial derivative is used only
    // by the optional implicit phase-pressure correction of the fractions.
    const volScalarField fraction(alpha/alphaTotEff);
    return
        (scalar(1) - fraction*pos(alphaTot - alphaTotSmall))/alphaTotEff*pfTot
      + fraction*pfTotPrime;
}


Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::nu(
    const phaseModel& phase,
    const phaseModel& continuousPhase,
    const dimensionedScalar& alphaMinFriction,
    const volScalarField& alphasMax,
    const volScalarField& pf,
    const volScalarField& rho,
    const volSymmTensorField& D) const
{
    /*
        Johnson--Jackson frictional viscosity.

        In the MFIX-style form, the frictional viscosity is usually written from
        the frictional pressure assigned to the solid phase,

            nu_f ~ pf / rho,

        where, in the multi-solid extension used in OpenPDAC, the frictional
        pressure pf is already partitioned among the solid phases as

            pf_s = (alpha_s/alpha_s,tot) pf_tot.

        However, OpenPDAC keeps the phase volume fraction explicitly in the
        solid stress tensor. In kineticTheoryModel::divDevTau the frictional
        viscosity enters through a coefficient of the form

            alpha_s * rho_s * nu_f.

        Therefore, if the MFIX-style expression nu_f = pf_s/rho_s were used
        directly, the resulting frictional stress would contain the phase
        fraction twice:

            alpha_s * pf_s
          = alpha_s * (alpha_s/alpha_s,tot) pf_tot.

        This is not invariant when one solid phase is split into two identical
        phases.

        For consistency with the OpenPDAC stress convention, nu_f is interpreted
        here as an unweighted frictional kinematic viscosity, i.e. unweighted
        with respect to the abundance of the current solid phase. Since pf is
        already proportional to alpha_s, we remove that linear dependence by
        using pf/alpha_s. The explicit alpha_s factor in divDevTau then restores
        the correct phase contribution to the stress:

            alpha_s * rho_s * nu_f
          = alpha_s * rho_s * (pf_s/(alpha_s rho_s)) * ...
          = pf_s * ...

        Hence, summing the stresses of two identical split phases gives the
        same total frictional stress as the corresponding unsplit phase.
    */

    const volScalarField alpha(
        max(volScalarField(phase), phase.residualAlpha()));

    return volScalarField::New(
        IOobject::groupName(Foam::typedName<frictionalStressModel>("nu"),
                            phase.group()),
        dimensionedScalar(dimTime, 0.5) * pf / (rho * alpha) * sin(phi_));
}


// ************************************************************************* //
