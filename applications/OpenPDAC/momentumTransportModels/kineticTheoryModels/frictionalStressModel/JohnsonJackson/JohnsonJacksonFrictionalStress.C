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

// The mixture law supplies the total frictional pressure. The base
// model partitions it by class before the momentum update.
Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::
    totalPressure(const volScalarField& solids,
                  const dimensionedScalar& alphaMinFriction,
                  const volScalarField& packing) const
{
    const volScalarField excess(max(solids - alphaMinFriction, scalar(0)));
    const volScalarField gap(max(packing - solids, alphaDeltaMin_));
    return Fr_ * pow(excess, eta_) / pow(gap, p_);
}


Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::
    totalPressureSlope(const volScalarField& solids,
                       const dimensionedScalar& alphaMinFriction,
                       const volScalarField& packing) const
{
    const volScalarField excess(max(solids - alphaMinFriction, scalar(0)));
    const volScalarField gap(max(packing - solids, alphaDeltaMin_));
    return Fr_ / pow(gap, p_)
         * (eta_ * pos(excess) * pow(excess + neg0(excess), eta_ - 1)
            + p_ * pow(excess, eta_) * pos(packing - solids - alphaDeltaMin_)
                  / gap);
}


Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJackson::nu(
    const phaseModel& phase,
    const phaseModel& continuousPhase,
    const dimensionedScalar& alphaMinFriction,
    const volScalarField& alphasMax,
    const volScalarField& pf,
    const volScalarField& rho,
    const volSymmTensorField& D,
    const volScalarField& nuLimit) const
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
