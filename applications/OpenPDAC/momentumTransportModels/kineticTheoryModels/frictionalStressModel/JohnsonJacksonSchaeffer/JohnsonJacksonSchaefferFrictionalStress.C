/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2016-2024 OpenFOAM Foundation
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

#include "SchaefferRate.H"
#include "JohnsonJacksonSchaefferFrictionalStress.H"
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
defineTypeNameAndDebug(JohnsonJacksonSchaeffer, 0);

addToRunTimeSelectionTable(frictionalStressModel,
                           JohnsonJacksonSchaeffer,
                           dictionary);
}
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::kineticTheoryModels::frictionalStressModels::
    JohnsonJacksonSchaeffer::readCoeffs(const dictionary& coeffDict)
{
    Fr_.read(coeffDict);
    eta_.read(coeffDict);
    p_.read(coeffDict);

    phi_.read(coeffDict);
    gammaDot0_ = schaefferRate::readGammaDot0(coeffDict);
    phi_ *= constant::mathematical::pi / 180.0;

    alphaDeltaMin_.read(coeffDict);

    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::kineticTheoryModels::frictionalStressModels::JohnsonJacksonSchaeffer::
    JohnsonJacksonSchaeffer(const dictionary& coeffDict)
: frictionalStressModel(coeffDict),
  Fr_("Fr", dimensionSet(1, -1, -2, 0, 0), coeffDict),
  eta_("eta", dimless, coeffDict), p_("p", dimless, coeffDict),
  phi_("phi", dimless, coeffDict),
  gammaDot0_(schaefferRate::readGammaDot0(coeffDict)),
  alphaDeltaMin_("alphaDeltaMin", dimless, coeffDict)
{
    phi_ *= constant::mathematical::pi / 180.0;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::kineticTheoryModels::frictionalStressModels::JohnsonJacksonSchaeffer::
    ~JohnsonJacksonSchaeffer()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// The mixture law supplies the total frictional pressure. The base
// model partitions it by class before the momentum update.
Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJacksonSchaeffer::
    totalPressure(const volScalarField& solids,
                  const dimensionedScalar& alphaMinFriction,
                  const volScalarField& packing) const
{
    const volScalarField excess(max(solids - alphaMinFriction, scalar(0)));
    const volScalarField gap(max(packing - solids, alphaDeltaMin_));
    return min(Fr_ * pow(excess, eta_) / pow(gap, p_),
               dimensionedScalar("maxPress", Fr_.dimensions(), 1e9));
}


Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJacksonSchaeffer::
    totalPressureSlope(const volScalarField& solids,
                       const dimensionedScalar& alphaMinFriction,
                       const volScalarField& packing) const
{
    const volScalarField excess(max(solids - alphaMinFriction, scalar(0)));
    const volScalarField gap(max(packing - solids, alphaDeltaMin_));
    const volScalarField rawPressure(Fr_ * pow(excess, eta_) / pow(gap, p_));
    return pos(dimensionedScalar("maxPress", Fr_.dimensions(), 1e9)
               - rawPressure)
         * Fr_ / pow(gap, p_)
         * (eta_ * pos(excess) * pow(excess + neg0(excess), eta_ - 1)
            + p_ * pow(excess, eta_) * pos(packing - solids - alphaDeltaMin_)
                  / gap);
}


Foam::tmp<Foam::volScalarField>
Foam::kineticTheoryModels::frictionalStressModels::JohnsonJacksonSchaeffer::nu(
    const phaseModel& phase,
    const phaseModel& continuousPhase,
    const dimensionedScalar& alphaMinFriction,
    const volScalarField& alphasMax,
    const volScalarField& pf,
    const volScalarField& rho,
    const volSymmTensorField& D,
    const volScalarField& nuLimit) const
{
    const volScalarField alphas(1.0 - continuousPhase);

    /*
        Johnson--Jackson frictional pressure with Schaeffer frictional
        viscosity.

        The frictional pressure pf passed to this function is the frictional
        pressure assigned to the current solid phase. In the multi-solid
        formulation used in OpenPDAC, this pressure is already partitioned as

            pf_s = (alpha_s/alpha_s,tot) pf_tot(alpha_s,tot).

        In MFIX-style formulations, the corresponding frictional viscosity is
        commonly written directly in terms of pf_s/rho_s, because the solid
        stress tensor is not multiplied by an additional phase-volume-fraction
        factor.

        In OpenPDAC, instead, the solid stress tensor keeps the phase volume
        fraction explicitly. In kineticTheoryModel::divDevTau the frictional
        viscosity enters through

            alpha_s * rho_s * nu_f.

        Therefore, using nu_f proportional to pf_s/rho_s directly would apply
        the current phase fraction twice:

            alpha_s * pf_s
          = alpha_s * (alpha_s/alpha_s,tot) pf_tot.

        This is not invariant when a solid phase is split into two identical
        phases.

        For consistency with the OpenPDAC stress convention, the viscosity
        returned here is unweighted with respect to the abundance of the current
        solid phase. Since pf_s is already proportional to alpha_s, we remove
        this linear dependence by using pf_s/alpha_s.

        The explicit alpha_s factor in divDevTau then restores the correct
        contribution to the phase stress:

            alpha_s * rho_s * nu_f
          = alpha_s * rho_s * [pf_s/(alpha_s*rho_s)] * ...
          = pf_s * ...

        Hence, for two identical split phases s1 and s2,

            stress_s1 + stress_s2

        reconstructs the stress of the corresponding unsplit phase.
    */

    const volScalarField alpha(
        max(volScalarField(phase), phase.residualAlpha()));

    tmp<volScalarField> tnu(volScalarField::New(
        IOobject::groupName(Foam::typedName<frictionalStressModel>("nu"),
                            phase.group()),
        phase.mesh(),
        dimensionedScalar(dimensionSet(0, 2, -1, 0, 0), 0)));

    volScalarField& nuf = tnu.ref();

    forAll(D, celli)
    {
        if (alphas[celli] > alphaMinFriction.value())
        {
            nuf[celli] = schaefferRate::boundedNu(
                0.5 * pf[celli] / (rho[celli] * alpha[celli])
                    * sin(phi_.value()),
                schaefferRate::rate(D[celli]),
                nuLimit[celli],
                gammaDot0_);
        }
    }

    const fvPatchList& patches = phase.mesh().boundary();
    volScalarField::Boundary& nufBf = nuf.boundaryFieldRef();

    forAll(patches, patchi)
    {
        if (!patches[patchi].coupled())
        {
            const scalarField g(
                mag(phase.U()().boundaryField()[patchi].snGrad()));
            forAll(g, facei)
            {
                const scalar a = pf.boundaryField()[patchi][facei]
                               * sin(phi_.value())
                               / (rho.boundaryField()[patchi][facei]
                                  * alpha.boundaryField()[patchi][facei]);
                nufBf[patchi][facei] = schaefferRate::boundedNu(
                    a,
                    g[facei],
                    nuLimit.boundaryField()[patchi][facei],
                    gammaDot0_);
            }
        }
    }

    // Correct coupled BCs
    nuf.correctBoundaryConditions();

    return tnu;
}


// ************************************************************************* //
