/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2014-2026 OpenFOAM Foundation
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

#include "wallFvPatch.H"
#include "JohnsonJacksonParticleSlipFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "kineticTheoryModel.H"
#include "radialModel.H"
#include "wallLaw.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
makePatchTypeField(fvPatchVectorField,
                   JohnsonJacksonParticleSlipFvPatchVectorField);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::JohnsonJacksonParticleSlipFvPatchVectorField::
    JohnsonJacksonParticleSlipFvPatchVectorField(
        const fvPatch& p,
        const DimensionedField<vector, fvMesh>& iF,
        const dictionary& dict)
: partialSlipFvPatchVectorField(p, iF),
  specularityCoefficient_(
      dict.lookup<scalar>("specularityCoefficient", units::fraction))
{
    if (specularityCoefficient_ < 0 || specularityCoefficient_ > 1)
    {
        FatalErrorInFunction
            << "The specularity coefficient has to be between 0 and 1"
            << abort(FatalError);
    }

    fvPatchVectorField::operator=(
        vectorField("value", iF.dimensions(), dict, p.size()));
}


Foam::JohnsonJacksonParticleSlipFvPatchVectorField::
    JohnsonJacksonParticleSlipFvPatchVectorField(
        const JohnsonJacksonParticleSlipFvPatchVectorField& ptf,
        const fvPatch& p,
        const DimensionedField<vector, fvMesh>& iF,
        const fieldMapper& mapper)
: partialSlipFvPatchVectorField(ptf, p, iF, mapper),
  specularityCoefficient_(ptf.specularityCoefficient_)
{
}


Foam::JohnsonJacksonParticleSlipFvPatchVectorField::
    JohnsonJacksonParticleSlipFvPatchVectorField(
        const JohnsonJacksonParticleSlipFvPatchVectorField& ptf,
        const DimensionedField<vector, fvMesh>& iF)
: partialSlipFvPatchVectorField(ptf, iF),
  specularityCoefficient_(ptf.specularityCoefficient_)
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::JohnsonJacksonParticleSlipFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // lookup the fluid model and the phase
    const phaseSystem& fluid =
        db().lookupObject<phaseSystem>(phaseSystem::propertiesName);

    const phaseModel& phase(fluid.phases()[internalField().group()]);

    const label patchi = patch().index();
    const auto& alpha = phase.boundaryField()[patchi];
    const auto& rho = phase.rho().boundaryField()[patchi];
    const auto& nu = patch().lookupPatchField<volScalarField, scalar>(
        IOobject::groupName("nut", phase.name()));
    const auto& theta = patch().lookupPatchField<volScalarField, scalar>(
        IOobject::groupName("Theta", phase.name()));
    const scalarField thetaCell(theta.patchInternalField());
    const tmp<volScalarField> packing = fluid.alfasMax();
    const auto& P = packing().boundaryField()[patchi];
    const auto& g =
        patch().lookupPatchField<volScalarField, scalar>(IOobject::groupName(
            Foam::typedName<RASModels::kineticTheoryModel>("gs0"),
            phase.name()));
    // gs0 is NO_READ and starts at zero on restart before the first
    // kinetic corrector. Reconstruct the initial contact from the same RDF.
    scalarField contact(g);
    if (contact.size() && min(contact) <= 0)
    {
        const auto initial =
            fluid.radial().g0(phase,
                              fluid.phases()[fluid.continuousPhaseName()],
                              fluid.alphaMinFriction(),
                              packing());
        contact = initial[phase.index()].boundaryField()[patchi];
    }
    const scalarField& delta = patch().deltaCoeffs();
    const dictionary& ctrl = db().time().controlDict();
    const scalar coeff = ctrl.lookupOrDefault<scalar>("jjWallMu", 0);
    if (coeff < 0)
        FatalErrorInFunction << "Negative jjWallMu" << exit(FatalError);
    contactActive_ = coeff > 0 && isA<wallFvPatch>(patch());
    scalar residual = 0, work = 0;
    label stick = 0, slide = 0;
    const scalarField *pf = nullptr, *nf = nullptr;
    const vectorField ui(patchInternalField()), normal(patch().nf());
    if (contactActive_)
    {
        pf = &patch().lookupPatchField<volScalarField, scalar>(
            IOobject::groupName("wallPf", phase.name()));
        nf = &patch().lookupPatchField<volScalarField, scalar>(
            IOobject::groupName("kineticTheory:nuFric", phase.name()));
        contactWork_.setSize(size());
    }
    impacts_.setSize(size());
    muK_.setSize(size());
    forAll(alpha, f)
    {
        // Stationary wall. The alpha*rho factor is already in divDevTau.
        // Match only the kinetic shear traction to collisional wall work.
        const scalar mass = max(alpha[f], scalar(0)) * rho[f];
        const scalar speed = constant::mathematical::pi * contact[f]
                           * sqrt(3 * max(thetaCell[f], scalar(0)))
                           / (6 * max(P[f], vSmall));
        impacts_[f] = mass * speed;
        muK_[f] = mass * max(nu[f], scalar(0));
        const scalar drag = specularityCoefficient_ * impacts_[f];
        if (contactActive_)
        {
            muK_[f] += mass * max((*nf)[f], scalar(0)); // total for work audit
            const scalar A = muK_[f] * delta[f],
                         Y = coeff * max((*pf)[f], scalar(0));
            const scalar s = mag(ui[f] - normal[f] * (ui[f] & normal[f]));
            valueFraction()[f] = 1 - pdacWall::ratio(s, A, drag, Y);
            const scalar v = (1 - valueFraction()[f]) * s;
            const scalar t = A * (s - v) - drag * v;
            const scalar fWall = min(A * s, Y);
            contactWork_[f] = fWall * v;
            work += patch().magSf()[f] * contactWork_[f];
            residual = max(residual, mag(t - fWall));
            if (Y > 0 && s > 0)
            {
                if (v == 0) ++stick;
                else
                    ++slide;
            }
            continue;
        }
        const scalar denom = drag + muK_[f] * delta[f];
        valueFraction()[f] = denom > 0 ? drag / denom : 0;
    }

    if (contactActive_ && ctrl.lookupOrDefault<Switch>("auditJJWall", false))
        Pout << "JJcontact " << db().time().value() << ' ' << phase.name()
             << ' ' << stick << ' ' << slide << ' ' << residual << ' ' << work
             << nl;
    partialSlipFvPatchVectorField::updateCoeffs();
}


void Foam::JohnsonJacksonParticleSlipFvPatchVectorField::write(
    Ostream& os) const
{
    fvPatchVectorField::write(os);
    writeEntry(os, "specularityCoefficient", specularityCoefficient_);
    writeEntry(os, "value", *this);
}


// ************************************************************************* //
