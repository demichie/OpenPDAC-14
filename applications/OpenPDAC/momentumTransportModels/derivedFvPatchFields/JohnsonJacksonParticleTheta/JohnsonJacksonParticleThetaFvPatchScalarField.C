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

#include "JohnsonJacksonParticleThetaFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "kineticTheoryModel.H"
#include "JohnsonJacksonParticleSlipFvPatchVectorField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
makePatchTypeField(fvPatchScalarField,
                   JohnsonJacksonParticleThetaFvPatchScalarField);
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::JohnsonJacksonParticleThetaFvPatchScalarField::
    JohnsonJacksonParticleThetaFvPatchScalarField(
        const fvPatch& p,
        const DimensionedField<scalar, fvMesh>& iF,
        const dictionary& dict)
: mixedFvPatchScalarField(p, iF, dict, false),
  restitutionCoefficient_(
      dict.lookup<scalar>("restitutionCoefficient", units::fraction)),
  specularityCoefficient_(
      dict.lookup<scalar>("specularityCoefficient", units::fraction))
{
    if (restitutionCoefficient_ < 0 || restitutionCoefficient_ > 1)
    {
        FatalErrorInFunction
            << "The restitution coefficient has to be between 0 and 1"
            << abort(FatalError);
    }

    if (specularityCoefficient_ < 0 || specularityCoefficient_ > 1)
    {
        FatalErrorInFunction
            << "The specularity coefficient has to be between 0 and 1"
            << abort(FatalError);
    }

    fvPatchScalarField::operator=(
        scalarField("value", iF.dimensions(), dict, p.size()));
}


Foam::JohnsonJacksonParticleThetaFvPatchScalarField::
    JohnsonJacksonParticleThetaFvPatchScalarField(
        const JohnsonJacksonParticleThetaFvPatchScalarField& ptf,
        const fvPatch& p,
        const DimensionedField<scalar, fvMesh>& iF,
        const fieldMapper& mapper)
: mixedFvPatchScalarField(ptf, p, iF, mapper),
  restitutionCoefficient_(ptf.restitutionCoefficient_),
  specularityCoefficient_(ptf.specularityCoefficient_)
{
}


Foam::JohnsonJacksonParticleThetaFvPatchScalarField::
    JohnsonJacksonParticleThetaFvPatchScalarField(
        const JohnsonJacksonParticleThetaFvPatchScalarField& ptf,
        const DimensionedField<scalar, fvMesh>& iF)
: mixedFvPatchScalarField(ptf, iF),
  restitutionCoefficient_(ptf.restitutionCoefficient_),
  specularityCoefficient_(ptf.specularityCoefficient_)
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::JohnsonJacksonParticleThetaFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // lookup the fluid model and the phase
    const phaseSystem& fluid =
        db().lookupObject<phaseSystem>(phaseSystem::propertiesName);

    const phaseModel& phase(fluid.phases()[internalField().group()]);

    const auto& U = patch().lookupPatchField<volVectorField, vector>(
        IOobject::groupName("U", phase.name()));
    const auto& slip =
        refCast<const JohnsonJacksonParticleSlipFvPatchVectorField>(U);
    if (mag(slip.specularity() - specularityCoefficient_) > small)
    {
        WarningInFunction << "Using U specularity " << slip.specularity()
                          << " instead of Theta specularity "
                          << specularityCoefficient_ << " for " << phase.name()
                          << " on " << patch().name() << endl;
        specularityCoefficient_ = slip.specularity();
    }
    const auto& kappa =
        patch().lookupPatchField<volScalarField, scalar>(IOobject::groupName(
            Foam::typedName<RASModels::kineticTheoryModel>("kappa"),
            phase.name()));
    const scalarField& delta = patch().deltaCoeffs();
    const vectorField n(patch().nf());
    const bool audit =
        db().time().controlDict().lookupOrDefault<Switch>("auditJJWall", false);
    if (!audit && input_.size()) input_.clear();
    if (audit)
    {
        input_.setSize(size());
        loss_.setSize(size());
        mechanical_.setSize(size());
        conductivity_ = kappa;
    }
    const vectorField Ui(U.patchInternalField());
    forAll(U, f)
    {
        // Freeze the same R as the velocity law. Until velocity coefficients
        // exist (field construction), leave the energy flux at zero.
        const bool ready = slip.impacts().size() == size();
        const scalar R = ready ? slip.impacts()[f] : 0;
        const vector v = U[f] - n[f] * (n[f] & U[f]);
        const scalar C = R * slip.specularity() * magSqr(v);
        const scalar H = 1.5 * R * (1 - sqr(restitutionCoefficient_));
        const scalar K = kappa[f];
        const scalar den = K * delta[f] + H;
        // Mixed condition K*dTheta/dn = C - H*Theta_wall. Avoid C/H
        // near the elastic limit by putting production in refGrad.
        valueFraction()[f] = den > 0 ? H / den : 0;
        refValue()[f] = 0;
        refGrad()[f] = K > 0 ? C / K : 0;
        if (K <= 0 && H > 0) refValue()[f] = C / H;
        if (!audit && input_.size()) input_.clear();
        if (audit)
        {
            input_[f] = C;
            loss_[f] = H;
            mechanical_[f] = ready
                               ? slip.muK()[f] * delta[f] * ((Ui[f] - U[f]) & v)
                                     - slip.contactWork(f)
                               : 0;
        }
    }

    mixedFvPatchScalarField::updateCoeffs();
}


void Foam::JohnsonJacksonParticleThetaFvPatchScalarField::evaluate(
    const Pstream::commsTypes comms)
{
    mixedFvPatchScalarField::evaluate(comms);
    if (!input_.size() || input_.size() != size()) return;
    const scalarField cell(patchInternalField());
    const scalarField& delta = patch().deltaCoeffs();
    const scalarField& area = patch().magSf();
    scalar power = 0, heat = 0, sink = 0, flux = 0, maxHeat = 0, maxWork = 0;
    forAll(cell, f)
    {
        const scalar D = loss_[f] * operator[](f);
        const scalar q =
            conductivity_[f] * delta[f] * (operator[](f) - cell[f]);
        power += area[f] * mechanical_[f];
        heat += area[f] * input_[f];
        sink += area[f] * D;
        flux += area[f] * q;
        maxHeat = max(maxHeat, mag(q + D - input_[f]));
        maxWork = max(maxWork, mag(mechanical_[f] - input_[f]));
    }
    Pout << "JJbalance " << db().time().value() << ' '
         << internalField().group() << ' ' << patch().name() << ' ' << power
         << ' ' << heat << ' ' << sink << ' ' << flux << ' ' << maxHeat << ' '
         << maxWork << endl;
}


void Foam::JohnsonJacksonParticleThetaFvPatchScalarField::write(
    Ostream& os) const
{
    fvPatchScalarField::write(os);
    writeEntry(os, "restitutionCoefficient", restitutionCoefficient_);
    writeEntry(os, "specularityCoefficient", specularityCoefficient_);
    writeEntry(os, "value", *this);
}


// ************************************************************************* //
