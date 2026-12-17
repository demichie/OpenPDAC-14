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

#include "OpenPDACLog.H"
#include "wallFvPatch.H"
#include "kineticTheoryModel.H"
#include "JohnsonJacksonSchaefferFrictionalStress.H"
#include "SchaefferRate.H"
#include "mathematicalConstants.H"
#include "phaseSystem.H"
#include "radialContactRow.H"
#include "fvcDdt.H"
#include "fvcSup.H"
#include "fvcSnGrad.H"
#include "gaussGrad.H"
#include "snGradScheme.H"
#include "fvModels.H"
#include "fvConstraints.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

const Foam::phaseModel&
Foam::RASModels::kineticTheoryModel::continuousPhase() const
{
    const phaseSystem& fluid = phase_.fluid();

    if (continuousPhaseName_ == word::null)
    {
        if (fluid.movingPhases().size() != 2)
        {
            FatalIOErrorInFunction(typeDict())
                << "Continuous phase name must be specified "
                << "when there are more than two moving phases."
                << exit(FatalIOError);
        }

        forAll(fluid.movingPhases(), movingPhasei)
        {
            const phaseModel& otherPhase = fluid.movingPhases()[movingPhasei];

            if (&otherPhase != &phase_)
            {
                return otherPhase;
            }
        }
    }

    return fluid.phases()[continuousPhaseName_];
};


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::RASModels::kineticTheoryModel::kineticTheoryModel(
    const volScalarField& alpha,
    const volScalarField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const viscosity& viscosity,
    const word& type)
: eddyViscosity<RASModel<phaseCompressible::momentumTransportModel>>(
      type, alpha, rho, U, alphaRhoPhi, phi, viscosity),

  phase_(refCast<const phaseModel>(viscosity)),

  continuousPhaseName_(
      typeDict().lookupOrDefault("continuousPhase", word::null)),

  viscosityModel_(kineticTheoryModels::viscosityModel::New(typeDict())),
  conductivityModel_(kineticTheoryModels::conductivityModel::New(typeDict())),
  granularPressureModel_(
      kineticTheoryModels::granularPressureModel::New(typeDict())),
  frictionalStressModel_(
      kineticTheoryModels::frictionalStressModel::New(typeDict())),

  frictInTheta_(typeDict().lookupOrDefault("frictInTheta", false)),

  multiParticles_(typeDict().lookupOrDefault("multiParticles", false)),
  equilibrium_(typeDict().lookup("equilibrium")), e_("e", dimless, typeDict()),
  residualAlpha_("residualAlpha", dimless, typeDict()),

  maxNut_("maxNut",
          dimensionSet(0, 2, -1, 0, 0),
          typeDict().lookupOrDefault<scalar>("maxNut", 1000)),

  residualTheta_("residualTheta",
                 dimensionSet(0, 2, -2, 0, 0),
                 typeDict().lookupOrDefault<scalar>("residualTheta", 1e-6)),

  Theta_(IOobject(IOobject::groupName("Theta", phase_.name()),
                  U.time().name(),
                  U.mesh(),
                  IOobject::MUST_READ,
                  IOobject::AUTO_WRITE),
         U.mesh(),
         dimensions::kinematicStress),

  lambda_(IOobject(IOobject::groupName(typedName("lambda"), phase_.name()),
                   U.time().name(),
                   U.mesh(),
                   IOobject::NO_READ,
                   IOobject::NO_WRITE),
          U.mesh(),
          dimensionedScalar(dimensionSet(0, 2, -1, 0, 0), 0)),

  gs0_(IOobject(IOobject::groupName(typedName("gs0"), phase_.name()),
                U.time().name(),
                U.mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE),
       U.mesh(),
       dimensionedScalar(dimensionSet(0, 0, 0, 0, 0), 0)),

  sumAlphaGs0_(
      IOobject(IOobject::groupName(typedName("sumAlphaGs0"), phase_.name()),
               U.time().name(),
               U.mesh(),
               IOobject::NO_READ,
               IOobject::NO_WRITE),
      U.mesh(),
      dimensionedScalar(dimensionSet(0, 0, 0, 0, 0), 0)),

  kappa_(IOobject(IOobject::groupName(typedName("kappa"), phase_.name()),
                  U.time().name(),
                  U.mesh(),
                  IOobject::NO_READ,
                  IOobject::NO_WRITE),
         U.mesh(),
         dimensionedScalar(dimensionSet(1, -1, -1, 0, 0), 0)),

  nuFric_(IOobject(IOobject::groupName(typedName("nuFric"), phase_.name()),
                   U.time().name(),
                   U.mesh(),
                   IOobject::NO_READ,
                   IOobject::AUTO_WRITE),
          U.mesh(),
          dimensionedScalar(dimensionSet(0, 2, -1, 0, 0), 0)),

  wallPf_(IOobject(IOobject::groupName("wallPf", phase_.name()),
                   U.time().name(),
                   U.mesh(),
                   IOobject::NO_READ,
                   IOobject::NO_WRITE),
          U.mesh(),
          dimensionedScalar(dimPressure, 0)),

  nus_(IOobject(IOobject::groupName(typedName("nus"), phase_.name()),
                U.time().name(),
                U.mesh(),
                IOobject::NO_READ,
                IOobject::AUTO_WRITE),
       U.mesh(),
       dimensionedScalar(dimensionSet(0, 2, -1, 0, 0), 0)),

  pfCoeff_(IOobject(IOobject::groupName(typedName("pfCoeff"), phase_.name()),
                    U.time().name(),
                    U.mesh(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE),
           U.mesh(),
           dimensionedScalar(dimensionSet(1, -3, 0, 0, 0), 0))
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::RASModels::kineticTheoryModel::~kineticTheoryModel() {}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::RASModels::kineticTheoryModel::read()
{
    if (eddyViscosity<
            RASModel<phaseCompressible::momentumTransportModel>>::read())
    {
        const dictionary& coeffDict = this->typeDict();
        coeffDict.lookup("multiParticles") >> multiParticles_;
        coeffDict.lookup("equilibrium") >> equilibrium_;
        e_.readIfPresent(coeffDict);

        viscosityModel_->read(coeffDict);
        conductivityModel_->read(coeffDict);
        granularPressureModel_->read(coeffDict);
        frictionalStressModel_->read(coeffDict);

        return true;
    }
    else
    {
        return false;
    }
}


Foam::tmp<Foam::volScalarField> Foam::RASModels::kineticTheoryModel::k() const
{
    NotImplemented;
    return nut_;
}


Foam::tmp<Foam::volScalarField>
Foam::RASModels::kineticTheoryModel::epsilon() const
{
    NotImplemented;
    return nut_;
}


Foam::tmp<Foam::volScalarField>
Foam::RASModels::kineticTheoryModel::omega() const
{
    NotImplemented;
    return nut_;
}


Foam::tmp<Foam::volSymmTensorField>
Foam::RASModels::kineticTheoryModel::R() const
{
    return tmp<volSymmTensorField>(volSymmTensorField::New(
        IOobject::groupName("R", U_.group()),
        -alpha_ * (nut_ + nuFric_) * dev(twoSymm(fvc::grad(U_)))
            - (alpha_ * lambda_ * fvc::div(phi_)) * symmTensor::I));
}


Foam::tmp<Foam::volScalarField>
Foam::RASModels::kineticTheoryModel::granularPressurePrime(
    const phaseModel& continuousPhase, const volScalarField& alphasMax) const
{
    const phaseSystem& fluid = phase_.fluid();
    const dimensionedScalar& alphaMinFriction = fluid.alphaMinFriction();

    return Theta_
         * granularPressureModel_->granularPressureCoeffPrime(
             phase_,
             continuousPhase,
             fluid.radial().g0(
                 phase_, continuousPhase, alphaMinFriction, alphasMax),
             fluid.radial().g0prime(
                 phase_, continuousPhase, alphaMinFriction, alphasMax),
             phase_.rho(),
             e_);
}


Foam::tmp<Foam::volScalarField>
Foam::RASModels::kineticTheoryModel::kineticPressureCoefficient(
    const volScalarField& packing) const
{
    const word& law = granularPressureModel_->type();
    if (law != "Lun" && law != "SyamlalRogersOBrien")
    {
        FatalErrorInFunction << "Unsupported pressure model " << law
                             << exit(FatalError);
    }
    const radialModels::radialContactRow row(
        phase_, continuousPhase(), packing);
    const scalar ideal = law == "Lun" ? 1.0 : 0.0;
    return Theta_ * phase_.rho()
         * (ideal + 2.0 * (1.0 + e_) * row.collective());
}


Foam::tmp<Foam::volScalarField>
Foam::RASModels::kineticTheoryModel::pPrime() const
{
    const phaseSystem& fluid = phase_.fluid();
    const phaseModel& continuousPhase = this->continuousPhase();
    if (openPDACLogLevel(mesh_.time()) >= 2)
    {
        Info << "Continuous and dispersed phases: " << continuousPhase.name()
             << ", " << phase_.name() << endl;
    }
    const volScalarField alphasMax(fluid.alfasMax());

    tmp<volScalarField> tpPrime(volScalarField::New(
        IOobject::groupName("pPrime", U_.group()),
        granularPressurePrime(continuousPhase, alphasMax)
            + frictionalStressModel_->frictionalPressurePrime(
                phase_, continuousPhase, fluid.alphaMinFriction(), alphasMax)));

    volScalarField::Boundary& bpPrime = tpPrime.ref().boundaryFieldRef();

    forAll(bpPrime, patchi)
    {
        if (!bpPrime[patchi].coupled())
        {
            bpPrime[patchi] == 0;
        }
    }

    return tpPrime;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::RASModels::kineticTheoryModel::pPrimef() const
{
    return surfaceScalarField::New(IOobject::groupName("pPrimef", U_.group()),
                                   fvc::interpolate(pPrime()));
}


Foam::tmp<Foam::surfaceScalarField>
Foam::RASModels::kineticTheoryModel::phasePressureGradient() const
{
    const phaseSystem& fluid = phase_.fluid();
    const phaseModel& continuousPhase = this->continuousPhase();
    const volScalarField alphasMax(fluid.alfasMax());
    const volScalarField pf(frictionalStressModel_->frictionalPressure(
        phase_, continuousPhase, fluid.alphaMinFriction(), alphasMax));

    const fvMesh& mesh = pf.mesh();

    const volScalarField& alpha = phase_;
    const volScalarField bulkStress((alpha_ * rho_ * lambda_) * fvc::div(phi_));
    const auto normalGradient =
        [&](const volScalarField& x) -> tmp<surfaceScalarField>
    {
        return fv::snGradScheme<scalar>::snGrad(x, mesh.nonOrthDeltaCoeffs())
             + linear<vector>(mesh).dotInterpolate(
                 mesh.nonOrthCorrectionVectors(),
                 fv::gaussGrad<scalar>(mesh).calcGrad(x, "gradSolidPressure"));
    };
    tmp<surfaceScalarField> tgrad;
    const volScalarField pressure(
        pf
        + Theta_
              * granularPressureModel_->granularPressureCoeff(
                  phase_,
                  continuousPhase,
                  fluid.radial().g0(phase_,
                                    continuousPhase,
                                    fluid.alphaMinFriction(),
                                    alphasMax),
                  phase_.rho(),
                  e_));
    const volScalarField normalPressure(pressure - bulkStress);
    tgrad = normalGradient(normalPressure);

    surfaceScalarField::Boundary& gradBf = tgrad.ref().boundaryFieldRef();
    forAll(gradBf, patchi)
    {
        if (!alpha.boundaryField()[patchi].coupled())
        {
            gradBf[patchi] == 0;
        }
    }

    return tgrad;
}


void Foam::RASModels::kineticTheoryModel::faceFriction(
    const volVectorField& U,
    surfaceScalarField& mu,
    surfaceVectorField& correction) const
{
    using Law =
        kineticTheoryModels::frictionalStressModels::JohnsonJacksonSchaeffer;
    if (!isA<Law>(frictionalStressModel_())) return;

    const auto& law = refCast<const Law>(frictionalStressModel_());
    const volScalarField pf(
        law.frictionalPressure(phase_,
                               continuousPhase(),
                               phase_.fluid().alphaMinFriction(),
                               phase_.fluid().alfasMax()));
    const surfaceScalarField b(
        fvc::interpolate((0.5 * sin(law.frictionAngle())) * pf * alpha_
                         / max(alpha_, phase_.residualAlpha())));
    const surfaceScalarField cap(
        fvc::interpolate(alpha_ * rho_ * (maxNut_ - nut_)));
    const surfaceScalarField kinetic(fvc::interpolate(alpha_ * rho_ * nut_));
    const surfaceTensorField G(fvc::interpolate(fvc::grad(U)));
    const surfaceVectorField sn(fvc::snGrad(U));
    const surfaceVectorField n(mesh().nf());
    const auto apply = [&](auto& m,
                           auto& t,
                           const auto& B,
                           const auto& C,
                           const auto& k,
                           const auto& g,
                           const auto& s,
                           const auto& normal)
    {
        forAll(m, i)
        {
            // OpenFOAM stores the differentiation index first.
            const vector& a = normal[i];
            const tensor gf = g[i] + a * (s[i] - (a & g[i]));
            const symmTensor e = dev(symm(gf));
            const scalar r = schaefferRate::rate(e);
            const scalar mf =
                schaefferRate::boundedNu(B[i], r, C[i], law.gammaDot0());
            m[i] = k[i] + mf;
            t[i] = k[i] * (a & dev2(g[i].T())) + mf * (2 * (a & e) - s[i]);
        }
    };
    apply(mu.primitiveFieldRef(),
          correction.primitiveFieldRef(),
          b,
          cap,
          kinetic,
          G,
          sn,
          n);
    forAll(mu.boundaryField(), p)
    {
        if (!mesh().boundary()[p].coupled()) continue;
        apply(mu.boundaryFieldRef()[p],
              correction.boundaryFieldRef()[p],
              b.boundaryField()[p],
              cap.boundaryField()[p],
              kinetic.boundaryField()[p],
              G.boundaryField()[p],
              sn.boundaryField()[p],
              n.boundaryField()[p]);
    }
}

Foam::tmp<Foam::surfaceVectorField>
Foam::RASModels::kineticTheoryModel::devTau() const
{
    surfaceScalarField mu(fvc::interpolate(alpha_ * rho_ * (nut_ + nuFric_)));
    surfaceVectorField t(
        mu * fvc::dotInterpolate(mesh().nf(), dev2(T(fvc::grad(U_)))));
    faceFriction(U_, mu, t);
    return surfaceVectorField::New(
        IOobject::groupName("devTau", U_.group()),
        -t - mu * fvc::snGrad(U_)
            - fvc::interpolate((alpha_ * rho_ * lambda_) * fvc::div(phi_))
                  * mesh().nf());
}

Foam::tmp<Foam::fvVectorMatrix>
Foam::RASModels::kineticTheoryModel::divDevTau(volVectorField& U) const
{
    surfaceScalarField mu(fvc::interpolate(alpha_ * rho_ * (nut_ + nuFric_)));
    surfaceVectorField t(
        mu * fvc::dotInterpolate(mesh().nf(), dev2(T(fvc::grad(U)))));
    faceFriction(U, mu, t);
    return -fvc::div(mesh().magSf() * t) - fvm::laplacian(mu, U);
}


Foam::PtrList<Foam::volScalarField>
Foam::RASModels::kineticTheoryModel::updateContacts(
    const volScalarField& alphasMax_)
{
    const phaseSystem& fluid = phase_.fluid();
    const phaseModel& continuousPhase = this->continuousPhase();
    PtrList<volScalarField> g0list_ = fluid.radial().g0(
        phase_, continuousPhase, fluid.alphaMinFriction(), alphasMax_);
    gs0_ = g0list_[phase_.index()];
    sumAlphaGs0_ = 0.0 * gs0_;
    forAll(fluid.phases(), phaseIdx)
    {
        const phaseModel& phase = fluid.phases()[phaseIdx];

        if (&phase != &continuousPhase)
        {
            // Each contributor owns its concentration floor, so splitting it
            // also partitions the regularized concentration in this sum.
            const auto* kinetic = dynamic_cast<const kineticTheoryModel*>(
                phase.pressureStabilization());
            const dimensionedScalar& floor =
                kinetic ? kinetic->residualAlpha_ : phase.residualAlpha();
            sumAlphaGs0_ += max(floor, phase) * g0list_[phaseIdx];
        }
    }

    return g0list_;
}


void Foam::RASModels::kineticTheoryModel::initialiseBulkViscosity(
    const bool resume)
{
    // Reconstruct from the start fields before alpha or momentum advances.
    const volScalarField packing(phase_.fluid().alfasMax());
    updateContacts(packing);

    // Legacy cases may contain friction fields from a different closure.
    // Only resume them with matching solver history.
    if (resume)
    {
        nuFric_
            == volScalarField(IOobject(nuFric_.name(),
                                       mesh_.time().name(),
                                       mesh_,
                                       IOobject::MUST_READ,
                                       IOobject::NO_WRITE,
                                       false),
                              mesh_);
        if (mesh_.time().controlDict().lookupOrDefault<scalar>("jjWallMu", 0)
            > 0)
        {
            wallPf_ = frictionalStressModel_->frictionalPressure(
                phase_,
                continuousPhase(),
                phase_.fluid().alphaMinFriction(),
                packing);
        }
    }
    const volScalarField thetaRoot(
        sqrt(max(Theta_, dimensionedScalar(Theta_.dimensions(), 0))));
    lambda_ = (4.0 / 3.0) * phase_.d() * sumAlphaGs0_ * (1 + e_) * thetaRoot
            / sqrt(constant::mathematical::pi);
}


void Foam::RASModels::kineticTheoryModel::correct()
{
    // Local references
    volScalarField alpha(max(alpha_, scalar(0)));
    if (!equilibrium_)
    {
        // Keep the previous physical time level on the bounded local copy.
        alpha.oldTimeRef() == max(alpha_.oldTime(), scalar(0));
    }
    const phaseSystem& fluid = phase_.fluid();

    const phaseModel& continuousPhase = this->continuousPhase();
    const volScalarField& rho = phase_.rho();
    const surfaceScalarField& alphaRhoPhi = alphaRhoPhi_;
    const volVectorField& U = U_;

    tmp<volVectorField> tUc(continuousPhase.U());
    const volVectorField& Uc = tUc();

    const scalar sqrtPi = sqrt(constant::mathematical::pi);
    const dimensionedScalar ThetaSmall("ThetaSmall", Theta_.dimensions(), 1e-6);
    const dimensionedScalar ThetaSmallSqrt(sqrt(ThetaSmall));

    tmp<volScalarField> tda(phase_.d());
    const volScalarField& da = tda();

    tmp<volTensorField> tgradU(fvc::grad(U_));
    const volTensorField& gradU(tgradU());
    const volSymmTensorField D(symm(gradU));

    volScalarField alphasMax_(0.0 * phase_);

    // Calculating the radial distribution function

    alphasMax_ = phase_.fluid().alfasMax();
    auto g0list_ = updateContacts(alphasMax_);

    const volScalarField alphas(1.0 - continuousPhase);

    // Drag
    const dispersedPhaseInterface interface(phase_, continuousPhase);
    const volScalarField beta_(
        fluid.foundInterfacialModel<dragModel>(interface)
            ? fluid.lookupInterfacialModel<dragModel>(interface).K()
            : volScalarField::New("beta_",
                                  phase_.mesh(),
                                  dimensionedScalar(dragModel::dimK, 0)));

    if (!equilibrium_)
    {
        const volScalarField ThetaSqrt("sqrtTheta", sqrt(Theta_));


        // Particle viscosity (generalised for multi-particle)
        nut_ = viscosityModel_->nu(max(residualAlpha_, alpha),
                                   Theta_,
                                   ThetaSmall,
                                   gs0_,
                                   sumAlphaGs0_,
                                   beta_,
                                   rho,
                                   da,
                                   e_);

        // kinematic bulk viscosity unweighted with respect to the current phase
        // abundance but dependent on the collisional multi-solid environment
        // through sumAlphaGs0
        lambda_ =
            (4.0 / 3.0) * da * sumAlphaGs0_ * (1 + e_) * ThetaSqrt / sqrtPi;

        // Frictional pressure
        const volScalarField pf(frictionalStressModel_->frictionalPressure(
            phase_, continuousPhase, fluid.alphaMinFriction(), alphasMax_));

        // frictional contribution to the pressure-coefficient in front of Theta
        if (frictInTheta_)
        {
            pfCoeff_ = pf / (Theta_ + ThetaSmall);
        }
        else
        {
            pfCoeff_ = 0.0 * pf / (Theta_ + ThetaSmall);
        }


        // particle pressure - coefficient in front of Theta (Eq. 3.22, p. 45)
        const volScalarField PsCoeff(
            granularPressureModel_->granularPressureCoeff(
                phase_, continuousPhase, g0list_, rho, e_)
            + pfCoeff_);

        if (frictInTheta_)
        {
            // Limit viscosity
            nut_.min(maxNut_);

            const volScalarField nuLimit(maxNut_ - nut_);
            nuFric_ = min(frictionalStressModel_->nu(phase_,
                                                     continuousPhase,
                                                     fluid.alphaMinFriction(),
                                                     alphasMax_,
                                                     pf,
                                                     rho,
                                                     D,
                                                     nuLimit),
                          nuLimit);
            nus_ = nut_ + nuFric_;
        }
        else
        {
            nus_ = nut_;
        }

        // D2: deviatoric shear remains cell based. For bulk work use
        // the same phase-flux divergence as for granular pressure work.
        const volScalarField dilatation(fvc::div(phi_));
        const volScalarField stressWork(
            alpha * rho
            * (2 * nus_ * (dev(D) && D) + lambda_ * sqr(dilatation)));

        // Dissipation (Eq. 3.24, p.50)
        const volScalarField gammaCoeff(
            "gammaCoeff",
            12 * (1 - sqr(e_)) * rho * max(alpha, residualAlpha_) * sumAlphaGs0_
                * (1.0 / da) * ThetaSqrt / sqrtPi);

        // Eq. 3.25, p. 50 Js = J1 - J2
        const volScalarField J1("J1", 3 * beta_);
        const volScalarField J2("J2",
                                0.25 * sqr(beta_) * da * magSqr(U - Uc)
                                    / (max(alpha, residualAlpha_) * rho * sqrtPi
                                       * (ThetaSqrt + ThetaSmallSqrt)));

        // 'thermal' conductivity (generalised for multi-particle)
        kappa_ = conductivityModel_->kappa(max(alpha, residualAlpha_),
                                           max(residualTheta_, Theta_),
                                           gs0_,
                                           sumAlphaGs0_,
                                           beta_,
                                           rho,
                                           da,
                                           e_);

        const Foam::fvModels& fvModels(Foam::fvModels::New(mesh_));
        const Foam::fvConstraints& fvConstraints(
            Foam::fvConstraints::New(mesh_));

        // const volScalarField ktWeight(
        //     min(max(alpha / residualAlpha_, scalar(0)), scalar(1)));

        {
            // Frozen drag and slip. Differentiate the full regularised source
            // S = J2*Theta/(Theta + ThetaSmall), including J2's sqrt factor.
            const volScalarField J2Rate(J2 / (Theta_ + ThetaSmall));
            const volScalarField J2Slope(
                J2Rate
                * (ThetaSmall / (Theta_ + ThetaSmall)
                   - 0.5 * ThetaSqrt / (ThetaSqrt + ThetaSmallSqrt)));

            fvScalarMatrix ThetaEqn(
                1.5
                        * (fvm::ddt(alpha, rho, Theta_)
                           + fvm::div(alphaRhoPhi, Theta_))
                    - 0.5
                          * fvm::Sp(fvc::ddt(alpha, rho)
                                        + fvc::div(alphaRhoPhi),
                                    Theta_)
                    - fvm::laplacian(kappa_, Theta_, "laplacian(kappa,Theta)")
                == -fvm::SuSp(PsCoeff * dilatation, Theta_) + stressWork
                       + fvm::Sp(-gammaCoeff, Theta_) + fvm::Sp(-J1, Theta_)
                       + fvm::Sp(min(J2Slope, 0 * J2Rate), Theta_)
                       + (J2Rate - min(J2Slope, 0 * J2Rate)) * Theta_
                       + fvModels.source(alpha, rho, Theta_));

            ThetaEqn.relax();
            fvConstraints.constrain(ThetaEqn);
            ThetaEqn.solve();

            if (openPDACLogLevel(mesh_.time()) >= 2)
            {
                Info << phase_.name() << " theta: avg, min, max = "
                     << Theta_.weightedAverage(mesh_.Vsc()).value() << ' '
                     << min(Theta_).value() << ' ' << max(Theta_).value()
                     << endl;
            }

            fvConstraints.constrain(Theta_);
        }
    }
    else
    {
        // Equilibrium => dissipation == production
        // Eq. 4.14, p.82
        const volScalarField K1("K1", 2 * (1 + e_) * rho * gs0_);
        const volScalarField K3(
            "K3",
            0.5 * da * rho
                * ((sqrtPi / (3 * (3.0 - e_)))
                       * (1 + 0.4 * (1 + e_) * (3 * e_ - 1) * alpha * gs0_)
                   + 1.6 * alpha * gs0_ * (1 + e_) / sqrtPi));

        const volScalarField K2("K2",
                                4 * da * rho * (1 + e_) * alpha * gs0_
                                        / (3 * sqrtPi)
                                    - 2 * K3 / 3.0);

        const volScalarField K4(
            "K4", 12 * (1 - sqr(e_)) * rho * gs0_ / (da * sqrtPi));

        const volScalarField trD(
            "trD", alpha / (alpha + residualAlpha_) * fvc::div(phi_));
        const volScalarField tr2D("tr2D", sqr(trD));
        const volScalarField trD2("trD2", tr(D & D));

        const volScalarField t1("t1", K1 * alpha + rho);
        const volScalarField l1("l1", -t1 * trD);
        const volScalarField l2("l2", sqr(t1) * tr2D);
        const volScalarField l3("l3",
                                4.0 * K4 * alpha * (2 * K3 * trD2 + K2 * tr2D));

        Theta_ =
            sqr((l1 + sqrt(l2 + l3)) / (2 * max(alpha, residualAlpha_) * K4));

        kappa_ = conductivityModel_->kappa(max(alpha, residualAlpha_),
                                           max(residualTheta_, Theta_),
                                           gs0_,
                                           sumAlphaGs0_,
                                           beta_,
                                           rho,
                                           da,
                                           e_);
    }

    Theta_.max(0);
    Theta_.min(100);

    {
        const volScalarField ThetaSqrt("sqrtTheta", sqrt(Theta_));

        nut_ = viscosityModel_->nu(max(residualAlpha_, alpha),
                                   Theta_,
                                   ThetaSmall,
                                   gs0_,
                                   sumAlphaGs0_,
                                   beta_,
                                   rho,
                                   da,
                                   e_);
        lambda_ =
            (4.0 / 3.0) * da * sumAlphaGs0_ * (1 + e_) * ThetaSqrt / sqrtPi;
        // Frictional pressure
        const volScalarField pf(frictionalStressModel_->frictionalPressure(
            phase_, continuousPhase, fluid.alphaMinFriction(), alphasMax_));

        // Limit viscosity
        nut_.min(maxNut_);

        const volScalarField nuLimit(maxNut_ - nut_);
        nuFric_ = min(frictionalStressModel_->nu(phase_,
                                                 continuousPhase,
                                                 fluid.alphaMinFriction(),
                                                 alphasMax_,
                                                 pf,
                                                 rho,
                                                 D,
                                                 nuLimit),
                      nuLimit);
    }

    if (mesh_.time().controlDict().lookupOrDefault<scalar>("jjWallMu", 0) > 0)
    {
        if (equilibrium_ || frictInTheta_)
        {
            FatalErrorInFunction << "Use equilibrium off and frictInTheta off"
                                 << exit(FatalError);
        }
        wallPf_ = frictionalStressModel_->frictionalPressure(
            phase_, continuousPhase, fluid.alphaMinFriction(), alphasMax_);
        // Extrapolate the limited bulk viscosity on JJ wall patches.
        forAll(U_.boundaryField(), pi)
        {
            if (!isA<wallFvPatch>(mesh_.boundary()[pi])) continue;
            if (U_.boundaryField()[pi].type() != "JohnsonJacksonParticleSlip")
                continue;
            auto& nf = nuFric_.boundaryFieldRef()[pi];
            nf == nf.patchInternalField();
        }
    }

    if (debug)
    {
        Info << typeName << ':' << nl
             << "    max(Theta) = " << max(Theta_).value() << nl
             << "    max(nut) = " << max(nut_).value() << endl;
    }
}

//**********************************************************************//
