// SPDX-License-Identifier: GPL-3.0-or-later

#include "atmosphericInitialisation.H"
#include "mixedFvPatchFields.H"
#include "fvcDiv.H"
#include "fvcSnGrad.H"
#include "constrainHbyA.H"
#include "fvcLaplacian.H"
#include "fvcGrad.H"
#include "fvcFlux.H"
#include "fvcReconstruct.H"
#include "fvcVolumeIntegrate.H"
#include "fvmDiv.H"
#include "fvmDdt.H"
#include "fvcDdt.H"
#include "fvmLaplacian.H"
#include "fvmSup.H"
#include "surfaceInterpolate.H"

namespace Foam
{
namespace
{

void initialiseRest
(
    phaseSystem& fluid,
    phaseModel& gas,
    const volScalarField& p,
    volScalarField& prgh,
    const volScalarField& gh
)
{
    gas.URef() == dimensionedVector(dimVelocity, Zero);
    gas.phiRef() == dimensionedScalar(dimVolume/dimTime, 0);
    gas.alphaPhiRef() == gas.phiRef();
    gas.alphaRhoPhiRef() == dimensionedScalar(dimMass/dimTime, 0);
    fluid.phi() == gas.phiRef();
    gas.URef().correctBoundaryConditions();
    gas.correctUf();
    prgh == p - gas.rho()*gh;
}

void initialiseWind
(
    phaseSystem& fluid, volScalarField& p, volScalarField& prgh,
    const volScalarField& gh, const surfaceScalarField& ghf,
    const uniformDimensionedVectorField& g,
    const dictionary& dict
)
{
    const fvMesh& mesh = p.mesh();
    phaseModel& gas = fluid.phases()[fluid.continuousPhaseName()];
    volVectorField& u = gas.URef();
    const label top = mesh.boundary().findIndex("top");
    const label atm = mesh.boundary().findIndex("atm");
    const label n = dict.lookup<label>("iterations");
    const scalar dt = dict.lookupOrDefault<scalar>("pseudoDeltaT", 1);
    const scalar relax = dict.lookupOrDefault<scalar>("pressureRelaxation", 0.3);
    const vector wind = dict.lookupOrDefault<vector>("velocity", Zero);
    if (top < 0 || atm < 0 || n < 0 || dt <= 0 || relax <= 0 || relax > 1)
        FatalErrorInFunction << "Requires pure atmosphere, top, atm and valid controls" << exit(FatalError);

    const vector up = -g.value()/mag(g.value());
    const vectorField nt(mesh.boundary()[top].nf());
    const scalarField heights(mesh.boundary()[top].Cf() & up);
    const scalar spread = gMax(heights)-gMin(heights);
    Info<< "WIND topHeight " << gMax(heights) << " spread " << spread << endl;
    const scalar tilt = gMax(mag(nt ^ up));
    if (spread > 1e-6 || tilt > 1e-8 || u.boundaryField()[top].type() != "slip")
        FatalErrorInFunction << "Horizontal slip top required, tilt " << tilt << exit(FatalError);

    const volScalarField ph("windHydro", p);
    const volScalarField rhoH("windRhoH", gas.rho());
    volScalarField r("windRho", rhoH);
    volScalarField lambda(IOobject("windLambda", mesh.time().name(), mesh, IOobject::MUST_READ),mesh);
    volScalarField dp(IOobject("windPi", mesh.time().name(), mesh, IOobject::MUST_READ),mesh);
    mesh.schemes().setFluxRequired(lambda.name());
    mesh.schemes().setFluxRequired(dp.name());
    // Optional mapped cell and patch values on the final mesh.
    volVectorField met
    (
        IOobject("Umet", mesh.time().name(), mesh, IOobject::READ_IF_PRESENT),
        mesh, dimensionedVector(dimVelocity, wind)
    );
    const scalarField through(met.boundaryField()[atm] & mesh.boundary()[atm].Sf());
    // Support zero-wind initialisations from legacy dictionaries.
    if (!n && gMax(mag(met.primitiveField())) == 0 && gMax(mag(through)) == 0)
    {
        if (dict.lookupOrDefault<Switch>("gasEnergy", false))
            FatalErrorInFunction << "Rest control requires gasEnergy off" << exit(FatalError);
        initialiseRest(fluid, gas, p, prgh, gh);
        Info<< "WIND quiescent hydrostatic control" << endl;
        return;
    }
    if (gMax(through) <= 0 || gMin(through) >= 0)
        FatalErrorInFunction << "Need lateral inflow and outflow" << exit(FatalError);

    // Prescribed upstream flux. Downstream potential/pressure perturbation zero.
    for (volScalarField* f : {&lambda, &dp})
    {
        auto& b = refCast<mixedFvPatchScalarField>(f->boundaryFieldRef()[atm]);
        b.refValue() = 0;
        b.refGrad() = 0;
        b.valueFraction() = pos0(through);
        f->correctBoundaryConditions();
    }
    auto& ub = refCast<mixedFvPatchVectorField>(u.boundaryFieldRef()[atm]);
    ub.refValue() = met.boundaryField()[atm];
    auto constrain = [&](surfaceScalarField& flux)
    {
        forAll(mesh.boundary(), b)
        {
            if (mesh.boundary()[b].coupled()) continue;
            auto& fb = flux.boundaryFieldRef()[b];
            if (b != atm) fb = scalar(0);
            else forAll(fb, i)
                if (through[i] < 0) fb[i] = through[i]*r.boundaryField()[b][i];
        }
    };
    // Eliminate the known normal flux before solving with homogeneous Neumann.
    const surfaceScalarField raw("windRaw", fvc::interpolate(r)*fvc::flux(met));
    surfaceScalarField m("windMass", raw);
    constrain(m);
    const surfaceScalarField rhs0("windInitial", m);
    for (label k=0; k<4; ++k)
    {
        fvScalarMatrix eq(fvm::laplacian(r,lambda) == fvc::div(rhs0));
        eq.solve();
        m = rhs0 - eq.flux();
    }
    u.primitiveFieldRef() = (met - fvc::grad(lambda))().primitiveField();
    auto sync = [&]()
    {
        gas.phiRef() == m/fvc::interpolate(r);
        gas.alphaPhiRef() == gas.phiRef();
        gas.alphaRhoPhiRef() == m;
        fluid.phi() == gas.phiRef();
        u.correctBoundaryConditions();
        // Keep the patch normal velocity consistent with the conservative flux.
        auto& ua = u.boundaryFieldRef()[atm];
        const fvPatch& a = mesh.boundary()[atm];
        ua == ua + a.nf()*(gas.phiRef().boundaryField()[atm]/a.magSf() - (ua & a.nf()));
    };
    sync();
    const dimensionedScalar step(dimTime,dt);
    const bool face = mesh.solution().subDict("PIMPLE")
        .lookupOrDefault<Switch>("faceMomentum", false);
    if (dict.found("facePredictor") && dict.lookup<Switch>("facePredictor") != face)
        WarningInFunction << "Ignoring legacy facePredictor. Using PIMPLE.faceMomentum" << endl;
    const bool energy = dict.lookupOrDefault<Switch>("gasEnergy", false);
    const scalarField initialT(gas.thermo().T().primitiveField());
    const scalar thermalStep = dict.lookupOrDefault<scalar>("energyDeltaT",dt);
    if (energy && (!face || n==0 || thermalStep<=0 || gas.isothermal()
        || gas.thermo().he().name()!=IOobject::groupName("h",gas.name())
        || mesh.solution().subDict("PIMPLE").lookupOrDefault<Switch>("totalEnergy",false)))
        FatalErrorInFunction << "gasEnergy requires face predictor, positive steps, "
            << "sensible enthalpy and totalEnergy off" << exit(FatalError);
    const dimensionedScalar dtH(dimTime,thermalStep);
    if (energy)
    {
        Info<< "WIND stationary gas enthalpy, pseudo-step " << thermalStep
            << " pressureWork " << gas.thermo().dpdt() << endl;
        fluid.dpdt() = dimensionedScalar(dimPressure/dimTime,0);
    }
    const scalar volume = gSum(mesh.V());
    auto report = [&](label iter)
    {
        const volVectorField acc
        (
            (fvc::div(m,u,"div(windMass,U.gas)") + fvc::grad(dp)
           - (r-rhoH)*g - fvc::laplacian(gas.fluidThermo().mu(),u))/r
        );
        const auto& mt = m.boundaryField()[top];
        Info<< "WIND iter " << iter
            << " rmsMomentum " << sqrt(fvc::domainIntegrate(magSqr(acc)).value()/volume)
            << " maxDiv " << gMax(mag(fvc::div(m)().primitiveField()))
            << " topAbs " << gSum(mag(mt))
            << " topW " << gMax(mag(u.boundaryField()[top] & up))
            << " net " << gSum(m.boundaryField()[atm])
            << " maxU " << gMax(mag(u.primitiveField()))
            << " maxPi " << gMax(mag(dp.primitiveField())) << endl;
    };
    // Match the static-mesh faceMomentum corrector before the first
    // predictor and at hand-off. Otherwise restarting changes U at fixed phi.
    auto reconstructFaces = [&]()
    {
        u = fvc::reconstruct(gas.phiRef());
        sync();
    };
    reconstructFaces();
    report(0);
    if (n)
    {
        // Pure gas, fixed mesh, no source, no MRF. Solve for the departure
        // of p_rgh from the discrete hydrostatic reference. Keep mass flux
        // conservative with the current EOS density during each projection.
        Info<< "WIND " << (face ? "face" : "cell")
            << " predictor, iterations " << n << endl;
        const volScalarField zeroSource
        (
            IOobject("windZero", mesh.time().name(), mesh),
            mesh, dimensionedScalar(dimDensity/dimTime, 0)
        );
        volScalarField q("windQ",dp);
        mesh.schemes().setFluxRequired(q.name());
        for (label i=1; i<=n; ++i)
        {
            const volVectorField prevU("windPreviousU",u);
            const volScalarField prevP("windPreviousP",p);
            const surfaceScalarField prevPhi("windPreviousPhi",gas.phiRef());
            gas.correctContinuityError(zeroSource);
            // UfEqn is the spatial part of UEqn, with physical ddt
            // removed from both momentum and the continuity correction.
            fvVectorMatrix mom(gas.UfEqn());
            if (!face)
            {
                // In the cell scheme the pseudo-time diagonal and source
                // belong to the matrix BEFORE relaxation.
                mom += fvm::Sp(r/step,u);
                mom.source() += mesh.V()*r.primitiveField()*prevU.primitiveField()/step.value();
            }
            mom.relax();
            const surfaceScalarField rf(fvc::interpolate(r));
            volScalarField A(mom.A());
            if (face) A += r/step;
            const volVectorField H(mom.H());
            surfaceScalarField rAf(1/fvc::interpolate(A));
            const surfaceScalarField fluxH(fvc::flux(H));
            surfaceScalarField phiH(rAf*fluxH);
            if (face)
            {
                phiH = rAf*(rf*prevPhi/step + fluxH);
            }
            else
            {
                // Euler ddtCorr at the preceding pseudo-iterate. Use local
                // copies to leave physical old-time fields untouched.
                volScalarField alpha0("windAlpha",gas);
                volScalarField rho0("windDensity",r);
                volVectorField U0("windVelocity",prevU);
                surfaceScalarField phi0("windPhi",prevPhi);
                alpha0.oldTimeRef() == gas;
                rho0.oldTimeRef() == r;
                U0.oldTimeRef() == prevU;
                phi0.oldTimeRef() == prevPhi;
                phiH += rAf*(mesh.time().deltaT()/step)
                    *fvc::ddtCorr(alpha0,rho0,U0,phi0);
            }
            constrainPhiHbyA(phiH,u,prgh);
            const surfaceScalarField gravityFlux
            (
                rAf*ghf*fvc::snGrad(r-rhoH)*mesh.magSf()
            );
            phiH -= gravityFlux;
            surfaceScalarField pred("windPred",rf*phiH);
            constrain(pred);
            const volScalarField oldQ("windOldQ",q);
            for (label k=0; k<2; ++k)
            {
                fvScalarMatrix eq(fvm::laplacian(rf*rAf,q) == fvc::div(pred));
                eq.solve();
                if (k==1) m = pred - eq.flux();
            }
            if (!face)
            {
                volVectorField HbyA(H/A);
                constrainHbyA(HbyA,u,prgh);
                // Reconstruct only the pressure and gravity increments.
                u = HbyA + fvc::reconstruct((m-pred)/rf - gravityFlux);
            }
            q = relax*q + (1-relax)*oldQ;
            if (energy)
            {
                // Use the gas equation at the previous iterate, with the
                // same face flux used in UfEqn. Retain divq, pressure work
                // and the spatial continuity correction. Remove BOTH
                // physical time terms, including the one in continuityError.
                volScalarField& h = gas.thermo().he();
                const volScalarField& rhoG = gas.rho();
                const volScalarField oldT("windOldT",gas.thermo().T());
                h.correctBoundaryConditions();
                fvScalarMatrix heat
                (
                    gas.heEqn() - fvm::ddt(gas,rhoG,h)
                  + fvm::Sp(fvc::ddt(gas,rhoG),h)
                  + fvm::Sp(rhoG/dtH,h) == (rhoG/dtH)*h
                );
                heat.solve();
                gas.correctThermo();
                r = gas.rho();
                if (i==1 || i%10==0 || i==n)
                {
                    const volScalarField& T = gas.thermo().T();
                    Info<< "HEAT iter " << i
                        << " rmsDT " << sqrt(fvc::domainIntegrate(sqr(T-oldT)).value()/volume)
                        << " Tmin " << gMin(T.primitiveField())
                        << " Tmax " << gMax(T.primitiveField()) << endl;
                }
            }
            // Invert q = delta(p) - delta(rho)*gh with the configured EOS.
            for (label k=0; k<5; ++k)
            {
                p == ph + q + (r-rhoH)*gh;
                gas.correctThermo();
                r = gas.rho();
            }
            dp == p-ph;
            sync();
            if (face) reconstructFaces();
            gas.correctUf();
            if (i==1 || i%10==0 || i==n)
            {
                Info<< (face ? "FACE iter " : "CELL iter ") << i
                    << " rmsDU " << sqrt(fvc::domainIntegrate(magSqr(u-prevU)).value()/volume)
                    << " rmsDP " << sqrt(fvc::domainIntegrate(sqr(p-prevP)).value()/volume)
                    << " maxPhiChange " << gMax(mag((gas.phiRef()-prevPhi)().primitiveField()))
                    << " maxQError " << gMax(mag((dp-(r-rhoH)*gh-q)().primitiveField()))
                    << endl;
                report(i);
            }
        }
    }
    if (n && face)
    {
        reconstructFaces();
        Info<< "WIND final face reconstruction" << endl;
        report(n);
    }
    if (!energy)
    {
        const scalar change = gMax(mag(gas.thermo().T().primitiveField()-initialT));
        Info<< "WIND fixed temperature max change (K) " << change << endl;
        if (change > 1e-8)
            FatalErrorInFunction << "Thermo changed prescribed T in momentum-only mode" << exit(FatalError);
    }
    prgh == p - r*gh;
    dp.write();
    m.write();
}

} // namespace

void initialiseAtmosphere
(
    phaseSystem& fluid,
    volScalarField& p,
    volScalarField& prgh,
    const volScalarField& gh,
    const surfaceScalarField& ghf,
    const uniformDimensionedVectorField& g,
    const dictionary& settings,
    const word& mode
)
{
    const fvMesh& mesh = p.mesh();
    phaseModel& gas = fluid.phases()[fluid.continuousPhaseName()];
    gas.correctThermo();

    // Capture the pure gas before any velocity or pressure perturbation.
    const volScalarField baseP(IOobject("baseHydroP", mesh.time().name(), mesh), p);
    const volScalarField baseRho
    (
        IOobject("baseHydroRho", mesh.time().name(), mesh), gas.rho()
    );
    if (!baseP.write() || !baseRho.write())
    {
        FatalErrorInFunction << "Cannot save hydrostatic reference" << exit(FatalError);
    }

    if (mode == "wind")
    {
        initialiseWind(fluid, p, prgh, gh, ghf, g, settings);
    }
    else if (mode == "static")
    {
        initialiseRest(fluid, gas, p, prgh, gh);
    }
    else
    {
        FatalIOErrorInFunction(settings)
            << "Expected type static or wind, got " << mode << exit(FatalIOError);
    }

    if (settings.lookupOrDefault<Switch>("writeGeometry", false))
    {
        mesh.C().write();
        mesh.V().write();
    }
    gas.phiRef().write();
    gas.URef().write();
    p.write();
    prgh.write();
}

} // namespace Foam
