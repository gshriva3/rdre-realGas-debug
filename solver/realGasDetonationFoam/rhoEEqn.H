surfaceScalarField sigmaDotU
(
    "sigmaDotU",
    (
        fvc::interpolate(muEff)*mesh.magSf()*fvc::snGrad(U)
      + fvc::dotInterpolate(mesh.Sf(), tauMC)
    )
  & (a_pos*U_pos + a_neg*U_neg)
);

solve
(
    fvm::ddt(rhoE)
  + fvc::div(rhoEPhi)
  - fvc::div(sigmaDotU)
);

// Old line kept for reference:
// e = rhoE/rho - 0.5*magSqr(U);
e = rhoE/rho - 0.5*magSqr(U);

e.correctBoundaryConditions();

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE1: before first thermo.correct()" << endl;
Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE1a: min/max(rho) = "
    << min(rho).value() << ", " << max(rho).value() << endl;
Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE1b: min/max(e) = "
    << min(e).value() << ", " << max(e).value() << endl;
Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE1c: min/max(U) = "
    << min(mag(U)).value() << ", " << max(mag(U)).value() << endl;

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE1d: min/max(Y inert) = "
    << min(Y[inertIndex]).value() << ", "
    << max(Y[inertIndex]).value() << endl;

thermo.correct();

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE2: after first thermo.correct()" << endl;

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE2a: before rhoE boundary update" << endl;
// Old line kept for reference:
// rhoE.boundaryFieldRef() == rho.boundaryField()*(e.boundaryField() + 0.5*magSqr(U.boundaryField()));
rhoE.boundaryFieldRef() ==
    rho.boundaryField()*(e.boundaryField() + 0.5*magSqr(U.boundaryField()));
Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE2b: after rhoE boundary update" << endl;

Pout<< "P" << Pstream::myProcNo()
    << " DEBUG EE2c0: before alphaEff" << endl;

tmp<volScalarField> tAlphaEff = turbulence->alphaEff();
volScalarField alphaEff
(
    IOobject
    (
        "alphaEffDbg",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    tAlphaEff()
);

Pout<< "P" << Pstream::myProcNo()
    << " DEBUG EE2c1: after alphaEff, min/max(alphaEff) = "
    << min(alphaEff).value() << ", " << max(alphaEff).value() << endl;

Pout<< "P" << Pstream::myProcNo()
    << " DEBUG EE2c2: before sensible-energy solve" << endl;

solve
(
    fvm::ddt(rho, e)
  - fvc::ddt(rho, e)
  - fvm::laplacian(alphaEff, e)
 == Qdot
);

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE2d: after sensible-energy solve" << endl;

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE3: before second thermo.correct()" << endl;
Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE3a: min/max(e) = "
    << min(e).value() << ", " << max(e).value() << endl;
    
Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE3b: min/max(Y inert) = "
    << min(Y[inertIndex]).value() << ", "
    << max(Y[inertIndex]).value() << endl;

thermo.correct();

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE4: after second thermo.correct()" << endl;

// Old line kept for reference:
// rhoE = rho*(e + 0.5*magSqr(U));
rhoE = rho*(e + 0.5*magSqr(U));

Info<< "P" << Pstream::myProcNo()
    << " min/max(T) = "
    << min(T).value() << ", " << max(T).value() << endl;

// Old line kept for reference:
// p.ref() = rho()/psi();
p.ref() = rho()/psi();

p.correctBoundaryConditions();

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE5: after p.correctBoundaryConditions()" << endl;

// Old line kept for reference:
// rho.boundaryFieldRef() == psi.boundaryField()*p.boundaryField();
rho.boundaryFieldRef() == psi.boundaryField()*p.boundaryField();

Info<< "P" << Pstream::myProcNo()
    << " DEBUG EE6: after rho boundary update" << endl;

Info<< "P" << Pstream::myProcNo()
    << " min/max(p) = "
    << min(p).value() << ", " << max(p).value() << endl;
