// Old structure kept for reference:
//
// #include "createRDeltaT.H"
//
// Info<< "Reading thermophysical properties\n" << endl;
// Info<< "DEBUG A: before psiReactionThermo::New(mesh)" << endl;
//
// autoPtr<psiReactionThermo> pThermo(psiReactionThermo::New(mesh));
//
// Info<< "DEBUG B: after psiReactionThermo::New(mesh)" << endl;
//
// psiReactionThermo& thermo = pThermo();
//
// Info<< "DEBUG C: before thermo.validate()" << endl;
// thermo.validate(args.executable(), "h", "e");
// Info<< "DEBUG D: after thermo.validate()" << endl;
//
// const word inertSpecie(thermo.lookup("inertSpecie"));
// Info<< "DEBUG F: inertSpecie = " << inertSpecie << endl;


#include "createRDeltaT.H"

Info<< "Reading thermophysical properties\n" << endl;
Info<< "DEBUG A: before psiReactionThermo::New(mesh)" << endl;

autoPtr<psiReactionThermo> pThermo(psiReactionThermo::New(mesh));

Info<< "DEBUG B: after psiReactionThermo::New(mesh)" << endl;

// Old persistent reference kept for reference only:
// psiReactionThermo& thermo = pThermo();

// Startup-only thermo reference.
// Do not rely on this after AMR.
psiReactionThermo& thermo0 = pThermo();

Info<< "DEBUG C: before thermo.validate()" << endl;
thermo0.validate(args.executable(), "h", "e");
Info<< "DEBUG D: after thermo.validate()" << endl;

const word inertSpecie(thermo0.lookup("inertSpecie"));
Info<< "DEBUG F: inertSpecie = " << inertSpecie << endl;


// Old startup access kept for reference only.
// This path is safe only at startup, not as a persistent reference across AMR.
// {
//     Info<< "DEBUG D1: before thermo.composition()" << endl;
//     basicSpecieMixture& composition = thermo0.composition();
//     Info<< "DEBUG D2: after thermo.composition()" << endl;
//
//     Info<< "DEBUG D3: species table = " << composition.species() << nl;
//     Info<< "DEBUG D4: species size = " << composition.species().size() << endl;
//
//     Info<< "DEBUG D5: before composition.Y()" << endl;
//     PtrList<volScalarField>& Y = composition.Y();
//     Info<< "DEBUG D6: after composition.Y()" << endl;
//
//     Info<< "DEBUG D7: Y.size() = " << Y.size() << endl;
//     forAll(Y, i)
//     {
//         Info<< "Y[" << i << "] name = " << Y[i].name() << nl;
//         Y[i].writeOpt() = IOobject::AUTO_WRITE;
//     }
//
//     Info<< "DEBUG E: after composition/Y access" << endl;
//     Info<< "composition.species() = " << composition.species() << nl;
//     Info<< "composition.species().size() = " << composition.species().size() << nl;
//     Info<< "Y.size() = " << Y.size() << endl;
//
//     if (!composition.species().found(inertSpecie))
//     {
//         FatalIOErrorIn(args.executable().c_str(), thermo0)
//             << "Inert specie " << inertSpecie
//             << " not found in available species "
//             << composition.species() << exit(FatalIOError);
//     }
//
//     Info<< "DEBUG G: inert species found" << endl;
//     Info<< "DEBUG H: composition.species() = " << composition.species() << nl;
//     Info<< "DEBUG I: composition.species().size() = "
//         << composition.species().size() << endl;
// }


// Old hard-coded species list kept for reference only.
// wordList speciesNames(9);
// speciesNames[0] = "H";
// speciesNames[1] = "H2";
// speciesNames[2] = "O";
// speciesNames[3] = "OH";
// speciesNames[4] = "H2O";
// speciesNames[5] = "O2";
// speciesNames[6] = "HO2";
// speciesNames[7] = "H2O2";
// speciesNames[8] = "N2";

// Build speciesNames from the thermo composition at startup.
// Do not keep persistent composition/Y references across AMR.
//wordList speciesNames;

//{
//    Info<< "DEBUG D1: before thermo0.composition()" << endl;
//    basicSpecieMixture& composition0 = thermo0.composition();
//    Info<< "DEBUG D2: after thermo0.composition()" << endl;

//    Info<< "DEBUG D5: before composition0.Y()" << endl;
//    PtrList<volScalarField>& Y0 = composition0.Y();
//    Info<< "DEBUG D6: after composition0.Y()" << endl;

//    speciesNames.setSize(Y0.size());

//    Info<< "DEBUG D7: Y0.size() = " << Y0.size() << endl;
//    forAll(Y0, i)
//    {
//        speciesNames[i] = Y0[i].name();
//        Y0[i].writeOpt() = IOobject::AUTO_WRITE;

//        Info<< "Y0[" << i << "] name = " << Y0[i].name() << nl;
//    }

//    if (!composition0.species().found(inertSpecie))
//    {
//        FatalIOErrorIn(args.executable().c_str(), thermo0)
//            << "Inert specie " << inertSpecie
//            << " not found in available species "
//            << composition0.species() << exit(FatalIOError);
//    }

//    Info<< "DEBUG G: inert species found" << endl;
//    Info<< "DEBUG H: composition0.species() = " << composition0.species() << nl;
//    Info<< "DEBUG I: composition0.species().size() = "
//        << composition0.species().size() << endl;
//}

// Read speciesNames from the chemistry file without requiring a FoamFile header.
wordList speciesNames;

{
    fileName chemistryFile(runTime.constant()/"chem_Li_2007");
    IFstream chemStream(chemistryFile);

    if (!chemStream.good())
    {
        FatalErrorInFunction
            << "Cannot open chemistry file: " << chemistryFile
            << exit(FatalError);
    }

    dictionary chemistryDict(chemStream);

    chemistryDict.lookup("species") >> speciesNames;

    Info<< "DEBUG D1: speciesNames read from " << chemistryFile
        << " = " << speciesNames << nl;
    Info<< "DEBUG D2: speciesNames.size() = "
        << speciesNames.size() << endl;
}

label inertIndex0 = -1;
forAll(speciesNames, i)
{
    if (speciesNames[i] == inertSpecie)
    {
        inertIndex0 = i;
        break;
    }
}

if (inertIndex0 < 0)
{
    FatalErrorInFunction
        << "Inert specie " << inertSpecie
        << " not found in speciesNames list" << exit(FatalError);
}


volScalarField maxp
(
    IOobject
    (
        "maxp",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    thermo0.rho()
);

volScalarField magGradrho
(
    IOobject
    (
        "magGradrho",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mag(fvc::grad(rho))
);

volVectorField rhoU
(
    IOobject
    (
        "rhoU",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rho*U
);

volScalarField rhoE
(
    IOobject
    (
        "rhoE",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rho*(thermo0.he() + 0.5*magSqr(U))
);

surfaceScalarField rhoPhi
(
    IOobject
    (
        "rhoPhi",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimDensity*dimVelocity*dimArea, 0.0)
);

surfaceScalarField phi
(
    IOobject
    (
        "phi",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimVelocity*dimArea, 0.0)
);

surfaceVectorField rhoUPhi
(
    IOobject
    (
        "rhoUPhi",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("0", dimDensity*sqr(dimVelocity)*dimArea, Zero)
);

surfaceScalarField rhoEPhi
(
    IOobject
    (
        "rhoEPhi",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimDensity*pow3(dimVelocity)*dimArea, 0.0)
);

surfaceScalarField pos
(
    IOobject
    (
        "pos",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("pos", dimless, 1.0)
);

surfaceScalarField neg
(
    IOobject
    (
        "neg",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("neg", dimless, -1.0)
);

volScalarField Qdot
(
    IOobject
    (
        "Qdot",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("Qdot", dimEnergy/dimVolume/dimTime, 0.0)
);

Info<< "Creating turbulence model\n" << endl;

// Old version kept for reference:
// autoPtr<compressible::turbulenceModel> turbulence
// (
//     compressible::turbulenceModel::New
//     (
//         rho,
//         U,
//         phi,
//         thermo
//     )
// );

autoPtr<compressible::turbulenceModel> turbulence
(
    compressible::turbulenceModel::New
    (
        rho,
        U,
        phi,
        pThermo()
    )
);


// Old version kept for reference:
// autoPtr<CombustionModel<psiReactionThermo>> reaction
// (
//     CombustionModel<psiReactionThermo>::New(thermo, turbulence())
// );

autoPtr<CombustionModel<psiReactionThermo>> reaction
(
    CombustionModel<psiReactionThermo>::New
    (
        pThermo(),
        turbulence()
    )
);

Info<< "Creating field kinetic energy K\n" << endl;
volScalarField K("K", 0.5*magSqr(U));

// Old persistent fieldTable kept for reference only.
// multivariateSurfaceInterpolationScheme<scalar>::fieldTable fields;
// forAll(Y, i)
// {
//     fields.add(Y[i]);
//     Y[i].writeOpt() = IOobject::AUTO_WRITE;
// }
// fields.add(thermo.he());

autoPtr<Foam::fluxScheme> fluxSchemeFields(Foam::fluxScheme::New(mesh));
