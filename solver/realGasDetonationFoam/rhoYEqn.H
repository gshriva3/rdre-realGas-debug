tmp<fv::convectionScheme<scalar>> mvConvection
(
    fv::convectionScheme<scalar>::New
    (
        mesh,
        fields,
        rhoPhi,
        mesh.divScheme("div(phi,Yi_h)")
    )
);

{
    // Old version kept for reference:
    // reaction->correct();
    // Qdot = reaction->Qdot();
    // volScalarField Yt(0.0*Y[0]);
    //
    // forAll(Y, i)
    // {
    //     if (i != inertIndex && composition.active(i))
    //     {
    //         volScalarField& Yi = Y[i];
    //
    //         fvScalarMatrix YiEqn
    //         (
    //             fvm::ddt(rho, Yi)
    //           + mvConvection->fvmDiv(rhoPhi, Yi)
    //           - fvm::laplacian(turbulence->muEff(), Yi)
    //          ==
    //             reaction->R(Yi)
    //         );
    //
    //         YiEqn.relax();
    //         YiEqn.solve(mesh.solver("Yi"));
    //
    //         Yi.max(0.0);
    //         Yi.correctBoundaryConditions();
    //         Yt += Yi;
    //     }
    // }
    //
    // Y[inertIndex] = scalar(1) - Yt;
    // Y[inertIndex].max(0.0);
    // Y[inertIndex].correctBoundaryConditions();

    Info<< "P" << Pstream::myProcNo()
        << " RY0 entering rhoYEqn" << endl;

    reaction->correct();
    Qdot = reaction->Qdot();

    volScalarField Yt
    (
        IOobject
        (
            "Yt",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        0.0*Y[0]
    );

    forAll(Y, i)
    {
        // Corrected: restore composition.active(i)
        if (i != inertIndex && composition.active(i))
        {
            volScalarField& Yi = Y[i];

            Info<< "P" << Pstream::myProcNo()
                << " RY1 species i=" << i
                << " name=" << Yi.name()
                << " before YiEqn" << endl;

            fvScalarMatrix YiEqn
            (
                fvm::ddt(rho, Yi)
              + mvConvection->fvmDiv(rhoPhi, Yi)
              - fvm::laplacian(turbulence->muEff(), Yi)
             ==
                reaction->R(Yi)
            );

            YiEqn.relax();

            Info<< "P" << Pstream::myProcNo()
                << " RY2 species i=" << i
                << " name=" << Yi.name()
                << " before solve" << endl;

            YiEqn.solve(mesh.solver("Yi"));

            Info<< "P" << Pstream::myProcNo()
                << " RY3 species i=" << i
                << " name=" << Yi.name()
                << " after solve" << endl;

            Yi.max(0.0);
            Yi.correctBoundaryConditions();
            Yt += Yi;
        }
    }

    Info<< "P" << Pstream::myProcNo()
        << " RY4 before inert update" << endl;

    Y[inertIndex] = scalar(1) - Yt;
    Y[inertIndex].max(0.0);
    Y[inertIndex].correctBoundaryConditions();

    Info<< "P" << Pstream::myProcNo()
        << " RY5 leaving rhoYEqn" << endl;
}
