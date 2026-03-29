/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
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

Application
    detonationNSFoam

Description
    Density-based compressible reactive flow solver for Euler equations

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "psiReactionThermo.H"
#include "CombustionModel.H"
#include "turbulentFluidThermoModel.H"
#include "directionInterpolate.H"
#include "fvcSmooth.H"
#include "fluxScheme.H"
#include "fvOptions.H"
#include "localEulerDdtScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define NO_CONTROL
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "createFields.H"

    turbulence->validate();
    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        Info<< "P" << Pstream::myProcNo() << " LOOP1 before magGradrho" << endl;
        magGradrho = mag(fvc::grad(rho));
        magGradrho.correctBoundaryConditions();
        Info<< "P" << Pstream::myProcNo() << " LOOP2 after magGradrho" << endl;

        Info<< "P" << Pstream::myProcNo() << " LOOP3 before mesh.update" << endl;
        bool meshChanged = mesh.update();
        Info<< "P" << Pstream::myProcNo()
            << " LOOP4 after mesh.update, meshChanged=" << meshChanged << endl;

        if (meshChanged)
        {
            Info<< "P" << Pstream::myProcNo()
                << " LOOP4a writing thermo/species after AMR" << endl;

            psiReactionThermo& thermoOld = pThermo();

            thermoOld.p().write();
            thermoOld.T().write();

            {
                basicSpecieMixture& compositionOld = thermoOld.composition();
                PtrList<volScalarField>& YOld = compositionOld.Y();

                forAll(YOld, i)
                {
                    YOld[i].write();
                }
            }

            Info<< "P" << Pstream::myProcNo()
                << " LOOP4b rebuilding thermo after AMR" << endl;

            pThermo = psiReactionThermo::New(mesh);

            {
                psiReactionThermo& thermoNew = pThermo();
                basicSpecieMixture& compositionNew = thermoNew.composition();
                PtrList<volScalarField>& YNew = compositionNew.Y();

                forAll(YNew, i)
                {
                    YNew[i].writeOpt() = IOobject::AUTO_WRITE;
                }
            }

            Info<< "P" << Pstream::myProcNo()
                << " LOOP4c rebuilt thermo after AMR" << endl;
        }

        Info<< "P" << Pstream::myProcNo() << " LOOP5 before createFieldRefs" << endl;
        #include "createFieldRefs.H"
        Info<< "P" << Pstream::myProcNo() << " LOOP6 after createFieldRefs" << endl;

        if (meshChanged)
        {
            Info<< "P" << Pstream::myProcNo()
                << " LOOP6a rebuilding models after AMR" << endl;

            turbulence = compressible::turbulenceModel::New(rho, U, phi, thermo);
            reaction = CombustionModel<psiReactionThermo>::New(thermo, turbulence());
            fluxSchemeFields = Foam::fluxScheme::New(mesh);

            Info<< "P" << Pstream::myProcNo()
                << " LOOP6b rebuilt models after AMR" << endl;
        }

        Info<< "P" << Pstream::myProcNo() << " LOOP7 before calculateDt" << endl;
        #include "calculateDt.H"
        Info<< "P" << Pstream::myProcNo() << " LOOP8 after calculateDt" << endl;

        Info<< "P" << Pstream::myProcNo() << " LOOP9 before detoCellular" << endl;
        #include "detoCellular.H"
        Info<< "P" << Pstream::myProcNo() << " LOOP10 after detoCellular" << endl;

        Info<< "P" << Pstream::myProcNo() << " LOOP11 before muEff" << endl;
        volScalarField muEff("muEff", turbulence->muEff());
        volTensorField tauMC("tauMC", muEff*dev2(Foam::T(fvc::grad(U))));
        Info<< "P" << Pstream::myProcNo() << " LOOP12 after muEff" << endl;

        Info<< "P" << Pstream::myProcNo() << " LOOP13 before flux update" << endl;
        fluxSchemeFields->update(rho, U, e, p, c, phi, rhoPhi, rhoUPhi, rhoEPhi);
        Info<< "P" << Pstream::myProcNo() << " LOOP14 after flux update" << endl;

        #include "rhoEqn.H"
        #include "rhoUEqn.H"

        Info<< "P" << Pstream::myProcNo() << " LOOP15 before species refs" << endl;

        // composition, Y and inertIndex are rebuilt in createFieldRefs.H
        // so do not redeclare them here.

        Info<< "P" << Pstream::myProcNo() << " LOOP16 after species refs" << endl;

        Info<< "P" << Pstream::myProcNo() << " LOOP17 before fieldTable" << endl;
        multivariateSurfaceInterpolationScheme<scalar>::fieldTable fields;
        forAll(Y, i)
        {
            fields.add(Y[i]);
        }
        fields.add(e);
        Info<< "P" << Pstream::myProcNo() << " LOOP18 after fieldTable" << endl;

        #include "rhoYEqn.H"
        #include "rhoEEqn.H"

        turbulence->correct();
        runTime.write();
    }

    Info<< "End" << endl;
    return 0;
}
