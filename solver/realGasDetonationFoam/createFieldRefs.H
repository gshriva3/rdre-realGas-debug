psiReactionThermo& thermo = pThermo();

Info<< "DEBUG R1: enter createFieldRefs.H" << endl;

Info<< "DEBUG R2: before thermo.he()" << endl;
volScalarField& e = thermo.he();
Info<< "DEBUG R3: after thermo.he()" << endl;

Info<< "DEBUG R4: before thermo.p()" << endl;
volScalarField& p = thermo.p();
Info<< "DEBUG R5: after thermo.p()" << endl;

Info<< "DEBUG R6: before thermo.T()" << endl;
const volScalarField& T = thermo.T();
Info<< "DEBUG R7: after thermo.T()" << endl;

Info<< "DEBUG R8: before thermo.psi()" << endl;
const volScalarField& psi = thermo.psi();
Info<< "DEBUG R9: after thermo.psi()" << endl;

Info<< "DEBUG R10: before thermo.composition()" << endl;
basicSpecieMixture& composition = thermo.composition();
Info<< "DEBUG R11: after thermo.composition()" << endl;

Info<< "DEBUG R12: before composition.Y()" << endl;
PtrList<volScalarField>& Y = composition.Y();
Info<< "DEBUG R13: after composition.Y(), Y.size() = " << Y.size() << endl;

const label inertIndex = inertIndex0;
Info<< "DEBUG R14: inertIndex = " << inertIndex << endl;
