// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef OpenPDAC_atmosphericInitialisation_H
#define OpenPDAC_atmosphericInitialisation_H

#include "phaseSystem.H"
#include "uniformDimensionedFields.H"

namespace Foam
{

//- Store the hydrostatic gas reference, then initialise static or moving air.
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
);

}
#endif
