#ifndef OpenPDAC_HuilinGidaspow_H
#define OpenPDAC_HuilinGidaspow_H
#include "volFields.H"
#include "mathematicalConstants.H"
namespace Foam
{
namespace dragModels
{
    // One voidage weight for both particle shapes and every dispersed phase.
    inline tmp<volScalarField> wenYuWeight(const volScalarField& gas)
    {
        return 0.5 + atan(262.5*(gas - 0.8))/constant::mathematical::pi;
    }
}
}
#endif
