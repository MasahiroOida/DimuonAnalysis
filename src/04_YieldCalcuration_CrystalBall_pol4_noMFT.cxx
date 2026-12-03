#include "04_YieldCalcuration_CrystalBall_pol4.cxx"

void YieldCalcuration_CrystalBall_pol4_noMFT(TFile *inputFitResult)
{
    SetYieldCrystalBallPol4InclusivePtRange(0.3, 10.0);
    SetYieldCrystalBallPol4PerEventSpectraEnabled(true);
    SetYieldCrystalBallPol4OutputFileName("Yield_Results_CrystalBall_pol4_noMFT.root");
    YieldCalcuration_CrystalBall_pol4(inputFitResult);
}
