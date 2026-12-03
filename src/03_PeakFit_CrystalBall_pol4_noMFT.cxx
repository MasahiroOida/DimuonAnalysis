#include "03_PeakFit_CrystalBall_pol4.cxx"

void PeakFit_CrystalBall_pol4_noMFT(TFile *inputSig)
{
    // MCH-MID track mass-resolution hypothesis for both resonances: 30 MeV/c^2.
    SetPeakFitCrystalBallPol4SigmaSeeds(0.030, 0.030);
    SetPeakFitCrystalBallPol4OutputFileName("PeakFit_CrystalBall_pol4_noMFT_Results.root");
    PeakFit_CrystalBall_pol4(inputSig);
}
