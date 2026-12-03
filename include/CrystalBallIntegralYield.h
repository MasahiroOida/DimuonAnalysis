#ifndef CRYSTALBALLINTEGRALYIELD_H
#define CRYSTALBALLINTEGRALYIELD_H

class TFile;

inline constexpr char kIntegralYieldLikeSignFile[] = "LikeSignMethod.root";
inline constexpr char kIntegralYieldFitFile[] = "PeakFit_CrystalBall_IntegralYield.root";
inline constexpr char kIntegralCorrectedYieldDirectory[] = "corrected_yield_cb_integral_native_mass_bins";
inline constexpr char kIntegralCorrectedYieldFile[] = "CorrectedYield_CB_Integral.root";
inline constexpr double kIntegralYieldMassMin = 0.60; // GeV/c^2
inline constexpr double kIntegralYieldMassMax = 1.20; // GeV/c^2

bool PeakFit_CrystalBall_IntegralYield(TFile& input, TFile* mcProjection = nullptr,
                                      bool fixMcAlpha = false);
int WriteCorrectedYieldTTCA(const char* directory);

#endif
