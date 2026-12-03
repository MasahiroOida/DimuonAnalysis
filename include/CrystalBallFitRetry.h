#ifndef CRYSTALBALLFITRETRY_H
#define CRYSTALBALLFITRETRY_H

#include <TFitResultPtr.h>
#include <TString.h>

class TF1;
class TH1;
class TTree;

inline constexpr double kCrystalBallBackgroundMassPivot = 0.95; // GeV/c^2

TString CrystalBallBackgroundFormula(int backgroundModel, double massPivot = 0.0);

struct CrystalBallFitAttempt {
    int toy = -1;
    int attempt = 0;
    int status = -1;
    int covarianceStatus = -1;
    int ndf = 0;
    unsigned int calls = 0;
    int reason = 0;
    unsigned int atLimitMask = 0;
    double chi2 = 0.0;
    double edm = 0.0;
    double backgroundMassPivot = 0.0;
    bool valid = false;

    void Bind(TTree& tree);
};

// Reason codes: 0 accepted, 1 no result, 2 nonzero status, 3 invalid,
// 4 no degrees of freedom, 5 invalid chi-square or parameters,
// 6 covariance not accurate in the multistart fit.
int CrystalBallFitRejection(const TFitResult* result, const TF1& model);

TFitResultPtr FitCrystalBallWithRetries(TH1& signal, TF1& model, const TF1* prefitSeed,
                                       int omegaOffset, TTree& diagnostics,
                                       CrystalBallFitAttempt& attempt, int& selectedAttempt,
                                       bool searchMultipleStarts = false);

// model and massPivot are updated together and use the same coordinates as the returned result.
// legacyPrefit supplies the original, uncentered limits even if model is already centered.
TFitResultPtr FitCrystalBallWithCenteredBackground(
    TH1& signal, TF1& model, const TF1& legacyPrefit, int omegaOffset, double& massPivot,
    TTree& diagnostics, CrystalBallFitAttempt& attempt, int& selectedAttempt,
    bool searchMultipleStarts = false);

#endif
