// include
#include <TFile.h>
#include <TList.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TObject.h>
#include <TStyle.h>
#include <TLegend.h>
#include <cmath>
#include <TH2.h>
#include <TF1.h>
#include <iostream>
#include <TKey.h>
#include <TParameter.h>
#include <TPaveText.h>
#include <TPaveStats.h>
#include <TLatex.h>
#include <TMath.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TSystem.h>
#include <TTree.h>
#include <TDecompChol.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <Math/MinimizerOptions.h>
#include <Math/PdfFuncMathCore.h>
#include <limits>
#include <string>
#include <algorithm>
#include <array>
#include <utility>
#include <vector>

#include "../include/CrystalBallFitRetry.h"
#include "../include/myAnalysis.h"

bool gPeakFitCrystalBallImageOutputEnabled = true;
double gPeakFitCrystalBallPol2PtMax = 0.75;
double gPeakFitCrystalBallOmegaSigmaSeed = 0.020;
double gPeakFitCrystalBallPhiSigmaSeed = 0.020;

constexpr double kOmegaPeakMassMin = 0.65;
constexpr double kOmegaPeakMassMax = 0.85;
constexpr double kPhiPeakMassMin = 0.925;
constexpr double kPhiPeakMassMax = 1.1;
constexpr double kBackgroundFitMassMin = 0.6;
constexpr double kBackgroundFitMassMax = 1.3;
constexpr double kPeakSigmaMin = 0.01;
constexpr double kPeakSigmaMax = 0.03;
constexpr double kExpBackgroundPositiveMin = 1.e-9;
constexpr double kExpBackgroundSlopeMax = 10.0;
constexpr double kExpBackgroundNormalizationHeadroom = 100.0;

bool IsBackgroundSideband(double mass)
{
    return (0.5 <= mass && mass < kOmegaPeakMassMin) ||
           (kOmegaPeakMassMax < mass && mass < kPhiPeakMassMin) ||
           (kPhiPeakMassMax < mass && mass <= kBackgroundFitMassMax);
}

void SetPeakFitCrystalBallImageOutputEnabled(bool enabled)
{
    gPeakFitCrystalBallImageOutputEnabled = enabled;
}

void SetPeakFitCrystalBallPol2PtMax(double ptMax)
{
    if (ptMax >= 0.0) gPeakFitCrystalBallPol2PtMax = ptMax;
}

void SetPeakFitCrystalBallSigmaSeeds(double omegaSigmaSeed, double phiSigmaSeed)
{
    if (omegaSigmaSeed > 0.0) gPeakFitCrystalBallOmegaSigmaSeed = omegaSigmaSeed;
    if (phiSigmaSeed > 0.0) gPeakFitCrystalBallPhiSigmaSeed = phiSigmaSeed;
}

Double_t myFreeFunction(Double_t *x, Double_t *par)
{
    if (IsBackgroundSideband(x[0])) return par[0] * exp(-par[1] * x[0]);
    return 0;
};

Double_t myFreePol2Function(Double_t *x, Double_t *par)
{
    if (IsBackgroundSideband(x[0])) {
        return par[0] + par[1] * x[0] + par[2] * x[0] * x[0];
    }
    return 0;
};

namespace
{
constexpr double tailAlphaMin = 0.5;
constexpr double tailAlphaMax = 3.0;
constexpr double tailNMin = 1.0;
constexpr double tailNMax = 5.0;
constexpr int kRetryMaxFunctionCalls = 20000;

struct RetryMinimizerOptions {
    using Options = ROOT::Math::MinimizerOptions;
    const int calls = Options::DefaultMaxFunctionCalls();
    const int strategy = Options::DefaultStrategy();

    RetryMinimizerOptions()
    {
        Options::SetDefaultMaxFunctionCalls(std::max(calls, kRetryMaxFunctionCalls));
        Options::SetDefaultStrategy(std::max(strategy, 2));
    }

    ~RetryMinimizerOptions()
    {
        Options::SetDefaultMaxFunctionCalls(calls);
        Options::SetDefaultStrategy(strategy);
    }
};

struct RetryWithCombinedMinimizer {
    using Options = ROOT::Math::MinimizerOptions;
    const std::string type = Options::DefaultMinimizerType();
    const std::string algorithm = Options::DefaultMinimizerAlgo();

    RetryWithCombinedMinimizer()
    {
        Options::SetDefaultMinimizer("Minuit2", "Minimize");
    }

    ~RetryWithCombinedMinimizer()
    {
        Options::SetDefaultMinimizer(type.c_str(), algorithm.c_str());
    }
};

bool HasConvergedPeakFit(const TFitResultPtr& result)
{
    return result.Get() && result->IsValid() && result->Status() == 0 &&
           result->CovMatrixStatus() == 3 && result->Ndf() > 0 &&
           std::isfinite(result->Chi2()) && result->Chi2() >= 0.0;
}

bool IsAcceptedPeakFit(const TFitResultPtr& result, double initialChi2)
{
    return HasConvergedPeakFit(result) && std::isfinite(initialChi2) &&
           result->Chi2() <= initialChi2 + 1.e-6 * std::max(1.0, initialChi2);
}

void CopyFitValues(TF1& destination, const TF1& source)
{
    destination.SetParameters(source.GetParameters());
    destination.SetParErrors(source.GetParErrors());
    destination.SetChisquare(source.GetChisquare());
    destination.SetNDF(source.GetNDF());
    destination.SetNumberFitPoints(source.GetNumberFitPoints());
}

TFitResultPtr FitWithTailSeeds(TH1& signal, TF1& totalFit, int omegaN, int phiN,
                              bool stagedShapeFit, bool replaceOnlyIfAccepted = false)
{
    const auto seedsFor = [stagedShapeFit](double prefitN) {
        constexpr double tolerance = 1.e-3;
        std::vector<double> seeds{2.0, 3.0, 4.0};
        const bool usePrefitN = stagedShapeFit ? prefitN >= tailNMin && prefitN <= tailNMax
            : prefitN > tailNMin + tolerance && prefitN < tailNMax - tolerance;
        if (usePrefitN && std::none_of(seeds.begin(), seeds.end(),
                         [&](double seed) { return std::abs(seed - prefitN) < tolerance; })) {
            seeds.push_back(prefitN);
        }
        return seeds;
    };

    const TF1 original(totalFit);
    TF1 chosenFit(original);
    TF1 chosenInitial(original);
    TFitResultPtr chosenResult;
    double chosenChi2 = std::numeric_limits<double>::infinity();
    int chosenTrial = -1;
    bool chosenAccepted = false;

    double omegaSeed = 0.0, phiSeed = 0.0, initialChi2 = 0.0, finalChi2 = 0.0;
    int status = -1, covariance = -1, ndf = 0;
    bool accepted = false;
    TTree trials("tailSeedTrials", "Crystal Ball tail-seed fit attempts");
    trials.Branch("omega_n", &omegaSeed, "omega_n/D");
    trials.Branch("phi_n", &phiSeed, "phi_n/D");
    trials.Branch("initial_chi2", &initialChi2, "initial_chi2/D");
    trials.Branch("final_chi2", &finalChi2, "final_chi2/D");
    trials.Branch("status", &status, "status/I");
    trials.Branch("cov_status", &covariance, "cov_status/I");
    trials.Branch("ndf", &ndf, "ndf/I");
    trials.Branch("accepted", &accepted, "accepted/O");
    double fixedShapeChi2 = 0.0, fixedShapeInitialChi2 = 0.0;
    int fixedShapeStatus = -1, fixedShapeCovariance = -1;
    bool fixedShapeAccepted = false;
    if (stagedShapeFit) {
        trials.Branch("fixed_shape_initial_chi2", &fixedShapeInitialChi2, "fixed_shape_initial_chi2/D");
        trials.Branch("fixed_shape_chi2", &fixedShapeChi2, "fixed_shape_chi2/D");
        trials.Branch("fixed_shape_status", &fixedShapeStatus, "fixed_shape_status/I");
        trials.Branch("fixed_shape_cov_status", &fixedShapeCovariance, "fixed_shape_cov_status/I");
        trials.Branch("fixed_shape_accepted", &fixedShapeAccepted, "fixed_shape_accepted/O");
    }

    const auto omegaSeeds = seedsFor(original.GetParameter(omegaN));
    const auto phiSeeds = seedsFor(original.GetParameter(phiN));
    chosenInitial.SetParameter(omegaN, omegaSeeds.front());
    chosenInitial.SetParameter(phiN, phiSeeds.front());
    const auto& axis = *signal.GetXaxis();
    const auto chiSquareAtSeed = [&](const TF1& model) {
        // Match the bin-center chi-square used by the fit and omit bins with zero errors.
        double chi2 = 0.0;
        for (int bin = axis.GetFirst(); bin <= axis.GetLast(); ++bin) {
            const double mass = axis.GetBinCenter(bin);
            const double error = signal.GetBinError(bin);
            if (mass < model.GetXmin() || mass > model.GetXmax() || error <= 0.0) continue;
            const double pull = (signal.GetBinContent(bin) - model.Eval(mass)) / error;
            chi2 += pull * pull;
        }
        return chi2;
    };
    for (const double omega : omegaSeeds) {
        for (const double phi : phiSeeds) {
            omegaSeed = omega;
            phiSeed = phi;
            TF1 trial(original);
            trial.SetParameter(omegaN, omega);
            trial.SetParameter(phiN, phi);

            TFitResultPtr result;
            TF1 trialInitial(trial);
            bool ranFinalFit = true;
            if (stagedShapeFit) {
                TF1 fixedShape(trial);
                // ROOT uses these values as Minuit steps. Scale them to the seed, not the wide fit limits.
                for (int parameter = 0; parameter <= omegaN - 4; ++parameter) {
                    fixedShape.SetParError(parameter, std::max(1.0, 0.05 * std::abs(fixedShape.GetParameter(parameter))));
                }
                fixedShape.SetParError(phiN - 4, std::max(1.0, 0.05 * std::abs(fixedShape.GetParameter(phiN - 4))));
                // The CB indices before n are mean, sigma, and alpha. Keep only each amplitude free.
                for (const int tail : {omegaN, phiN}) {
                    for (int parameter = tail - 3; parameter <= tail; ++parameter) {
                        fixedShape.FixParameter(parameter, fixedShape.GetParameter(parameter));
                    }
                }
                fixedShapeInitialChi2 = chiSquareAtSeed(fixedShape);
                const TFitResultPtr fixedResult = signal.Fit(&fixedShape, "RQSN");
                fixedShapeStatus = fixedResult.Get() ? fixedResult->Status() : static_cast<int>(fixedResult);
                fixedShapeCovariance = fixedResult.Get() ? fixedResult->CovMatrixStatus() : -1;
                fixedShapeChi2 = fixedResult.Get() ? fixedResult->Chi2() : std::numeric_limits<double>::quiet_NaN();
                fixedShapeAccepted = IsAcceptedPeakFit(fixedResult, fixedShapeInitialChi2);
                ranFinalFit = fixedShapeAccepted;
                if (fixedShapeAccepted) {
                    // Copy fitted values and keep the original limits on the now-free means and sigmas.
                    trial.SetParameters(fixedShape.GetParameters());
                    trial.SetParErrors(fixedShape.GetParErrors());
                    const double coreStep = 0.1 * axis.GetBinWidth(axis.FindFixBin(trial.GetParameter(omegaN - 3)));
                    for (const int tail : {omegaN, phiN}) {
                        trial.SetParError(tail - 3, coreStep);
                        trial.SetParError(tail - 2, coreStep);
                        trial.FixParameter(tail - 1, fixedShape.GetParameter(tail - 1));
                        trial.FixParameter(tail, fixedShape.GetParameter(tail));
                    }
                    trialInitial = trial;
                } else {
                    // Preserve the failed first stage for diagnostics only.
                    trial = fixedShape;
                    result = fixedResult;
                }
            }

            initialChi2 = chiSquareAtSeed(trialInitial);
            if (ranFinalFit) result = signal.Fit(&trial, "RQSN");
            status = result.Get() ? result->Status() : static_cast<int>(result);
            covariance = result.Get() ? result->CovMatrixStatus() : -1;
            ndf = result.Get() ? result->Ndf() : 0;
            finalChi2 = result.Get() ? result->Chi2() : std::numeric_limits<double>::quiet_NaN();
            const bool finiteFit = ndf > 0 && std::isfinite(finalChi2) && finalChi2 >= 0.0;
            accepted = ranFinalFit && IsAcceptedPeakFit(result, initialChi2);
            if (finiteFit && ((accepted && !chosenAccepted) ||
                              (accepted == chosenAccepted && finalChi2 < chosenChi2))) {
                chosenFit = trial;
                chosenResult = result;
                chosenChi2 = finalChi2;
                chosenAccepted = accepted;
                chosenTrial = trials.GetEntries();
                chosenInitial = trialInitial;
            }
            trials.Fill();
        }
    }

    if (replaceOnlyIfAccepted) {
        trials.Write();
        TParameter<int>("fitRetryAccepted", chosenAccepted).Write();
        if (!chosenAccepted) return TFitResultPtr();
        chosenInitial.Write("totalfit_retry_initial");
    } else {
        chosenInitial.Write("totalfit_initial");
    }
    if (chosenTrial >= 0) {
        CopyFitValues(totalFit, chosenFit);
        if (stagedShapeFit) {
            for (int parameter = 0; parameter < totalFit.GetNpar(); ++parameter) {
                if (chosenResult->IsParameterFixed(parameter)) {
                    totalFit.FixParameter(parameter, chosenFit.GetParameter(parameter));
                }
            }
        }
        totalFit.SetChisquare(chosenChi2);
        if (!replaceOnlyIfAccepted) {
            // Fits with option N leave the histogram untouched. It owns only this selected clone.
            auto* fitted = static_cast<TF1*>(totalFit.Clone());
            fitted->SetParent(&signal);
            signal.GetListOfFunctions()->Add(fitted);
        }
    } else {
        totalFit.SetParameters(chosenInitial.GetParameters());
    }
    if (replaceOnlyIfAccepted) {
        TParameter<int>("fitRetrySelectedTrial", chosenTrial).Write();
    } else {
        trials.Write();
        TParameter<int>("tailSeedFitAccepted", chosenAccepted).Write();
        TParameter<int>("tailSeedSelectedTrial", chosenTrial).Write();
    }
    return chosenResult;
}
} // namespace

TString CrystalBallBackgroundFormula(int backgroundModel, double massPivot)
{
    if (massPivot == 0.0) return backgroundModel == 1 ? "pol2" : "[0]*exp(-[1]*x)";
    const TString offset = TString::Format("(x-(%.17g))", massPivot);
    if (backgroundModel == 1) return "[0]+[1]*" + offset + "+[2]*" + offset + "*" + offset;
    return "[0]*exp(-[1]*" + offset + ")";
}

void CrystalBallFitAttempt::Bind(TTree& tree)
{
    tree.SetDirectory(nullptr);
    tree.Branch("toy", &toy, "toy/I");
    tree.Branch("attempt", &attempt, "attempt/I");
    tree.Branch("status", &status, "status/I");
    tree.Branch("covariance_status", &covarianceStatus, "covariance_status/I");
    tree.Branch("ndf", &ndf, "ndf/I");
    tree.Branch("calls", &calls, "calls/i");
    tree.Branch("reason", &reason, "reason/I");
    tree.Branch("at_limit_mask", &atLimitMask, "at_limit_mask/i");
    tree.Branch("chi2", &chi2, "chi2/D");
    tree.Branch("edm", &edm, "edm/D");
    tree.Branch("background_mass_pivot", &backgroundMassPivot, "background_mass_pivot/D");
    tree.Branch("valid", &valid, "valid/O");
}

int CrystalBallFitRejection(const TFitResult* result, const TF1& model)
{
    if (!result) return 1;
    if (result->Status() != 0) return 2;
    if (!result->IsValid()) return 3;
    if (result->Ndf() == 0) return 4;
    if (!std::isfinite(result->Chi2()) || result->Chi2() < 0.0) return 5;
    for (int i = 0; i < model.GetNpar(); ++i) {
        if (!std::isfinite(model.GetParameter(i))) return 5;
    }
    return 0;
}

namespace
{
struct CrystalBallTail {
    double n = 0.0;
    double alpha = 0.0; // Zero keeps alpha free in the n-only mode.
};

void FixCrystalBallTail(TF1& model, int offset, const CrystalBallTail& tail)
{
    model.FixParameter(offset + 4, tail.n);
    if (tail.alpha > 0.0) model.FixParameter(offset + 3, tail.alpha);
}

double FixedPositiveParameter(const TF1& model, int index)
{
    double low = 0.0, high = 0.0;
    model.GetParLimits(index, low, high);
    return low == high && low > 0.0 ? low : 0.0;
}

struct PeakShapeSeed {
    double mean, width, alpha, n;
};

struct RankedCrystalBallSeed {
    std::array<double, 13> parameters{};
    double chi2 = std::numeric_limits<double>::infinity();
};

std::vector<RankedCrystalBallSeed> RankCrystalBallSeeds(const TH1& signal, const TF1& model,
                                                      int omegaOffset, const TF1* prefit, double massPivot)
{
    struct MassBin {
        double mass, count, weight;
    };
    const auto& axis = *signal.GetXaxis();
    std::vector<MassBin> bins;
    for (int bin = axis.GetFirst(); bin <= axis.GetLast(); ++bin) {
        const double mass = axis.GetBinCenter(bin);
        const double error = signal.GetBinError(bin);
        const double count = signal.GetBinContent(bin);
        if (mass >= model.GetXmin() && mass <= model.GetXmax() &&
            error > 0.0 && std::isfinite(error) && std::isfinite(count)) {
            bins.push_back({mass, count, 1.0 / (error * error)});
        }
    }
    const bool pol2 = omegaOffset == 3;
    const int phiOffset = omegaOffset + 5;
    const int nLinear = pol2 ? 5 : 3;
    if (bins.size() <= static_cast<std::size_t>(nLinear)) return {};

    constexpr double pivot = kCrystalBallBackgroundMassPivot;
    constexpr double scale = 0.35;
    constexpr double omegaMassSeed = 0.782;
    constexpr double phiMassSeed = 1.019;
    const auto prefitMean = [&](int offset, double reference) {
        const double mean = (prefit ? *prefit : model).GetParameter(offset + 1);
        return std::isfinite(mean) ? std::clamp(mean, reference - 0.022, reference + 0.022) : reference;
    };
    const double omegaMean = prefitMean(omegaOffset, omegaMassSeed);
    const double phiMean = prefitMean(phiOffset, phiMassSeed);
    const double omegaWidth = std::clamp(gPeakFitCrystalBallOmegaSigmaSeed, 0.012, 0.028);
    const double phiWidth = std::clamp(gPeakFitCrystalBallPhiSigmaSeed, 0.012, 0.028);
    std::array<std::array<PeakShapeSeed, 2>, 9> shapes{{
        {{{omegaMassSeed, omegaWidth, 1.5, 3.0}, {phiMassSeed, phiWidth, 1.5, 3.0}}},
        {{{omegaMassSeed, 0.013, 1.5, 3.0}, {phiMassSeed, 0.013, 1.5, 3.0}}},
        {{{omegaMassSeed, 0.026, 2.5, 4.0}, {phiMassSeed, 0.026, 2.5, 4.0}}},
        {{{omegaMassSeed, 0.014, 1.0, 2.0}, {phiMassSeed, 0.024, 2.0, 4.0}}},
        {{{omegaMassSeed, 0.024, 2.0, 4.0}, {phiMassSeed, 0.014, 1.0, 2.0}}},
        {{{omegaMean, omegaWidth, 1.5, 3.0}, {phiMean, phiWidth, 1.5, 3.0}}},
        {{{omegaMean, 0.014, 2.5, 4.0}, {phiMean, 0.017, 2.5, 4.0}}},
        {{{omegaMassSeed - 0.012, 0.017, 1.0, 2.0}, {phiMassSeed + 0.008, 0.017, 1.5, 3.0}}},
        {{{omegaMassSeed + 0.012, 0.017, 1.5, 3.0}, {phiMassSeed - 0.008, 0.017, 1.0, 2.0}}},
    }};
    for (std::size_t peak = 0; peak < shapes.front().size(); ++peak) {
        const int offset = omegaOffset + 5 * peak;
        const double alpha = FixedPositiveParameter(model, offset + 3);
        const double n = FixedPositiveParameter(model, offset + 4);
        for (auto& shape : shapes) {
            if (alpha > 0.0) shape[peak].alpha = alpha;
            if (n > 0.0) shape[peak].n = n;
        }
    }
    const double slope = (prefit ? *prefit : model).GetParameter(1);
    const std::array<double, 4> slopes = {
        0.15, 1.0, 3.5, std::isfinite(slope) ? std::clamp(slope, 0.02, 9.8) : 1.0};

    std::vector<RankedCrystalBallSeed> ranked;
    for (const auto& shape : shapes) {
        RankedCrystalBallSeed best;
        for (std::size_t s = 0; s < (pol2 ? 1 : slopes.size()); ++s) {
            const double lambda = slopes[s];
            const double expScale = std::exp(lambda * (pivot - massPivot));
            const auto basis = [&](double mass) {
                const double t = (mass - pivot) / scale;
                std::array<double, 5> values{};
                values[0] = pol2 ? 1.0 : std::exp(-lambda * (mass - pivot));
                if (pol2) {
                    values[1] = t;
                    values[2] = t * t;
                }
                for (std::size_t peak = 0; peak < shape.size(); ++peak) {
                    const auto& p = shape[peak];
                    values[nLinear - 2 + peak] = ROOT::Math::crystalball_function(mass, p.alpha, p.n, p.width, p.mean);
                }
                return values;
            };

            // Profile the linear coefficients at fixed shapes, using the same weighted bins as the full fit.
            TMatrixDSym normal(nLinear);
            TVectorD rhs(nLinear);
            normal.Zero();
            rhs.Zero();
            for (const auto& bin : bins) {
                const auto b = basis(bin.mass);
                for (int i = 0; i < nLinear; ++i) {
                    rhs[i] += bin.weight * b[i] * bin.count;
                    for (int j = 0; j < nLinear; ++j) normal(i, j) += bin.weight * b[i] * b[j];
                }
            }
            std::array<double, 5> lower, upper;
            lower.fill(-std::numeric_limits<double>::infinity());
            upper.fill(std::numeric_limits<double>::infinity());
            if (pol2) {
                model.GetParLimits(2, lower[2], upper[2]);
                lower[2] *= scale * scale;
                upper[2] *= scale * scale;
            } else {
                model.GetParLimits(0, lower[0], upper[0]);
                lower[0] /= expScale;
                upper[0] /= expScale;
            }
            model.GetParLimits(omegaOffset, lower[nLinear - 2], upper[nLinear - 2]);
            model.GetParLimits(phiOffset, lower[nLinear - 1], upper[nLinear - 1]);
            const std::array<double, 2> amplitudeSeedFloor = {
                0.5 / std::sqrt(normal(nLinear - 2, nLinear - 2)),
                0.5 / std::sqrt(normal(nLinear - 1, nLinear - 1))};

            TVectorD coefficients(nLinear);
            bool solved = false;
            for (int pass = 0; pass <= nLinear; ++pass) {
                TDecompChol decomposition(normal);
                coefficients = rhs;
                if (!decomposition.Solve(coefficients)) break;
                int outside = -1;
                for (int i = 0; i < nLinear; ++i) {
                    if (coefficients[i] < lower[i] || coefficients[i] > upper[i]) {
                        outside = i;
                        break;
                    }
                }
                if (outside < 0) {
                    solved = true;
                    break;
                }
                // Pin an out-of-range coefficient for the seed solve and solve for the remaining ones again.
                const double fixed = std::clamp(coefficients[outside], lower[outside], upper[outside]);
                for (int i = 0; i < nLinear; ++i) {
                    if (i != outside) rhs[i] -= normal(i, outside) * fixed;
                    normal(i, outside) = normal(outside, i) = 0.0;
                }
                normal(outside, outside) = 1.0;
                rhs[outside] = fixed;
                lower[outside] = -std::numeric_limits<double>::infinity();
                upper[outside] = std::numeric_limits<double>::infinity();
            }
            if (!solved) continue;
            double chi2 = 0.0;
            for (const auto& bin : bins) {
                const auto b = basis(bin.mass);
                double fitted = 0.0;
                for (int i = 0; i < nLinear; ++i) fitted += b[i] * coefficients[i];
                const double residual = bin.count - fitted;
                chi2 += bin.weight * residual * residual;
            }
            if (!std::isfinite(chi2) || chi2 >= best.chi2) continue;
            best.chi2 = chi2;
            auto& p = best.parameters;
            if (pol2) {
                const double shift = massPivot - pivot;
                p[2] = coefficients[2] / (scale * scale);
                p[1] = coefficients[1] / scale + 2.0 * shift * p[2];
                p[0] = coefficients[0] + shift * (p[1] - shift * p[2]);
            } else {
                p[0] = coefficients[0] * expScale;
                p[1] = lambda;
            }
            for (std::size_t peak = 0; peak < shape.size(); ++peak) {
                const int i = omegaOffset + 5 * peak;
                // Keep even an unresolved peak away from zero at the start of the free fit.
                const double floor = amplitudeSeedFloor[peak];
                p[i] = std::max(coefficients[nLinear - 2 + peak], std::isfinite(floor) ? floor : 0.0);
                p[i + 1] = shape[peak].mean;
                p[i + 2] = shape[peak].width;
                p[i + 3] = shape[peak].alpha;
                p[i + 4] = shape[peak].n;
            }
        }
        if (std::isfinite(best.chi2)) ranked.push_back(best);
    }
    std::stable_sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.chi2 < b.chi2; });
    return ranked;
}
} // namespace

TFitResultPtr FitCrystalBallWithRetries(TH1& signal, TF1& model, const TF1* prefitSeed,
                                       int omegaOffset, TTree& diagnostics,
                                       CrystalBallFitAttempt& attempt, int& selectedAttempt,
                                       bool searchMultipleStarts)
{
    const TF1 original(model);
    const int phiOffset = omegaOffset + 5;
    const bool useCombinedRecovery = searchMultipleStarts &&
                                     FixedPositiveParameter(original, omegaOffset + 4) > 0.0 &&
                                     FixedPositiveParameter(original, phiOffset + 4) > 0.0;
    const auto fitAndRecord = [&](TF1& candidate, int attemptNumber) {
        // Restore MC-fixed tail values that may have been overwritten by retry seeds.
        for (const int index : {omegaOffset + 3, omegaOffset + 4, phiOffset + 3, phiOffset + 4}) {
            const double value = FixedPositiveParameter(original, index);
            if (value > 0.0) candidate.FixParameter(index, value);
        }
        const TFitResultPtr result = signal.Fit(&candidate, "RQSN");
        attempt.attempt = attemptNumber;
        attempt.status = static_cast<int>(result);
        attempt.reason = CrystalBallFitRejection(result.Get(), candidate);
        attempt.valid = result.Get() && result->IsValid();
        attempt.covarianceStatus = result.Get() ? result->CovMatrixStatus() : -1;
        if (searchMultipleStarts && attempt.reason == 0 && attempt.covarianceStatus != 3) {
            attempt.reason = 6;
        }
        attempt.ndf = result.Get() ? result->Ndf() : 0;
        attempt.calls = result.Get() ? result->NCalls() : 0;
        attempt.chi2 = result.Get() ? result->Chi2() : std::numeric_limits<double>::quiet_NaN();
        attempt.edm = result.Get() ? result->Edm() : std::numeric_limits<double>::quiet_NaN();
        attempt.atLimitMask = 0;
        for (int i = 0; i < candidate.GetNpar(); ++i) {
            double low = 0.0, high = 0.0;
            candidate.GetParLimits(i, low, high);
            const double value = candidate.GetParameter(i);
            const double tolerance = 1.e-4 * std::min(high - low, std::max(1.0, std::abs(value)));
            if (low < high && std::min(std::abs(value - low), std::abs(value - high)) <= tolerance) {
                attempt.atLimitMask |= 1u << i;
            }
        }
        diagnostics.Fill();
        return result;
    };
    const auto setRetrySteps = [&](TF1& candidate, double stepScale = 1.0) {
        const auto& axis = *signal.GetXaxis();
        for (int i = 0; i < omegaOffset; ++i) {
            candidate.SetParError(i, std::max(0.01, 0.05 * std::abs(candidate.GetParameter(i))));
        }
        for (const int peak : {omegaOffset, phiOffset}) {
            const double mean = candidate.GetParameter(peak + 1);
            const double massStep = 0.2 * axis.GetBinWidth(axis.FindFixBin(mean));
            candidate.SetParError(peak, std::max(1.0, 0.05 * std::abs(candidate.GetParameter(peak))));
            candidate.SetParError(peak + 1, massStep);
            candidate.SetParError(peak + 2, massStep);
            candidate.SetParError(peak + 3, 0.1);
            candidate.SetParError(peak + 4, 0.2);
        }
        for (int i = 0; i < candidate.GetNpar(); ++i) {
            candidate.SetParError(i, stepScale * candidate.GetParError(i));
            double low = 0.0, high = 0.0;
            candidate.GetParLimits(i, low, high);
            if (low >= high) continue;
            // Continue a near-minimum fit from the same side of an active limit.
            const double margin = stepScale < 1.0
                ? std::min(1.e-7 * (high - low), 0.005 * candidate.GetParError(i))
                : std::min(0.02 * (high - low), 0.1 * candidate.GetParError(i));
            candidate.SetParameter(i, std::clamp(candidate.GetParameter(i), low + margin, high - margin));
        }
    };

    selectedAttempt = -1;
    const TFitResultPtr first = fitAndRecord(model, 0);
    const bool firstAccepted = attempt.reason == 0;
    const unsigned int amplitudeMask = (1u << omegaOffset) | (1u << phiOffset);
    const bool amplitudeAtLimit = (attempt.atLimitMask & amplitudeMask) != 0;
    if (firstAccepted) {
        selectedAttempt = 0;
        if (!searchMultipleStarts && !amplitudeAtLimit) return first;
    }
    const RetryMinimizerOptions retryOptions;
    const bool finiteFirst = std::all_of(model.GetParameters(), model.GetParameters() + model.GetNpar(),
                                        [](double value) { return std::isfinite(value); });
    TFitResultPtr best = first;
    double bestChi2 = firstAccepted ? first->Chi2() : std::numeric_limits<double>::infinity();
    struct ProvisionalMinimum {
        std::array<double, 13> parameters{};
        double chi2;
        double edm;
    };
    std::vector<ProvisionalMinimum> provisional;
    const auto rememberMinimum = [&](const TF1& candidate) {
        if (attempt.reason == 0 || attempt.ndf <= 0 ||
            !std::isfinite(attempt.chi2) || attempt.chi2 < 0.0 ||
            !std::isfinite(attempt.edm) || attempt.edm < 0.0) return;
        const auto* values = candidate.GetParameters();
        if (!std::all_of(values, values + candidate.GetNpar(), [](double p) { return std::isfinite(p); })) return;
        ProvisionalMinimum seed{{}, attempt.chi2, attempt.edm};
        std::copy_n(values, candidate.GetNpar(), seed.parameters.begin());
        provisional.push_back(seed);
    };
    rememberMinimum(model);
    const auto tryFullFit = [&](TF1& candidate, int attemptNumber, double stepScale = 1.0) {
        setRetrySteps(candidate, stepScale);
        const auto result = fitAndRecord(candidate, attemptNumber);
        if (stepScale == 1.0) rememberMinimum(candidate);
        const double chi2Margin = std::isfinite(bestChi2) ? 1.e-8 * std::max(1.0, bestChi2) : 0.0;
        if (attempt.reason == 0 && result->Chi2() < bestChi2 - chi2Margin) {
            CopyFitValues(model, candidate);
            best = result;
            bestChi2 = result->Chi2();
            selectedAttempt = attemptNumber;
        }
    };
    const auto tryRankedSeeds = [&]() {
        constexpr int firstRankedAttempt = 6;
        constexpr std::size_t maxRankedAttempts = 5;
        const auto ranked = RankCrystalBallSeeds(signal, original, omegaOffset, prefitSeed,
                                                 attempt.backgroundMassPivot);
        const auto nStarts = searchMultipleStarts ? ranked.size() : std::min(ranked.size(), maxRankedAttempts);
        for (std::size_t i = 0; i < nStarts; ++i) {
            TF1 candidate(original);
            candidate.SetParameters(ranked[i].parameters.data());
            tryFullFit(candidate, firstRankedAttempt + static_cast<int>(i));
        }
    };
    const auto finishFits = [&]() {
        if (!useCombinedRecovery || provisional.empty()) return best;
        const auto seed = std::min_element(provisional.begin(), provisional.end(),
            [](const auto& lhs, const auto& rhs) { return lhs.chi2 < rhs.chi2; });
        if (seed->chi2 >= bestChi2) return best;

        // Minimize can use Simplex to restart Migrad. It uses the same fit and acceptance checks.
        constexpr int combinedAttempt = 18;
        TF1 candidate(original);
        candidate.SetParameters(seed->parameters.data());
        const RetryWithCombinedMinimizer combined;
        tryFullFit(candidate, combinedAttempt, 0.10);
        return best;
    };
    if (firstAccepted) {
        // Compare alternative basins even when the nominal fit converges.
        tryRankedSeeds();
        return finishFits();
    }

    TF1 retry(finiteFirst ? model : original);
    tryFullFit(retry, 1);
    if (selectedAttempt == 1) {
        if (searchMultipleStarts) tryRankedSeeds();
        return finishFits();
    }

    retry = original;
    if (prefitSeed) retry.SetParameters(prefitSeed->GetParameters());
    for (const int peak : {omegaOffset, phiOffset}) {
        retry.SetParameter(peak + 2, gPeakFitCrystalBallOmegaSigmaSeed);
        retry.SetParameter(peak + 3, 1.5);
        retry.SetParameter(peak + 4, 3.0);
    }
    retry.SetParameter(phiOffset + 2, gPeakFitCrystalBallPhiSigmaSeed);
    const TF1 alternate(retry);
    tryFullFit(retry, 2);

    retry = alternate;
    retry.SetParameter(omegaOffset + 2, 0.75 * gPeakFitCrystalBallOmegaSigmaSeed);
    retry.SetParameter(phiOffset + 2, 1.25 * gPeakFitCrystalBallPhiSigmaSeed);
    retry.SetParameter(omegaOffset + 4, 2.0);
    retry.SetParameter(phiOffset + 4, 4.0);
    tryFullFit(retry, 3);
    if (selectedAttempt >= 0) {
        if (searchMultipleStarts) tryRankedSeeds();
        return finishFits();
    }

    // Use fixed tails only to obtain seeds. The final fit retains all original free parameters and limits.
    retry = alternate;
    setRetrySteps(retry);
    for (const int peak : {omegaOffset, phiOffset}) {
        for (const int index : {peak + 3, peak + 4}) {
            retry.FixParameter(index, retry.GetParameter(index));
        }
    }
    fitAndRecord(retry, 4);
    if (attempt.reason == 0) {
        TF1 full(original);
        full.SetParameters(retry.GetParameters());
        tryFullFit(full, 5);
    }
    if (searchMultipleStarts || selectedAttempt < 0) tryRankedSeeds();
    if (selectedAttempt >= 0 || provisional.empty()) return finishFits();

    const auto lowestChi2 = std::min_element(provisional.begin(), provisional.end(),
        [](const auto& lhs, const auto& rhs) { return lhs.chi2 < rhs.chi2; });
    auto lowestEdm = lowestChi2;
    for (auto seed = provisional.begin(); seed != provisional.end(); ++seed) {
        if (seed->chi2 <= lowestChi2->chi2 + 1.0 && seed->edm < lowestEdm->edm) lowestEdm = seed;
    }
    // The provisional fits supply starting values. Keep the original constraints and
    // convergence checks in the subsequent fits.
    const auto continueFrom = [&](const ProvisionalMinimum& seed, int attemptNumber, double stepScale) {
        TF1 candidate(original);
        candidate.SetParameters(seed.parameters.data());
        tryFullFit(candidate, attemptNumber, stepScale);
    };
    const int firstContinuationAttempt = searchMultipleStarts ? 15 : 11;
    continueFrom(*lowestChi2, firstContinuationAttempt, 0.10);
    if (lowestEdm != lowestChi2) continueFrom(*lowestEdm, firstContinuationAttempt + 1, 0.10);
    if (selectedAttempt < 0) continueFrom(*lowestChi2, firstContinuationAttempt + 2, 0.025);
    return finishFits();
}

namespace
{
void SetBackgroundCoordinates(TF1& destination, const TF1& source, int omegaOffset, double shift)
{
    destination.SetParameters(source.GetParameters());
    destination.SetParErrors(source.GetParErrors());
    if (omegaOffset == 3) {
        const double curvature = source.GetParameter(2);
        destination.SetParameter(0, source.GetParameter(0) +
                                      shift * (source.GetParameter(1) + shift * curvature));
        destination.SetParameter(1, source.GetParameter(1) + 2.0 * shift * curvature);
    } else {
        const double heightScale = std::exp(-source.GetParameter(1) * shift);
        destination.SetParameter(0, source.GetParameter(0) * heightScale);
        destination.SetParError(0, source.GetParError(0) * heightScale);
    }
}

TF1 TotalFitAtMassPivot(const TF1& source, const TF1& legacyPrefit, int omegaOffset,
                       double sourcePivot, double targetPivot)
{
    if (sourcePivot == targetPivot) return TF1(source);

    const TString background = omegaOffset == 3 && targetPivot == 0.0
        ? TString("pol2(0)") : CrystalBallBackgroundFormula(omegaOffset == 3 ? 1 : 0, targetPivot);
    const TString formula = "(" + background + ")" +
        TString::Format("+crystalball(%d)+crystalball(%d)", omegaOffset, omegaOffset + 5);
    TF1 fit(source.GetName(), formula.Data(), source.GetXmin(), source.GetXmax(), TF1::EAddToList::kNo);
    SetBackgroundCoordinates(fit, source, omegaOffset, targetPivot - sourcePivot);
    for (int i = 0; i < fit.GetNpar(); ++i) {
        double low = 0.0, high = 0.0;
        legacyPrefit.GetParLimits(i, low, high);
        if (i == 0 && omegaOffset == 2 && targetPivot != 0.0) {
            double slopeMin = 0.0, slopeMax = 0.0;
            legacyPrefit.GetParLimits(1, slopeMin, slopeMax);
            // Enclose the physical domain; also check the slope-dependent limit on the fitted curve.
            low *= std::exp(-slopeMax * targetPivot);
            high *= std::exp(-slopeMin * targetPivot);
        }
        if (low == high && low != 0.0) fit.FixParameter(i, low);
        else fit.SetParLimits(i, low, high);
    }
    return fit;
}
} // namespace

TFitResultPtr FitCrystalBallWithCenteredBackground(
    TH1& signal, TF1& model, const TF1& legacyPrefit, int omegaOffset, double& massPivot,
    TTree& diagnostics, CrystalBallFitAttempt& attempt, int& selectedAttempt,
    bool searchMultipleStarts)
{
    constexpr double centered = kCrystalBallBackgroundMassPivot;
    TF1 centeredFit = TotalFitAtMassPivot(model, legacyPrefit, omegaOffset, massPivot, centered);
    TF1 centeredPrefit(centeredFit);
    SetBackgroundCoordinates(centeredPrefit, legacyPrefit, omegaOffset, centered);
    attempt.backgroundMassPivot = centered;
    auto result = FitCrystalBallWithRetries(signal, centeredFit, &centeredPrefit, omegaOffset,
                                            diagnostics, attempt, selectedAttempt, searchMultipleStarts);
    bool admissible = true;
    if (omegaOffset == 2) {
        double low = 0.0, high = 0.0;
        legacyPrefit.GetParLimits(0, low, high);
        const double legacyHeight = centeredFit.GetParameter(0) *
                                    std::exp(centeredFit.GetParameter(1) * centered);
        admissible = std::isfinite(legacyHeight) && legacyHeight >= low && legacyHeight <= high;
    }
    if (selectedAttempt >= 0 && admissible) {
        model = centeredFit;
        massPivot = centered;
        return result;
    }

    // The original coordinates enforce the exact exponential normalization bounds.
    TF1 legacyFit = TotalFitAtMassPivot(model, legacyPrefit, omegaOffset, massPivot, 0.0);
    attempt.backgroundMassPivot = 0.0;
    result = FitCrystalBallWithRetries(signal, legacyFit, &legacyPrefit, omegaOffset,
                                       diagnostics, attempt, selectedAttempt, searchMultipleStarts);
    model = legacyFit;
    massPivot = 0.0;
    return result;
}

void FitCrystalBallSpectrum(TH1 *Sig, const TString &canvasName, const TString &canvasTitle,
                            const TString &ptRangeLabel, const TString &pngPath,
                            double ptMax, bool retryTailSeeds,
                            bool stagedShapeFit, bool retryFailedFit, bool writeCanvases,
                            bool searchMultipleStarts = false,
                            const std::array<CrystalBallTail, 2>* mcTails = nullptr)
{
    if (Sig == nullptr) return;
    const char* fitOptions = writeCanvases ? "RQS" : "RQS0";
    Sig->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
    TH1::SetDefaultSumw2();
    
    TH1 *BGHistogram = dynamic_cast<TH1 *>(Sig->Clone("BGHistogram"));
    TH1 *SigHistogram = dynamic_cast<TH1 *>(Sig->Clone("SigHistogram"));
    
    const double splitLow1 = kOmegaPeakMassMin;
    const double splitHigh1 = kOmegaPeakMassMax;
    const double splitLow2 = kPhiPeakMassMin;
    const double splitHigh2 = kPhiPeakMassMax;

    for (int bin = 1; bin <= BGHistogram->GetNbinsX(); ++bin) {
        const double binCenter = BGHistogram->GetBinCenter(bin);
        if (IsBackgroundSideband(binCenter)) continue;
        BGHistogram->SetBinContent(bin, 0);
        BGHistogram->SetBinError(bin, 0);
    }

    const bool usePol2Background = ptMax <= gPeakFitCrystalBallPol2PtMax + 1.e-12;
    const int backgroundParameterCount = usePol2Background ? 3 : 2;
    const int omegaOffset = backgroundParameterCount;
    const int phiOffset = omegaOffset + 5;
    const double cbNormalizationMin = 1.e-12;
    const double cbNormalizationMax = 1.e12; // ROOT parameter limits require a finite upper bound.
    // A exp(-lambda m) is positive and decreasing for A > 0 and lambda > 0.
    // Scale the finite normalization upper limit to the observed spectrum so
    // Minuit does not need to span an unnecessarily large fixed interval.
    const double expBackgroundNormalizationMax = std::max(
        1.e3, kExpBackgroundNormalizationHeadroom *
                  std::max(0.0, BGHistogram->GetMaximum()));
    TF1 *fitFunction = usePol2Background
                          ? new TF1("fitFunction", myFreePol2Function, kBackgroundFitMassMin, kBackgroundFitMassMax, 3)
                          : new TF1("fitFunction", myFreeFunction, kBackgroundFitMassMin, kBackgroundFitMassMax, 2);
    if (usePol2Background) {
        fitFunction->SetParameters(500, -500, -100);
        // Require a concave-down quadratic background in the low-pT region.
        fitFunction->SetParLimits(2, -1.e9, -1.e-12);
    } else {
        fitFunction->SetParameters(500, 0.7);
        fitFunction->SetParLimits(0, kExpBackgroundPositiveMin,
                                  expBackgroundNormalizationMax);
        fitFunction->SetParLimits(1, kExpBackgroundPositiveMin,
                                  kExpBackgroundSlopeMax);
    }
    auto saveFitStage = [&](TH1 *histogram, TF1 *function, TFitResultPtr& fitResult,
                            const TString& histogramKey, const TString& functionKey,
                            const TString& resultKey, const TString& canvasKey,
                            double xMin, double xMax) {
        histogram->Write(histogramKey.Data());
        function->Write(functionKey.Data());
        if (fitResult.Get()) fitResult->Write(resultKey.Data());
        if (!writeCanvases) return;

        const TString displayHistogramName = canvasKey + "_hist";
        TH1 *displayHistogram = dynamic_cast<TH1 *>(histogram->Clone(displayHistogramName.Data()));
        displayHistogram->SetDirectory(nullptr);
        displayHistogram->GetXaxis()->SetRangeUser(xMin, xMax);
        const TString displayFunctionName = canvasKey + "_function";
        TF1 *displayFunction = dynamic_cast<TF1 *>(function->Clone(displayFunctionName.Data()));
        displayFunction->SetLineColor(kRed);
        displayFunction->SetLineWidth(3);
        TCanvas *stageCanvas = new TCanvas(canvasKey.Data(), canvasKey.Data(), 960, 760);
        displayHistogram->Draw("E");
        displayFunction->Draw("SAME");
        stageCanvas->Write(canvasKey.Data());
        delete stageCanvas;
        delete displayHistogram;
        delete displayFunction;
    };
    TFitResultPtr bgFitResult = BGHistogram->Fit("fitFunction", fitOptions);
    saveFitStage(BGHistogram, fitFunction, bgFitResult,
                 "BGOnlyForPrefit", "BGPrefitFunction", "BGPrefitResult",
                 canvasName + "_BGPrefit", kBackgroundFitMassMin, kBackgroundFitMassMax);
    
    TF1 *BGFunction = new TF1("BGFunction",
                               usePol2Background ? "pol2" : "[0]*exp(-[1]*x)",
                               kBackgroundFitMassMin, kBackgroundFitMassMax);
    for (int i = 0; i < backgroundParameterCount; ++i) {
        BGFunction->SetParameter(i, fitFunction->GetParameter(i));
    }
    BGFunction->Write("BGFunctionUsedForSubtraction");

    for (int bin = 1; bin <= Sig->GetNbinsX(); ++bin) {
        SigHistogram->SetBinContent(bin, Sig->GetBinContent(bin) - BGFunction->Eval(Sig->GetBinCenter(bin)));
    }
    SigHistogram->Write("PeakOnlyAfterBGPrefit");

    // Individual Peak Fit Constraints: Alpha [3], n [4]
   // gStyle->SetOptStat(0);
   // gStyle->SetOptFit(0);

    // ... (rest of the initial code)
    TF1 *omegafitfunc = new TF1("omegafitfunc", "crystalball", splitLow1, splitHigh1);
    const double omegaAmplitudeSeed = usePol2Background
                                        ? std::max(1.0, BGFunction->Eval(0.78) / 10.0)
                                        : fitFunction->GetParameter(0) / 10.0;
    const double phiAmplitudeSeed = usePol2Background
                                      ? std::max(1.0, BGFunction->Eval(1.02) / 10.0)
                                      : fitFunction->GetParameter(0) / 10.0;
    omegafitfunc->SetParameters(std::max(1.0, omegaAmplitudeSeed), 0.78,
                                gPeakFitCrystalBallOmegaSigmaSeed, 1.5, 2.0);
    omegafitfunc->SetParLimits(0, cbNormalizationMin, cbNormalizationMax);
    omegafitfunc->SetParLimits(1, 0.75, 0.85);
    omegafitfunc->SetParLimits(2, 0.01, 0.4); // Sigma >= 0.01 GeV/c^{2}
    omegafitfunc->SetParLimits(3, tailAlphaMin, tailAlphaMax);
    omegafitfunc->SetParLimits(4, tailNMin, tailNMax);
    if (mcTails) FixCrystalBallTail(*omegafitfunc, 0, (*mcTails)[0]);
    TFitResultPtr omegaFitResult = SigHistogram->Fit("omegafitfunc", fitOptions);
    saveFitStage(SigHistogram, omegafitfunc, omegaFitResult,
                 "PeakOnlyForOmegaFit", "OmegaPeakFitFunction", "OmegaPeakFitResult",
                 canvasName + "_OmegaPeakFit", splitLow1, splitHigh1);

    TF1 *phifitfunc = new TF1("phifitfunc", "crystalball", splitLow2, splitHigh2);
    phifitfunc->SetParameters(std::max(1.0, phiAmplitudeSeed), 1.02,
                              gPeakFitCrystalBallPhiSigmaSeed, 1.5, 2.0);
    phifitfunc->SetParLimits(0, cbNormalizationMin, cbNormalizationMax);
    phifitfunc->SetParLimits(1, 0.9, 1.1);
    phifitfunc->SetParLimits(2, 0.01, 0.4); // Sigma >= 0.01 GeV/c^{2}
    phifitfunc->SetParLimits(3, tailAlphaMin, tailAlphaMax);
    phifitfunc->SetParLimits(4, tailNMin, tailNMax);
    if (mcTails) FixCrystalBallTail(*phifitfunc, 0, (*mcTails)[1]);
    TFitResultPtr phiFitResult = SigHistogram->Fit("phifitfunc", fitOptions);
    saveFitStage(SigHistogram, phifitfunc, phiFitResult,
                 "PeakOnlyForPhiFit", "PhiPeakFitFunction", "PhiPeakFitResult",
                 canvasName + "_PhiPeakFit", splitLow2, splitHigh2);

    // Exponential background: [0, 1], omega: [2, 6], phi: [7, 11].
    // pol2 background: [0, 2], omega: [3, 7], phi: [8, 12].
    TF1 *totalfit = new TF1("totalfit",
                             usePol2Background
                               ? "pol2(0) + crystalball(3) + crystalball(8)"
                               : "[0]*exp(-[1]*x) + crystalball(2) + crystalball(7)",
                             kBackgroundFitMassMin, kBackgroundFitMassMax);
    
    // Set initial values from sub-fits first
    for (int i = 0; i < backgroundParameterCount; ++i) {
        totalfit->SetParameter(i, BGFunction->GetParameter(i));
    }
    if (usePol2Background) {
        totalfit->SetParameter(2, std::min(totalfit->GetParameter(2), -1.e-8));
        totalfit->SetParLimits(2, -1.e9, -1.e-12);
    }
    for(int i=0; i<5; ++i) {
        totalfit->SetParameter(omegaOffset+i, omegafitfunc->GetParameter(i));
        totalfit->SetParameter(phiOffset+i, phifitfunc->GetParameter(i));
    }

    // Now apply limits. If the current value is outside, ROOT will still warn, 
    // so we clamp the values to be safe.
    auto clamp = [](double val, double low, double high) {
        if (val <= low) return low + 0.0001;
        if (val >= high) return high - 0.0001;
        return val;
    };

    if (!usePol2Background) {
        totalfit->SetParameter(0, clamp(totalfit->GetParameter(0),
                                        kExpBackgroundPositiveMin,
                                        expBackgroundNormalizationMax));
        totalfit->SetParLimits(0, kExpBackgroundPositiveMin,
                               expBackgroundNormalizationMax);
        totalfit->SetParameter(1, clamp(totalfit->GetParameter(1),
                                        kExpBackgroundPositiveMin,
                                        kExpBackgroundSlopeMax));
        totalfit->SetParLimits(1, kExpBackgroundPositiveMin,
                               kExpBackgroundSlopeMax);
    }

    totalfit->SetParameter(omegaOffset, std::max(totalfit->GetParameter(omegaOffset), 1.0));
    totalfit->SetParLimits(omegaOffset, cbNormalizationMin, cbNormalizationMax);
    totalfit->SetParameter(phiOffset, std::max(totalfit->GetParameter(phiOffset), 1.0));
    totalfit->SetParLimits(phiOffset, cbNormalizationMin, cbNormalizationMax);

    totalfit->SetParameter(omegaOffset + 1, clamp(totalfit->GetParameter(omegaOffset + 1), 0.75, 0.85));
    totalfit->SetParLimits(omegaOffset + 1, 0.75, 0.85);
    totalfit->SetParameter(phiOffset + 1, clamp(totalfit->GetParameter(phiOffset + 1), 0.9, 1.1));
    totalfit->SetParLimits(phiOffset + 1, 0.9, 1.1);

    totalfit->SetParameter(omegaOffset + 2, clamp(totalfit->GetParameter(omegaOffset + 2), kPeakSigmaMin, kPeakSigmaMax));
    totalfit->SetParLimits(omegaOffset + 2, kPeakSigmaMin, kPeakSigmaMax);
    totalfit->SetParameter(phiOffset + 2, clamp(totalfit->GetParameter(phiOffset + 2), kPeakSigmaMin, kPeakSigmaMax));
    totalfit->SetParLimits(phiOffset + 2, kPeakSigmaMin, kPeakSigmaMax);

    totalfit->SetParameter(omegaOffset + 3, clamp(totalfit->GetParameter(omegaOffset + 3), 0.5, 3.0));
    totalfit->SetParLimits(omegaOffset + 3, 0.5, 3.0);
    totalfit->SetParameter(phiOffset + 3, clamp(totalfit->GetParameter(phiOffset + 3), 0.5, 3.0));
    totalfit->SetParLimits(phiOffset + 3, 0.5, 3.0);

    const int omegaN = omegaOffset + 4;
    const int phiN = phiOffset + 4;
    TFitResultPtr fitRes;
    double backgroundMassPivot = 0.0;
    if (retryTailSeeds) {
        totalfit->SetParLimits(omegaN, tailNMin, tailNMax);
        totalfit->SetParLimits(phiN, tailNMin, tailNMax);
        fitRes = FitWithTailSeeds(*Sig, *totalfit, omegaN, phiN, stagedShapeFit);
    } else {
        for (const int index : {omegaN, phiN}) {
            totalfit->SetParameter(index, clamp(totalfit->GetParameter(index), 1.0, 10.0));
            totalfit->SetParLimits(index, tailNMin, tailNMax);
        }
        if (mcTails) {
            FixCrystalBallTail(*totalfit, omegaOffset, (*mcTails)[0]);
            FixCrystalBallTail(*totalfit, phiOffset, (*mcTails)[1]);
        }
        TF1 initial(*totalfit);
        initial.SetName("totalfit_initial");
        initial.Write();
        if (retryFailedFit) {
            CrystalBallFitAttempt attempt;
            TTree diagnostics("nominalFitAttempts", "Full-model nominal fit attempts and seed stage");
            attempt.Bind(diagnostics);
            int selectedAttempt = -1;
            fitRes = FitCrystalBallWithCenteredBackground(*Sig, *totalfit, initial, omegaOffset,
                                                          backgroundMassPivot, diagnostics,
                                                          attempt, selectedAttempt, searchMultipleStarts);
            diagnostics.Write();
            TParameter<int>("nominalFitSelectedAttempt", selectedAttempt).Write();
            TParameter<double>("backgroundMassPivot", backgroundMassPivot).Write();
            auto* attached = static_cast<TF1*>(totalfit->Clone());
            attached->SetParent(Sig);
            Sig->GetListOfFunctions()->Add(attached);
        } else {
            fitRes = Sig->Fit("totalfit", fitOptions);
        }
    }
    if (fitRes.Get()) fitRes->Write("fitResult");
    (new TParameter<int>("backgroundModel", usePol2Background ? 1 : 0))->Write();
    
    // Save Peak-only histogram by subtracting final BG (raw counts)
    TH1 *SigOnly = dynamic_cast<TH1 *>(Sig->Clone("LikeSignSig_PeakOnly"));
    SigOnly->SetTitle("Signal after subtracting final BG");
    SigOnly->GetListOfFunctions()->Clear(); // Remove any associated fit functions
    TF1 *fBG_final = new TF1("fBG_final",
                              CrystalBallBackgroundFormula(usePol2Background ? 1 : 0, backgroundMassPivot).Data(),
                              kBackgroundFitMassMin, kBackgroundFitMassMax);
    for (int i = 0; i < backgroundParameterCount; ++i) {
        fBG_final->SetParameter(i, totalfit->GetParameter(i));
    }
    for (int bin = 1; bin <= SigOnly->GetNbinsX(); ++bin) {
        double binCenter = SigOnly->GetBinCenter(bin);
        SigOnly->SetBinContent(bin, SigOnly->GetBinContent(bin) - fBG_final->Eval(binCenter));
    }
    
    // Keep raw counts (do not normalize by event count and bin width)
    Sig->SetYTitle("Counts / (Mass bin)");
    SigOnly->SetYTitle("Counts / (Mass bin)");

    Sig->Write("LikeSignSig_fit");    totalfit->Write("totalfit");
    SigOnly->Write("LikeSignSig_PeakOnly");

    auto releaseFitObjects = [&]() {
        delete BGHistogram; delete SigHistogram; delete fitFunction; delete BGFunction;
        delete omegafitfunc; delete phifitfunc; delete totalfit; delete SigOnly; delete fBG_final;
    };
    if (!writeCanvases) {
        releaseFitObjects();
        return;
    }

    // Create a canvas with the LikeSign signal, total fit, and each fit component.
    TCanvas *cOverlay = new TCanvas(canvasName, canvasTitle, 960, 760);
    cOverlay->cd();
    cOverlay->SetMargin(0.14, 0.04, 0.12, 0.04);
    
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    Sig->SetLineColor(kBlack);
    Sig->SetMarkerColor(kBlack);
    Sig->SetMarkerStyle(20);
    Sig->SetMarkerSize(1.0);
    Sig->SetTitle("");
    Sig->GetYaxis()->SetTitle("Counts per Mass bin");
    Sig->GetXaxis()->SetRangeUser(0.2, 1.7);
    Sig->GetYaxis()->SetTitleSize(0.05);
    Sig->GetXaxis()->SetTitleSize(0.05);
    Sig->GetYaxis()->SetLabelSize(0.045);
    Sig->GetXaxis()->SetLabelSize(0.045);
    Sig->GetYaxis()->SetTitleOffset(1.2);
    Sig->GetXaxis()->SetTitleOffset(1.05);
    Sig->GetXaxis()->SetNdivisions(510);
    Sig->GetYaxis()->SetNdivisions(510);
    Sig->SetMaximum(Sig->GetMaximum() * 1.70);
    Sig->SetMinimum(0.0);
    // Draw only the explicit total-fit curve, not ROOT's attached copy.
    auto* attachedTotalFit = Sig->GetFunction("totalfit");
    const bool attachedFitWasHidden = attachedTotalFit && attachedTotalFit->TestBit(TF1::kNotDraw);
    if (attachedTotalFit) attachedTotalFit->SetBit(TF1::kNotDraw);
    Sig->Draw("E");
    Sig->GetXaxis()->SetMoreLogLabels(kFALSE);
    gPad->SetTicks(1, 1);

    // --- Draw Fit Components ---
    TF1 *fBG_draw = new TF1("fBG_draw",
                             CrystalBallBackgroundFormula(usePol2Background ? 1 : 0, backgroundMassPivot).Data(),
                             kBackgroundFitMassMin, kBackgroundFitMassMax);
    for (int i = 0; i < backgroundParameterCount; ++i) {
        fBG_draw->SetParameter(i, totalfit->GetParameter(i));
    }
    fBG_draw->SetLineColor(kRed); fBG_draw->SetLineStyle(2); fBG_draw->SetLineWidth(3);

    TF1 *fOmega_draw = new TF1("fOmega_draw", "crystalball", kBackgroundFitMassMin, kBackgroundFitMassMax);
    for(int i=0; i<5; ++i) fOmega_draw->SetParameter(i, totalfit->GetParameter(omegaOffset+i));
    fOmega_draw->SetLineColor(kOrange+7); fOmega_draw->SetLineStyle(7); fOmega_draw->SetLineWidth(3);

    TF1 *fPhi_draw = new TF1("fPhi_draw", "crystalball", kBackgroundFitMassMin, kBackgroundFitMassMax);
    for(int i=0; i<5; ++i) fPhi_draw->SetParameter(i, totalfit->GetParameter(phiOffset+i));
    fPhi_draw->SetLineColor(kGreen+2); fPhi_draw->SetLineStyle(7); fPhi_draw->SetLineWidth(3);

    fBG_draw->Draw("SAME"); fOmega_draw->Draw("SAME"); fPhi_draw->Draw("SAME");
    totalfit->SetLineColor(kBlue); totalfit->SetLineWidth(4);
    totalfit->Draw("SAME");

    TLegend *legOverlay = new TLegend(0.60, 0.69, 0.90, 0.90);
    legOverlay->SetBorderSize(0);
    legOverlay->SetFillStyle(0);
    legOverlay->SetTextSize(0.04);
    legOverlay->AddEntry(Sig, "Data", "lep");
    legOverlay->AddEntry(totalfit, "Total fit", "l");
    legOverlay->AddEntry(fBG_draw, "Background", "l");
    legOverlay->AddEntry(fPhi_draw, "Crystal Ball: #phi", "l");
    legOverlay->AddEntry(fOmega_draw, "Crystal Ball: #omega", "l");
    legOverlay->Draw();

    TLatex *latex = new TLatex();
    latex->SetNDC();
    latex->SetTextFont(42);
    latex->SetTextSize(0.038);
    latex->DrawLatex(0.18, 0.80, "p-p, #sqrt{#it{s}}=13.6 TeV");
    latex->DrawLatex(0.18, 0.75, ptRangeLabel);
    latex->DrawLatex(0.18, 0.70, "-3.6 < #eta_{#mu} < -2.5, #it{p}_{T,#mu} > 0.3 GeV/#it{c}");
    latex->SetTextSize(0.030);
    //latex->DrawLatex(0.18, 0.69, Form("BG: N = %.3g, #lambda = %.4f", totalfit->GetParameter(0), totalfit->GetParameter(1)));
    //latex->DrawLatex(0.18, 0.65, Form("#omega: A = %.3g, #mu = %.4f, #sigma = %.4f, #alpha = %.3f, n = %.3f",
                                       //totalfit->GetParameter(2), totalfit->GetParameter(3), totalfit->GetParameter(4),
                                       //totalfit->GetParameter(5), totalfit->GetParameter(6)));
    //latex->DrawLatex(0.18, 0.61, Form("#phi: A = %.3g, #mu = %.4f, #sigma = %.4f, #alpha = %.3f, n = %.3f",
                                       //totalfit->GetParameter(7), totalfit->GetParameter(8), totalfit->GetParameter(9),
                                       //totalfit->GetParameter(10), totalfit->GetParameter(11)));

    cOverlay->Write();
    if (!pngPath.IsNull()) cOverlay->SaveAs(pngPath);
    if (attachedTotalFit) attachedTotalFit->SetBit(TF1::kNotDraw, attachedFitWasHidden);
    delete latex; delete cOverlay; delete legOverlay; delete fBG_draw; delete fOmega_draw; delete fPhi_draw;

    releaseFitObjects();
}

void Peakfit(TH1 *Sig, const TString &canvasName, const TString &canvasTitle,
             const TString &ptRangeLabel, const TString &pngPath,
             double ptMax, double /*nEvents*/ = -1, bool retryTailSeeds = false,
             bool stagedShapeFit = false, bool retryFailedFit = false)
{
    FitCrystalBallSpectrum(Sig, canvasName, canvasTitle, ptRangeLabel, pngPath, ptMax,
                           retryTailSeeds, stagedShapeFit, retryFailedFit, true);
}

void ProcessRapidityPeakFitTree(TDirectory *inputDir, TDirectory *outputDir)
{
    outputDir->cd();
    TObject *metadata;
    if ((metadata = inputDir->Get("ymin"))) metadata->Write("ymin");
    if ((metadata = inputDir->Get("ymax"))) metadata->Write("ymax");
    if ((metadata = inputDir->Get("sourceDirectory"))) metadata->Write("sourceDirectory");

    auto *likeSignSig = dynamic_cast<TH1 *>(inputDir->Get("LikeSignSig"));
    if (likeSignSig) {
        auto *ptMin = dynamic_cast<TParameter<double> *>(inputDir->Get("ptmin"));
        auto *ptMax = dynamic_cast<TParameter<double> *>(inputDir->Get("ptmax"));
        auto *nEvents = dynamic_cast<TParameter<double> *>(inputDir->Get("nEvents"));
        const TString ptRangeLabel = ptMin && ptMax
                                       ? Form("%.2f < #it{p}_{T,#mu#mu} < %.2f GeV/#it{c}",
                                              ptMin->GetVal(), ptMax->GetVal())
                                       : "#it{p}_{T,#mu#mu} range not available";
        Peakfit(likeSignSig,
                Form("Signal_Overlay_Canvas_%s", inputDir->GetName()),
                inputDir->GetName(),
                ptRangeLabel,
                "",
                ptMax ? ptMax->GetVal() : 0.0,
                nEvents ? nEvents->GetVal() : -1.0);
        if ((metadata = inputDir->Get("ptrange"))) metadata->Write("ptrange");
        if (ptMin) ptMin->Write("ptmin");
        if (ptMax) ptMax->Write("ptmax");
        if (nEvents) nEvents->Write("nEvents");
        return;
    }

    TIter next(inputDir->GetListOfKeys());
    TKey *key;
    while ((key = static_cast<TKey *>(next()))) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;
        auto *childInput = static_cast<TDirectory *>(key->ReadObj());
        auto *childOutput = outputDir->GetDirectory(childInput->GetName());
        if (!childOutput) childOutput = outputDir->mkdir(childInput->GetName());
        ProcessRapidityPeakFitTree(childInput, childOutput);
    }
}

void PeakFit_CrystalBall(TFile *input_Sig, const TString &inputHistogramName,
                         const TString &outputFileName,
                         const std::vector<std::pair<double, double>>& tailSeedRetryPtBins,
                         const std::pair<double, double>& stagedShapePtBin,
                         bool retryFailedFits, bool weightedFitPilot = false){
    TFile *outfile = new TFile(outputFileName, "RECREATE");
    TIter next(input_Sig->GetListOfKeys());
    TKey *key;
    while ((key = (TKey *)next())) {
        if (TString(key->GetClassName()) == "TDirectoryFile") {
            if (weightedFitPilot && TString(key->GetName()) != "dimuon_TTCAtrue_weight") continue;
            TDirectory *topDir = (TDirectory *)key->ReadObj();
            TDirectory *outTopDir = outfile->mkdir(topDir->GetName());
            std::vector<double> pt_vec, pt_err_vec;
            std::vector<double> omega_mean_vec, omega_mean_err_vec, omega_sigma_vec, omega_sigma_err_vec;
            std::vector<double> phi_mean_vec, phi_mean_err_vec, phi_sigma_vec, phi_sigma_err_vec;
            TIter nextPt(topDir->GetListOfKeys());
            TKey *keyPt;
            while ((keyPt = (TKey *)nextPt())) {
                if (TString(keyPt->GetClassName()) == "TDirectoryFile") {
                    const TString ptName = keyPt->GetName();
                    if (weightedFitPilot && std::none_of(kWeightedFitPilotPtBins.begin(), kWeightedFitPilotPtBins.end(),
                                                         [&](const char* bin) { return ptName == bin; })) continue;
                    if (inputHistogramName != "LikeSignSig" &&
                        TString(keyPt->GetName()) == "rapiditySlices") continue;
                    TDirectory *ptDir = (TDirectory *)keyPt->ReadObj();
                    TDirectory *outPtDir = outTopDir->mkdir(ptDir->GetName());
                    outPtDir->cd();
                    TH1 *LikeSignSig = dynamic_cast<TH1 *>(ptDir->Get(inputHistogramName));
                    TParameter<double> *pN = (TParameter<double> *)ptDir->Get("nEvents");
                    double nEvents = (pN) ? pN->GetVal() : -1;
                    if (LikeSignSig) {
                        TString canvasName = Form("Signal_Overlay_Canvas_%s_%s", topDir->GetName(), ptDir->GetName());
                        TString canvasTitle = ptDir->GetName();
                        TString ptRangeLabel = "#it{p}_{T,#mu#mu} range not available";
                        TObject *pPtMinObj = ptDir->Get("ptmin");
                        TObject *pPtMaxObj = ptDir->Get("ptmax");
                        TParameter<double> *pPtMin = dynamic_cast<TParameter<double> *>(pPtMinObj);
                        TParameter<double> *pPtMax = dynamic_cast<TParameter<double> *>(pPtMaxObj);
                        if (pPtMin && pPtMax) {
                            ptRangeLabel = Form("%.2f < #it{p}_{T,#mu#mu} < %.2f GeV/#it{c}",
                                                pPtMin->GetVal(), pPtMax->GetVal());
                        }
                        TString pngPath;
                        if (gPeakFitCrystalBallImageOutputEnabled) {
                            const TString pngDir = Form("PeakFit_CrystalBall_png/%s", topDir->GetName());
                            gSystem->mkdir(pngDir, kTRUE);
                            pngPath = Form("%s/%s.png", pngDir.Data(), ptDir->GetName());
                        }
                        const bool retryTailSeeds = pPtMin && pPtMax &&
                            std::any_of(tailSeedRetryPtBins.begin(), tailSeedRetryPtBins.end(), [&](const auto& bin) {
                                return std::abs(pPtMin->GetVal() - bin.first) < 1.e-6 &&
                                       std::abs(pPtMax->GetVal() - bin.second) < 1.e-6;
                            });
                        const bool stagedShapeFit = retryTailSeeds &&
                            std::abs(pPtMin->GetVal() - stagedShapePtBin.first) < 1.e-6 &&
                            std::abs(pPtMax->GetVal() - stagedShapePtBin.second) < 1.e-6;
                        Peakfit(LikeSignSig, canvasName, canvasTitle, ptRangeLabel, pngPath,
                                pPtMax ? pPtMax->GetVal() : 0.0, nEvents, retryTailSeeds,
                                stagedShapeFit, retryFailedFits);
                        TF1 *totalfit = dynamic_cast<TF1 *>(gDirectory->Get("totalfit"));
                        const auto* accepted = dynamic_cast<TParameter<int> *>(gDirectory->Get("tailSeedFitAccepted"));
                        if (totalfit && pPtMin && pPtMax && (!accepted || accepted->GetVal() == 1)) {
                            const auto *backgroundModel = dynamic_cast<TParameter<int> *>(gDirectory->Get("backgroundModel"));
                            const int omegaOffset = backgroundModel && backgroundModel->GetVal() == 1 ? 3 : 2;
                            const int phiOffset = omegaOffset + 5;
                            TParameter<double> *pPtRange = dynamic_cast<TParameter<double> *>(ptDir->Get("ptrange"));
                            if (pPtRange && pPtRange->GetVal() < 9.0) {
                                pt_vec.push_back(0.5 * (pPtMin->GetVal() + pPtMax->GetVal()));
                                pt_err_vec.push_back(0.5 * pPtRange->GetVal());
                                omega_mean_vec.push_back(totalfit->GetParameter(omegaOffset + 1));
                                omega_mean_err_vec.push_back(totalfit->GetParError(omegaOffset + 1));
                                omega_sigma_vec.push_back(totalfit->GetParameter(omegaOffset + 2));
                                omega_sigma_err_vec.push_back(totalfit->GetParError(omegaOffset + 2));
                                phi_mean_vec.push_back(totalfit->GetParameter(phiOffset + 1));
                                phi_mean_err_vec.push_back(totalfit->GetParError(phiOffset + 1));
                                phi_sigma_vec.push_back(totalfit->GetParameter(phiOffset + 2));
                                phi_sigma_err_vec.push_back(totalfit->GetParError(phiOffset + 2));
                            }
                        }
                    }
                    TObject *p;
                    if((p = ptDir->Get("ptrange"))) p->Write("ptrange");
                    if((p = ptDir->Get("ptmin"))) p->Write("ptmin");
                    if((p = ptDir->Get("ptmax"))) p->Write("ptmax");
                    if((p = ptDir->Get("nEvents"))) p->Write("nEvents");
                }
            }
            auto *inputRapiditySlices = dynamic_cast<TDirectory *>(topDir->Get("rapiditySlices"));
            if (!weightedFitPilot && inputRapiditySlices && inputHistogramName == "LikeSignSig") {
                auto *outputRapiditySlices = outTopDir->GetDirectory("rapiditySlices");
                if (!outputRapiditySlices) outputRapiditySlices = outTopDir->mkdir("rapiditySlices");
                ProcessRapidityPeakFitTree(inputRapiditySlices, outputRapiditySlices);
            }
            outTopDir->cd();
            if (!pt_vec.empty()) {
                auto saveParamGraphAndCanvas = [&](std::vector<double>& y, std::vector<double>& yerr,
                                                  const char* name, const char* title,
                                                  const char* ytitle, int color) {
                    TGraphErrors *gr = new TGraphErrors(pt_vec.size(), &pt_vec[0], &y[0], &pt_err_vec[0], &yerr[0]);
                    gr->SetName(name);
                    gr->SetTitle(Form("%s;#it{p}_{T,#mu#mu} (GeV/#it{c});%s", title, ytitle));
                    gr->SetMarkerStyle(20);
                    gr->SetMarkerColor(color);
                    gr->SetLineColor(color);
                    gr->Write();

                    TCanvas *c = new TCanvas(Form("%s_canvas", name), title, 800, 600);
                    c->SetGrid();
                    gr->Draw("APZ");
                    c->Write();
                    delete c;
                    delete gr;
                };

                saveParamGraphAndCanvas(omega_mean_vec, omega_mean_err_vec,
                                        "omega_mean_ptspectrum", "Omega Mean Mass", "Mean (GeV/#it{c}^{2})", kBlue);
                saveParamGraphAndCanvas(omega_sigma_vec, omega_sigma_err_vec,
                                        "omega_sigma_ptspectrum", "Omega Mass Width", "#sigma (GeV/#it{c}^{2})", kBlue);
                saveParamGraphAndCanvas(phi_mean_vec, phi_mean_err_vec,
                                        "phi_mean_ptspectrum", "Phi Mean Mass", "Mean (GeV/#it{c}^{2})", kRed);
                saveParamGraphAndCanvas(phi_sigma_vec, phi_sigma_err_vec,
                                        "phi_sigma_ptspectrum", "Phi Mass Width", "#sigma (GeV/#it{c}^{2})", kRed);
            }
        }
    }
    outfile->Close();
    delete outfile;
    std::cout << "Finish Crystal Ball fitting with alpha > 1 and n > 0 constraints" << std::endl;
}

void PeakFit_CrystalBall(TFile *input_Sig, const TString &inputHistogramName,
                         const TString &outputFileName,
                         const std::vector<std::pair<double, double>>& tailSeedRetryPtBins,
                         const std::pair<double, double>& stagedShapePtBin)
{
    PeakFit_CrystalBall(input_Sig, inputHistogramName, outputFileName, tailSeedRetryPtBins,
                        stagedShapePtBin, false);
}

void PeakFit_CrystalBall(TFile *input_Sig, const TString &inputHistogramName,
                         const TString &outputFileName,
                         const std::vector<std::pair<double, double>>& tailSeedRetryPtBins)
{
    PeakFit_CrystalBall(input_Sig, inputHistogramName, outputFileName, tailSeedRetryPtBins, {0.0, 0.0});
}

void PeakFit_CrystalBall(TFile *input_Sig, const TString &inputHistogramName, const TString &outputFileName)
{
    PeakFit_CrystalBall(input_Sig, inputHistogramName, outputFileName, {});
}

void PeakFit_CrystalBall(TFile *input_Sig, bool retryFailedFits)
{
    PeakFit_CrystalBall(input_Sig, "LikeSignSig", "PeakFit_CrystalBall_Results.root", {},
                        {0.0, 0.0}, retryFailedFits);
}

void PeakFit_CrystalBallWeightedPilot(TFile* input)
{
    PeakFit_CrystalBall(input, "LikeSignSig", "PeakFit_CrystalBall_Results.root", {},
                        {0.0, 0.0}, true, true);
}

void PeakFit_CrystalBall(TFile *input_Sig)
{
    PeakFit_CrystalBall(input_Sig, false);
}
