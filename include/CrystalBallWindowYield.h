#ifndef CRYSTALBALLWINDOWYIELD_H
#define CRYSTALBALLWINDOWYIELD_H

#include <TF1.h>
#include <TH1.h>
#include <TParameter.h>
#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <utility>

#include "CrystalBallFitRetry.h"

class TFile;
#include "myAnalysis.h"

struct Yield {
    double Omega_yield;
    double Omega_yield_err;
    double Omega_bg;
    double Phi_yield;
    double Phi_yield_err;
    double Phi_bg;
};

namespace CrystalBallWindowYield
{
struct PeakWindowCount {
    double yield = 0.0;
    double variance = 0.0;
    double background = 0.0;
};

inline std::pair<int, int> FindPeakWindowBins(TH1& signal, const TF1& totalFit,
                                               int peakOffset, int windowSigmas)
{
    const double mean = totalFit.GetParameter(peakOffset + 1);
    const double width = windowSigmas * totalFit.GetParameter(peakOffset + 2);
    return {signal.FindBin(mean - width), signal.FindBin(mean + width)};
}

inline PeakWindowCount CountPeakWindow(TH1& signal, const TF1& background,
                                      const TF1& totalFit, int peakOffset, int windowSigmas)
{
    const auto [first, last] = FindPeakWindowBins(signal, totalFit, peakOffset, windowSigmas);
    PeakWindowCount count;
    for (int bin = first; bin <= last; ++bin) {
        const double bg = background.Eval(signal.GetBinCenter(bin));
        const double error = signal.GetBinError(bin);
        count.yield += signal.GetBinContent(bin) - bg;
        count.background += bg;
        count.variance += error * error;
    }
    return count;
}

inline constexpr int kYieldToyCount = 300;
inline constexpr int kMinimumAcceptedYieldToys = 270;
inline constexpr int kYieldToySeed = 24197;
using AdditionalWindowYields = std::array<Yield, kAdditionalPeakWindowSigmas.size()>;

struct ToyYieldMoments {
    double mean = 0.0;
    double sumSquaredDifferences = 0.0;

    void Add(double value, int count)
    {
        const double difference = value - mean;
        mean += difference / count;
        sumSquaredDifferences += difference * (value - mean);
    }

    double StandardDeviation(int count) const
    {
        return std::sqrt(std::max(0.0, sumSquaredDifferences) / (count - 1));
    }
};

inline int PropagateYieldErrors(TH1& signal, const TF1& nominalFit, const TF1* prefitSeed, int backgroundModel,
                         const TParameter<double>* backgroundPivot,
                         TRandom3& random, Yield& nominal, AdditionalWindowYields* additional = nullptr)
{
    const int omegaOffset = backgroundModel == 1 ? 3 : 2;
    const int phiOffset = omegaOffset + 5;
    TF1 legacyBackground("yieldToyBackground", CrystalBallBackgroundFormula(backgroundModel).Data(),
                         0.6, 1.4, TF1::EAddToList::kNo);
    TF1 centeredBackground("yieldToyCenteredBackground",
                           CrystalBallBackgroundFormula(backgroundModel, kCrystalBallBackgroundMassPivot).Data(),
                           0.6, 1.4, TF1::EAddToList::kNo);
    const double nominalPivot = backgroundPivot ? backgroundPivot->GetVal() : 0.0;
    double toyPivot = nominalPivot;
    TF1 toyFit(nominalFit);
    toyFit.SetName("yieldToyTotalFit");
    std::unique_ptr<TH1> toy(static_cast<TH1*>(signal.Clone("yieldToySpectrum")));
    toy->SetDirectory(nullptr);

    constexpr std::size_t windowCount = 1 + kAdditionalPeakWindowSigmas.size();
    std::array<int, windowCount> windows{};
    windows.front() = kNominalPeakWindowSigmas;
    std::copy(kAdditionalPeakWindowSigmas.begin(), kAdditionalPeakWindowSigmas.end(), windows.begin() + 1);
    const std::size_t activeWindows = additional ? windows.size() : 1;
    std::array<ToyYieldMoments, windowCount> omegaMoments{}, phiMoments{};
    CrystalBallFitAttempt attempt;
    TTree diagnostics("rawYieldToyFitAttempts", "Fit attempts for each raw yield toy");
    attempt.Bind(diagnostics);
    constexpr std::array<const char*, 6> rejectionLabels = {
        "no fit result", "nonzero fit status", "invalid fit", "no NDF",
        "invalid chi2 or parameters", "invalid counted yield"};
    TH1I rejectedToys("rawYieldRejectedToys", "Rejected toys by last attempt or invalid yield",
                      rejectionLabels.size(), 0.5, rejectionLabels.size() + 0.5);
    rejectedToys.SetDirectory(nullptr);
    for (std::size_t i = 0; i < rejectionLabels.size(); ++i) {
        rejectedToys.GetXaxis()->SetBinLabel(i + 1, rejectionLabels[i]);
    }
    int accepted = 0;
    int acceptedAfterRetry = 0;

    for (int trial = 0; trial < kYieldToyCount; ++trial) {
        // Fit and count the same fluctuated spectrum to preserve their statistical dependence.
        for (int bin = 1; bin <= signal.GetNbinsX(); ++bin) {
            const double error = signal.GetBinError(bin);
            const double content = signal.GetBinContent(bin);
            toy->SetBinContent(bin, error > 0.0 ? random.Gaus(content, error) : content);
            toy->SetBinError(bin, error);
        }
        if (toyPivot != nominalPivot) {
            toyFit = nominalFit;
            toyFit.SetName("yieldToyTotalFit");
            toyPivot = nominalPivot;
        }
        toyFit.SetParameters(nominalFit.GetParameters());
        toyFit.SetParErrors(nominalFit.GetParErrors());
        attempt.toy = trial;
        int selectedAttempt = -1;
        if (backgroundPivot && prefitSeed) {
            FitCrystalBallWithCenteredBackground(*toy, toyFit, *prefitSeed, omegaOffset, toyPivot,
                                                  diagnostics, attempt, selectedAttempt);
        } else {
            attempt.backgroundMassPivot = toyPivot;
            FitCrystalBallWithRetries(*toy, toyFit, prefitSeed, omegaOffset, diagnostics, attempt, selectedAttempt);
        }
        if (selectedAttempt < 0) {
            rejectedToys.Fill(attempt.reason);
            continue;
        }
        TF1& background = toyPivot == 0.0 ? legacyBackground : centeredBackground;
        background.SetParameters(toyFit.GetParameters());
        std::array<double, windowCount> omega{}, phi{};
        bool valid = true;
        for (std::size_t w = 0; w < activeWindows; ++w) {
            omega[w] = CountPeakWindow(*toy, background, toyFit, omegaOffset, windows[w]).yield;
            phi[w] = CountPeakWindow(*toy, background, toyFit, phiOffset, windows[w]).yield;
            valid = valid && std::isfinite(omega[w]) && std::isfinite(phi[w]);
        }
        if (!valid) {
            rejectedToys.Fill(rejectionLabels.size());
            continue;
        }
        ++accepted;
        if (selectedAttempt > 0) ++acceptedAfterRetry;
        for (std::size_t w = 0; w < activeWindows; ++w) {
            omegaMoments[w].Add(omega[w], accepted);
            phiMoments[w].Add(phi[w], accepted);
        }
    }

    diagnostics.Write();
    rejectedToys.Write();
    TParameter<int>("rawYieldToysAcceptedAfterRetry", acceptedAfterRetry).Write();
    if (accepted >= kMinimumAcceptedYieldToys) {
        nominal.Omega_yield_err = omegaMoments.front().StandardDeviation(accepted);
        nominal.Phi_yield_err = phiMoments.front().StandardDeviation(accepted);
        if (additional) {
            for (std::size_t w = 0; w < additional->size(); ++w) {
                (*additional)[w].Omega_yield_err = omegaMoments[w + 1].StandardDeviation(accepted);
                (*additional)[w].Phi_yield_err = phiMoments[w + 1].StandardDeviation(accepted);
            }
        }
    }
    return accepted;
}
} // namespace CrystalBallWindowYield

#endif
