#include <TDirectory.h>
#include <TNamed.h>

#include "../include/CrystalBallIntegralYield.h"
#include "../include/CrystalBallWindowYield.h"
#include "../src/03_PeakFit_CrystalBall.cxx"
#include "PlotCrystalBallYieldMethods.C"

namespace
{
using namespace CrystalBallWindowYield;

const TString kWindowFitInput = TString(kIntegralCorrectedYieldDirectory) + "/" + kIntegralYieldFitFile;
const TString kWindowYieldOutput = TString(kIntegralCorrectedYieldDirectory) + "/" +
                                  CrystalBallYieldComparison::kWindowToyYieldFile;
constexpr int kCrystalBallParameterCount = 5;

bool WriteWindowToyYield(TDirectory& input, TDirectory& output, TH1& signal, TRandom3& random)
{
    const auto* total = input.Get<TF1>("totalfit");
    const auto* result = input.Get<TFitResult>("fitResult");
    const auto* model = input.Get<TParameter<int>>("backgroundModel");
    const auto* pivot = input.Get<TParameter<double>>("backgroundMassPivot");
    const auto* seed = input.Get<TF1>("totalfit_initial");
    if (!total || !model || (model->GetVal() != 0 && model->GetVal() != 1) ||
        (pivot && !seed) || CrystalBallFitRejection(result, *total) != 0) return false;

    const int omegaOffset = model->GetVal() == 1 ? 3 : 2;
    const int phiOffset = omegaOffset + kCrystalBallParameterCount;
    const int nParameters = phiOffset + kCrystalBallParameterCount;
    if (total->GetNpar() != nParameters || (seed && seed->GetNpar() != nParameters)) return false;

    const double massPivot = pivot ? pivot->GetVal() : 0.0;
    TF1 background("window_residual_background", CrystalBallBackgroundFormula(model->GetVal(), massPivot),
                   total->GetXmin(), total->GetXmax(), TF1::EAddToList::kNo);
    background.SetParameters(total->GetParameters());
    const auto omega = CountPeakWindow(signal, background, *total, omegaOffset, kNominalPeakWindowSigmas);
    const auto phi = CountPeakWindow(signal, background, *total, phiOffset, kNominalPeakWindowSigmas);
    if (!std::isfinite(omega.yield) || !std::isfinite(phi.yield)) return false;

    Yield nominal{omega.yield, 0.0, omega.background, phi.yield, 0.0, phi.background};
    TDirectory::TContext directory(&output);
    const int accepted = PropagateYieldErrors(signal, *total, seed, model->GetVal(), pivot,
                                              random, nominal);
    TParameter<int>("rawYieldAcceptedToys", accepted).Write();
    if (accepted < kMinimumAcceptedYieldToys ||
        !std::isfinite(nominal.Omega_yield_err) || !std::isfinite(nominal.Phi_yield_err)) {
        std::cerr << "Toy uncertainty unavailable in " << input.GetPath() << " ("
                  << accepted << "/" << kYieldToyCount << " accepted)\n";
        return false;
    }

    for (const char* name : {"ptmin", "ptmax", "ptrange", "nEvents"}) {
        if (auto* metadata = input.Get(name)) metadata->Write(name);
    }
    TParameter<double>("omega_yield", nominal.Omega_yield).Write();
    TParameter<double>("omega_yield_err", nominal.Omega_yield_err).Write();
    TParameter<double>("omega_bg_under_peak", nominal.Omega_bg).Write();
    TParameter<double>("phi_yield", nominal.Phi_yield).Write();
    TParameter<double>("phi_yield_err", nominal.Phi_yield_err).Write();
    TParameter<double>("phi_bg_under_peak", nominal.Phi_bg).Write();
    return true;
}

void ProcessWindowToyYields(TDirectory& input, TDirectory& output, TRandom3& random,
                            int& written, int& rejected)
{
    if (input.GetKey("ptmin") || input.GetKey("LikeSignSig_fit")) {
        TDirectory::TContext directory(&output);
        auto* signal = input.Get<TH1>("LikeSignSig_fit");
        const bool valid = signal && WriteWindowToyYield(input, output, *signal, random);
        TParameter<int>("windowToyYieldValid", valid).Write();
        if (valid) {
            ++written;
        } else {
            ++rejected;
            std::cerr << "Skipped " << input.GetPath() << '\n';
        }
        return;
    }

    TIter next(input.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (key != input.GetKey(key->GetName())) continue;
        auto* childInput = input.GetDirectory(key->GetName());
        if (!childInput) continue;
        auto* childOutput = output.mkdir(key->GetName());
        if (!childOutput) {
            ++rejected;
            std::cerr << "Could not create output for " << childInput->GetPath() << '\n';
            continue;
        }
        ProcessWindowToyYields(*childInput, *childOutput, random, written, rejected);
    }
}
} // namespace

void CrystalBallMassWindowToyYield()
{
    using CrystalBallWindowYield::kMinimumAcceptedYieldToys;
    using CrystalBallWindowYield::kYieldToyCount;
    using CrystalBallWindowYield::kYieldToySeed;
    TFile input(kWindowFitInput, "READ");
    if (input.IsZombie()) return;
    TFile output(kWindowYieldOutput, "NEW");
    if (output.IsZombie()) return;

    output.cd();
    TNamed("rawYieldDefinition", "Sum data minus fitted residual continuum over the inclusive mass bins containing mean +/- n*sigma").Write();
    TNamed("rawYieldErrorMethod", "Independent Gaussian input bins; refit and count each toy in its own mass window; sample standard deviation").Write();
    TParameter<int>("massWindowSigmas", kNominalPeakWindowSigmas).Write();
    TParameter<int>("rawYieldToyCount", kYieldToyCount).Write();
    TParameter<int>("rawYieldMinimumAcceptedToys", kMinimumAcceptedYieldToys).Write();
    TParameter<int>("rawYieldToySeed", kYieldToySeed).Write();

    TRandom3 random(kYieldToySeed);
    int written = 0, rejected = 0;
    ProcessWindowToyYields(input, output, random, written, rejected);
    output.cd();
    TParameter<int>("nValidWindowToyYields", written).Write();
    TParameter<int>("nRejectedWindowToyYields", rejected).Write();
    if (written > 0 && CrystalBallYieldComparison::WriteYieldSpectra(output, input, output) == 0) {
        std::cerr << "No yield-method overlay was saved in " << kWindowYieldOutput << '\n';
    }
    output.Close();
    if (written == 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "No usable window-toy output in " << kWindowYieldOutput << '\n';
        return;
    }
    std::cout << "Wrote " << written << " valid bins and marked " << rejected
              << " rejected bins in " << kWindowYieldOutput << '\n';
}
