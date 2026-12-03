#include "PeakFit_CrystalBall_IntegralYield.C"
#include "PlotCrystalBallYieldMethods.C"
#include "../include/CrystalBallWindowYield.h"

namespace
{
constexpr char kFixedWindowYieldOutput[] = "Yield_Results_CrystalBall_Fixed3SigmaIntegral.root";

bool WriteFixedWindowIntegral(TDirectory& input, TDirectory& output)
{
    auto* signal = input.Get<TH1>("LikeSignSig_fit");
    const auto* total = input.Get<TF1>("totalfit");
    const auto* fit = input.Get<TFitResult>("fitResult");
    const auto* model = input.Get<TParameter<int>>("backgroundModel");
    if (!signal || signal->GetDimension() != 1 || !total || !model ||
        (model->GetVal() != 0 && model->GetVal() != 1) ||
        CrystalBallFitRejection(fit, *total) != 0 || fit->CovMatrixStatus() != 3) return false;

    const int omegaOffset = model->GetVal() == 1 ? 3 : 2;
    const int phiOffset = omegaOffset + kSignalCrystalBallParameters;
    const unsigned int nParameters = phiOffset + kSignalCrystalBallParameters;
    if (fit->NPar() != nParameters || fit->Errors().size() != nParameters ||
        static_cast<unsigned int>(total->GetNpar()) != nParameters) return false;

    const auto& axis = *signal->GetXaxis();
    const double binWidth = IntegralYieldMassBinWidth(axis);
    if (!std::isfinite(binWidth) || binWidth <= 0.0) return false;

    TDirectory::TContext context(&output);
    for (const char* name : {"ptmin", "ptmax", "ptrange", "nEvents"}) {
        if (auto* metadata = input.Get(name)) metadata->Write(name);
    }
    TParameter<double>("massBinWidth", binWidth).Write();
    bool wroteYield = false;
    for (const auto& [particle, offset] :
         {std::pair{"omega", omegaOffset}, std::pair{"phi", phiOffset}}) {
        const double sigma = total->GetParameter(offset + 2);
        if (!std::isfinite(sigma) || sigma <= 0.0) continue;
        const auto [first, last] = CrystalBallWindowYield::FindPeakWindowBins(
            *signal, *total, offset, kNominalPeakWindowSigmas);
        if (first < 1 || last < first || last > axis.GetNbins()) continue;

        // Use the complete mass bins counted by the data window, with the limits held fixed.
        const double low = axis.GetBinLowEdge(first);
        const double high = axis.GetBinUpEdge(last);
        double yield = 0.0, error = 0.0;
        if (!CalculateCrystalBallIntegralYield(particle, *fit, offset, binWidth,
                                               yield, error, low, high)) {
            std::cerr << "Integral error unavailable for " << particle << " in " << input.GetPath() << '\n';
            continue;
        }
        TParameter<double>(Form("%s_mass_min", particle), low).Write();
        TParameter<double>(Form("%s_mass_max", particle), high).Write();
        TParameter<double>(Form("%s_yield", particle), yield).Write();
        TParameter<double>(Form("%s_yield_err", particle), error).Write();
        wroteYield = true;
    }
    return wroteYield;
}

int WriteFixedWindowIntegrals(TDirectory& input, TDirectory& output)
{
    if (input.GetKey("ptmin") || input.GetKey("LikeSignSig_fit")) {
        TDirectory::TContext context(&output);
        const bool valid = WriteFixedWindowIntegral(input, output);
        TParameter<int>("fixedWindowIntegralValid", valid).Write();
        if (!valid) std::cerr << "Skipped fixed-window integral in " << input.GetPath() << '\n';
        return valid;
    }
    int written = 0;
    TIter next(input.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (key != input.GetKey(key->GetName())) continue;
        auto* child = input.GetDirectory(key->GetName());
        if (!child) continue;
        auto* destination = output.mkdir(key->GetName());
        if (!destination) {
            std::cerr << "Could not create output for " << child->GetPath() << '\n';
            continue;
        }
        written += WriteFixedWindowIntegrals(*child, *destination);
    }
    return written;
}
} // namespace

void CrystalBallFixedWindowIntegralYield()
{
    const TString resultDir = TString(kIntegralCorrectedYieldDirectory) + "/";
    TFile input(resultDir + kIntegralYieldFitFile, "READ");
    if (input.IsZombie()) return;
    TFile output(resultDir + kFixedWindowYieldOutput, "NEW");
    if (output.IsZombie()) return;

    output.cd();
    TParameter<int>("fixedIntegralWindowSigmas", kNominalPeakWindowSigmas).Write();
    TNamed("rawYieldErrorMethod", "TF1::IntegralError with nominal mean +/- n*sigma mass-bin edges held fixed").Write();
    const int written = WriteFixedWindowIntegrals(input, output);
    output.cd();
    TParameter<int>("nBinsWithFixedWindowIntegrals", written).Write();

    const TString toyPath = resultDir + CrystalBallYieldComparison::kWindowToyYieldFile;
    int overlays = 0;
    if (written > 0 && !gSystem->AccessPathName(toyPath, kReadPermission)) {
        TFile toy(toyPath, "READ");
        if (!toy.IsZombie()) overlays = CrystalBallYieldComparison::WriteYieldSpectra(toy, output, output);
    }
    output.Close();
    if (written == 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "No usable fixed-window integral output in " << resultDir << kFixedWindowYieldOutput << '\n';
        return;
    }
    std::cout << "Wrote " << written << " bins with fixed-window integrals and " << overlays
              << " overlays to " << resultDir << kFixedWindowYieldOutput << '\n';
}
