#include "PeakFit_CrystalBall_IntegralYield.C"

namespace
{
const TString kSavedFitInput = TString(kIntegralCorrectedYieldDirectory) + "/" + kIntegralYieldFitFile;
const TString kFitCanvasOutput = TString(kIntegralCorrectedYieldDirectory) + "/PeakFit_CrystalBall_IntegralYield_Canvases.root";

int WriteSavedIntegralFitCanvases(TDirectory& input, TDirectory& output, const TString& selection = "")
{
    if (input.GetKey("LikeSignSig_fit") || input.GetKey("totalfit")) {
        if (WriteIntegralFitCanvas(input, output, selection)) return 1;
        std::cerr << "Could not draw saved fit in " << input.GetPath() << '\n';
        return 0;
    }

    int written = 0;
    TIter next(input.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (key != input.GetKey(key->GetName())) continue;
        auto* childInput = input.GetDirectory(key->GetName());
        if (!childInput) continue;
        auto* childOutput = output.mkdir(key->GetName());
        if (!childOutput) {
            std::cerr << "Cannot create canvas directory for " << childInput->GetPath() << '\n';
            continue;
        }
        written += WriteSavedIntegralFitCanvases(*childInput, *childOutput,
                                                selection.IsNull() ? TString(key->GetName()) : selection);
    }
    return written;
}
} // namespace

void PlotCrystalBallIntegralFits()
{
    TFile input(kSavedFitInput, "READ");
    if (input.IsZombie()) return;
    TFile output(kFitCanvasOutput, "NEW");
    if (output.IsZombie()) return;
    const int written = WriteSavedIntegralFitCanvases(input, output);
    output.Close();
    if (written == 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "Could not save fit canvases to " << kFitCanvasOutput << '\n';
        return;
    }
    std::cout << "Wrote " << written << " fit canvases to " << kFitCanvasOutput << '\n';
}
