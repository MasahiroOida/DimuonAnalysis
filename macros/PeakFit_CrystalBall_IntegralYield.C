#include <TDirectory.h>
#include <TNamed.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>

#include "../include/CrystalBallIntegralYield.h"
#include "../src/03_PeakFit_CrystalBall.cxx"

namespace
{
constexpr double kIntegralYieldPol2PtMax = 0.75; // GeV/c
constexpr int kSignalCrystalBallParameters = 5;

bool WriteIntegralFitCanvas(TDirectory& fitDir, TDirectory& output, const TString& selection)
{
    const auto* signal = fitDir.Get<TH1>("LikeSignSig_fit");
    const auto* savedTotal = fitDir.Get<TF1>("totalfit");
    const auto* backgroundModel = fitDir.Get<TParameter<int>>("backgroundModel");
    const auto* pivot = fitDir.Get<TParameter<double>>("backgroundMassPivot");
    const auto* ptMin = fitDir.Get<TParameter<double>>("ptmin");
    const auto* ptMax = fitDir.Get<TParameter<double>>("ptmax");
    if (!signal || !savedTotal || !backgroundModel || !ptMin || !ptMax) return false;

    const int model = backgroundModel->GetVal();
    if (model != 0 && model != 1) return false;
    const int omegaOffset = model == 1 ? 3 : 2;
    const int phiOffset = omegaOffset + kSignalCrystalBallParameters;
    if (savedTotal->GetNpar() != phiOffset + kSignalCrystalBallParameters) return false;
    const double massMin = savedTotal->GetXmin();
    const double massMax = savedTotal->GetXmax();
    if (!std::isfinite(massMin) || !std::isfinite(massMax) || massMin >= massMax) return false;
    const double massPivot = pivot ? pivot->GetVal() : 0.0;
    TF1 total(*savedTotal);
    total.AddToGlobalList(false);
    total.SetName("total_fit");
    TF1 background("residual_background", CrystalBallBackgroundFormula(model, massPivot),
                   massMin, massMax, TF1::EAddToList::kNo);
    TF1 omega("omega_peak", "crystalball", massMin, massMax, TF1::EAddToList::kNo);
    TF1 phi("phi_peak", "crystalball", massMin, massMax, TF1::EAddToList::kNo);
    background.SetParameters(total.GetParameters());
    omega.SetParameters(total.GetParameters() + omegaOffset);
    phi.SetParameters(total.GetParameters() + phiOffset);
    total.SetLineColor(kBlue + 1);
    total.SetLineStyle(kSolid);
    background.SetLineColor(kRed + 1);
    background.SetLineStyle(kDashed);
    omega.SetLineColor(kGreen + 2);
    omega.SetLineStyle(7);
    phi.SetLineColor(kOrange + 7);
    phi.SetLineStyle(9);

    TGraphErrors data;
    data.SetName("like_sign_subtracted_data");
    data.SetMarkerStyle(kFullCircle);
    data.SetMarkerColor(kBlack);
    data.SetLineColor(kBlack);
    double yMin = 0.0, yMax = 0.0;
    for (int bin = 1; bin <= signal->GetNbinsX(); ++bin) {
        const double mass = signal->GetBinCenter(bin);
        const double yield = signal->GetBinContent(bin);
        const double error = signal->GetBinError(bin);
        if (mass < massMin || mass > massMax || !std::isfinite(yield) || !std::isfinite(error)) continue;
        const int point = data.GetN();
        data.SetPoint(point, mass, yield);
        data.SetPointError(point, 0.0, error);
        yMin = std::min(yMin, yield - error);
        yMax = std::max(yMax, yield + error);
    }
    const int curvePoints = 400;
    for (auto* curve : {&total, &background, &omega, &phi}) {
        curve->SetNpx(curvePoints);
        curve->SetLineWidth(3);
        for (int i = 0; i <= curvePoints; ++i) {
            const double value = curve->Eval(massMin + (massMax - massMin) * i / curvePoints);
            if (!std::isfinite(value)) continue;
            yMin = std::min(yMin, value);
            yMax = std::max(yMax, value);
        }
    }
    if (data.GetN() == 0 || yMax <= yMin) return false;

    TDirectory::TContext context(&output);
    TString canvasName(fitDir.GetPath());
    const auto pathStart = canvasName.Index(":");
    if (pathStart >= 0) canvasName.Remove(0, pathStart + 1);
    canvasName.ReplaceAll("/", "_");
    canvasName.Prepend("c_integral_fit");
    TCanvas canvas(canvasName, "Like-sign-subtracted mass fit", 980, 780);
    canvas.SetMargin(0.15, 0.05, 0.13, 0.05);
    canvas.SetTicks(1, 1);
    canvas.SetGrid(0, 0);
    canvas.SetFrameLineColor(kBlack);
    const double span = yMax - yMin;
    auto* frame = canvas.DrawFrame(massMin, yMin - 0.06 * span, massMax, yMax + 0.67 * span);
    frame->GetXaxis()->SetTitle("#it{m}_{#mu#mu} (GeV/#it{c}^{2})");
    frame->GetYaxis()->SetTitle("Counts per mass bin");
    for (auto* axis : {frame->GetXaxis(), frame->GetYaxis()}) {
        axis->SetTitleSize(0.052);
        axis->SetLabelSize(0.042);
        axis->SetNdivisions(510);
    }
    frame->GetYaxis()->SetTitleOffset(1.30);

    background.Draw("SAME");
    omega.Draw("SAME");
    phi.Draw("SAME");
    total.Draw("SAME");
    data.Draw("PZ SAME");

    TLegend legend(0.62, 0.65, 0.93, 0.92);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.036);
    legend.AddEntry(&data, "Like-sign-subtracted data", "lep");
    legend.AddEntry(&total, "Total fit", "l");
    legend.AddEntry(&background, model == 1 ? "Residual background (pol2)"
                                            : "Residual background (exponential)", "l");
    legend.AddEntry(&omega, "#omega Crystal Ball", "l");
    legend.AddEntry(&phi, "#phi Crystal Ball", "l");
    legend.Draw();

    TLatex label;
    label.SetNDC();
    label.SetTextFont(42);
    label.SetTextSize(0.035);
    label.DrawLatex(0.18, 0.90, "pp, #sqrt{#it{s}} = 13.6 TeV");
    label.DrawLatex(0.18, 0.855, "TrackType: MFT-MCH-MID");
    TString selectionLabel = selection;
    if (selection == "dimuon") selectionLabel = "TTCA=true";
    if (selection == "dimuon_falseTTCA" || selection == "dimuon_TTCAfalse") selectionLabel = "TTCA=false";
    if (selection == "dimuon_Norm_N_TTCA" || selection == "dimuon_TTCAtrue_weight") selectionLabel = "TTCA=true_weight";
    label.DrawLatex(0.18, 0.81, selectionLabel);
    label.DrawLatex(0.18, 0.765, Form("%.2f #leq #it{p}_{T,#mu#mu} < %.2f GeV/#it{c}",
                                      ptMin->GetVal(), ptMax->GetVal()));
    const auto* fit = fitDir.Get<TFitResult>("fitResult");
    const auto* valid = fitDir.Get<TParameter<int>>("integralYieldValid");
    if (fit) {
        label.DrawLatex(0.18, 0.72, Form("Fit status: %d, covariance: %d", fit->Status(), fit->CovMatrixStatus()));
    }
    if (valid && valid->GetVal() == 0) label.DrawLatex(0.18, 0.675, "Integral yield unavailable");
    canvas.RedrawAxis();
    canvas.Modified();
    canvas.Update();
    return canvas.Write("fit_components_canvas") > 0;
}

double IntegralYieldMassBinWidth(const TAxis& axis, double massMin, double massMax)
{
    constexpr double tolerance = 1.e-10;
    if (axis.GetXmin() > massMin + tolerance || axis.GetXmax() < massMax - tolerance) return 0.0;

    const double width = axis.GetBinWidth(axis.FindFixBin((massMin + massMax) / 2.0));
    for (int bin = 1; bin <= axis.GetNbins(); ++bin) {
        if (axis.GetBinUpEdge(bin) <= massMin + tolerance ||
            axis.GetBinLowEdge(bin) >= massMax - tolerance) continue;
        if (std::abs(axis.GetBinWidth(bin) - width) > tolerance) return 0.0;
    }
    return width;
}

bool CalculateCrystalBallIntegralYield(const char* particle, const TFitResult& fit, int offset,
                                       double binWidth, double& yield, double& error,
                                       double massMin = kIntegralYieldMassMin,
                                       double massMax = kIntegralYieldMassMax)
{
    TF1 signal(particle, "crystalball", massMin, massMax,
               TF1::EAddToList::kNo);
    const double* parameters = fit.GetParams() + offset;
    signal.SetParameters(parameters);
    signal.SetParErrors(fit.Errors().data() + offset);

    // Match the component's parameter order to its block in the simultaneous fit.
    TMatrixDSym covariance(kSignalCrystalBallParameters);
    for (int row = 0; row < kSignalCrystalBallParameters; ++row) {
        for (int col = 0; col <= row; ++col) {
            covariance(row, col) = covariance(col, row) = fit.CovMatrix(offset + row, offset + col);
        }
    }

    // The histogram fit describes counts per bin, so divide both areas by the mass-bin width.
    yield = signal.Integral(massMin, massMax) / binWidth;
    error = signal.IntegralError(massMin, massMax, parameters,
                                 covariance.GetMatrixArray()) / binWidth;
    return std::isfinite(yield) && yield > 0.0 && std::isfinite(error) && error > 0.0;
}

CrystalBallTail FitMcCrystalBallTail(TDirectory& output, TFile& mcProjection, const TString& mcSelection,
                                     const TString& ptBin, const char* particle, double meanSeed, bool fixAlpha)
{
    const TString path = mcSelection + Form("/Reconstructed/%s/%s/SEPM", particle, ptBin.Data());
    TDirectory::TContext context(&output);
    TNamed("sourceHistogram", path.Data()).Write();
    const auto reject = [&](const char* reason) {
        output.cd();
        TParameter<int>("valid", 0).Write();
        TNamed("failureReason", reason).Write();
        std::cerr << reason << ": " << path << '\n';
        return CrystalBallTail{};
    };
    const auto* mcMass = mcProjection.Get<TH1>(path);
    if (!mcMass || mcMass->GetDimension() != 1) {
        return reject("Missing reconstructed mass histogram");
    }
    const double binWidth = IntegralYieldMassBinWidth(*mcMass->GetXaxis(), kIntegralYieldMassMin,
                                                      kIntegralYieldMassMax);
    if (!std::isfinite(binWidth) || binWidth <= 0.0) {
        return reject("Reconstructed mass binning is incompatible with the MC fit window");
    }

    std::unique_ptr<TH1> histogram(static_cast<TH1*>(mcMass->Clone("mcTailFitInput")));
    histogram->SetDirectory(nullptr);
    histogram->GetXaxis()->SetRange(0, 0);
    const TAxis& axis = *histogram->GetXaxis();
    constexpr double edgeTolerance = 1.e-6; // GeV/c^2
    const int first = axis.FindFixBin(kIntegralYieldMassMin + edgeTolerance);
    const int last = axis.FindFixBin(kIntegralYieldMassMax - edgeTolerance);
    double height = 0.0;
    bool weighted = false;
    for (int bin = first; bin <= last; ++bin) {
        const double content = histogram->GetBinContent(bin);
        const double error = histogram->GetBinError(bin);
        if (!std::isfinite(content) || content < 0.0 || !std::isfinite(error)) {
            return reject("Invalid reconstructed mass bin");
        }
        height = std::max(height, content);
        if (std::abs(error * error - content) > 1.e-6 * std::max(1.0, content)) weighted = true;
    }
    if (height <= 0.0) return reject("Empty reconstructed MC mass window");

    // Fit bin integrals so the finite mass bins and the low-count tail enter the MC calibration.
    const char* options = weighted ? "RQSNIWL" : "RQSNIL";
    TF1 shape("mcTailFit", "crystalball", kIntegralYieldMassMin, kIntegralYieldMassMax,
              TF1::EAddToList::kNo);
    shape.SetParLimits(0, 1.e-9, 10.0 * height);
    shape.SetParLimits(1, meanSeed - kPeakSigmaMax, meanSeed + kPeakSigmaMax);
    shape.SetParLimits(2, 0.1 * binWidth, 3.0 * kPeakSigmaMax);
    constexpr int alphaIndex = 3;
    constexpr int nIndex = 4;
    shape.SetParLimits(alphaIndex, tailAlphaMin, tailAlphaMax);
    shape.SetParLimits(nIndex, tailNMin, tailNMax);

    const RetryMinimizerOptions retryOptions;
    TFitResultPtr best;
    TF1 bestShape(shape);
    bool bestValid = false;
    double bestChi2 = std::numeric_limits<double>::infinity();
    for (const double nSeed : {1.5, 3.0, 4.5}) {
        TF1 candidate(shape);
        candidate.SetParameters(height, meanSeed, 0.02, 1.5, nSeed);
        const TFitResultPtr result = histogram->Fit(&candidate, options);
        if (!result.Get()) continue;
        const double nError = result->ParError(nIndex);
        const double n = result->Parameter(nIndex);
        const double alpha = result->Parameter(alphaIndex);
        const double alphaError = result->ParError(alphaIndex);
        const bool validAlpha = !fixAlpha ||
                                (std::isfinite(alpha) && alpha >= tailAlphaMin && alpha <= tailAlphaMax &&
                                 std::isfinite(alphaError) && alphaError > 0.0);
        const bool accepted = CrystalBallFitRejection(result.Get(), candidate) == 0 &&
                              result->CovMatrixStatus() == 3 && std::isfinite(n) &&
                              n >= tailNMin && n <= tailNMax && std::isfinite(nError) && nError > 0.0 && validAlpha;
        const double chi2 = std::isfinite(result->Chi2()) ? result->Chi2()
                                                          : std::numeric_limits<double>::infinity();
        if (!best.Get() || (accepted && !bestValid) || (accepted == bestValid && chi2 < bestChi2)) {
            best = result;
            bestShape = candidate;
            bestChi2 = chi2;
            bestValid = accepted;
        }
    }

    output.cd();
    TNamed("fitOptions", options).Write();
    if (best.Get()) {
        best->Write("fitResult");
        bestShape.Write("fitFunction");
    }
    if (!bestValid) return reject(fixAlpha ? "No valid Crystal Ball alpha and n" : "No valid Crystal Ball n");

    TParameter<int>("valid", 1).Write();
    const double n = best->Parameter(nIndex);
    const double alpha = best->Parameter(alphaIndex);
    constexpr double limitTolerance = 1.e-4;
    TParameter<double>("n", n).Write();
    TParameter<double>("nError", best->ParError(nIndex)).Write();
    TParameter<int>("nAtLimit", std::min(n - tailNMin, tailNMax - n) <= limitTolerance).Write();
    TParameter<double>("alpha", alpha).Write();
    TParameter<double>("alphaError", best->ParError(alphaIndex)).Write();
    TParameter<int>("alphaAtLimit", std::min(alpha - tailAlphaMin, tailAlphaMax - alpha) <= limitTolerance).Write();
    return {n, fixAlpha ? alpha : 0.0};
}

bool FitCrystalBallIntegralYields(TDirectory& output, TH1& input, double ptMax,
                                  const std::array<CrystalBallTail, 2>* mcTails)
{
    const double binWidth = IntegralYieldMassBinWidth(*input.GetXaxis(),
                                                      std::min(kBackgroundFitMassMin, kIntegralYieldMassMin),
                                                      std::max(kBackgroundFitMassMax, kIntegralYieldMassMax));
    if (input.GetDimension() != 1 || !std::isfinite(binWidth) || binWidth <= 0.0) {
        std::cerr << output.GetPath() << " requires uniform mass bins covering the fit and integral ranges\n";
        return false;
    }

    std::unique_ptr<TH1> signal(static_cast<TH1*>(input.Clone("IntegralYieldFitInput")));
    signal->SetDirectory(nullptr);
    signal->GetXaxis()->SetRange(0, 0);
    TDirectory::TContext context(&output);
    constexpr bool searchMultipleStarts = true;
    FitCrystalBallSpectrum(signal.get(), "", "", "", "", ptMax,
                           false, false, true, false, searchMultipleStarts, mcTails);

    const auto* total = output.Get<TF1>("totalfit");
    const auto* fit = output.Get<TFitResult>("fitResult");
    const auto* background = output.Get<TParameter<int>>("backgroundModel");
    if (!total || !fit || !background || CrystalBallFitRejection(fit, *total) != 0 ||
        fit->CovMatrixStatus() != 3) {
        std::cerr << output.GetPath() << " has no valid simultaneous fit with an accurate covariance\n";
        return false;
    }

    const int omegaOffset = background->GetVal() == 1 ? 3 : 2;
    const int phiOffset = omegaOffset + kSignalCrystalBallParameters;
    const unsigned int nParameters = phiOffset + kSignalCrystalBallParameters;
    if (fit->NPar() != nParameters || fit->Errors().size() != nParameters) {
        std::cerr << output.GetPath() << " has incompatible fit parameters\n";
        return false;
    }

    if (mcTails) {
        const auto matches = [&](int index, double value) {
            return value <= 0.0 || (fit->IsParameterFixed(index) && fit->Parameter(index) == value);
        };
        for (std::size_t peak = 0; peak < mcTails->size(); ++peak) {
            const int offset = peak == 0 ? omegaOffset : phiOffset;
            const auto& tail = (*mcTails)[peak];
            if (!matches(offset + 3, tail.alpha) || !matches(offset + 4, tail.n)) {
                std::cerr << output.GetPath() << " has fitted tail values inconsistent with the MC calibration\n";
                return false;
            }
        }
    }

    double omegaYield = 0.0, omegaError = 0.0, phiYield = 0.0, phiError = 0.0;
    if (!CalculateCrystalBallIntegralYield("omega", *fit, omegaOffset, binWidth, omegaYield, omegaError) ||
        !CalculateCrystalBallIntegralYield("phi", *fit, phiOffset, binWidth, phiYield, phiError)) {
        std::cerr << output.GetPath() << " has an invalid Crystal Ball integral or integral error\n";
        return false;
    }
    output.cd();
    TParameter<double>("massBinWidth", binWidth).Write();
    TParameter<double>("omega_yield", omegaYield).Write();
    TParameter<double>("omega_yield_err", omegaError).Write();
    TParameter<double>("phi_yield", phiYield).Write();
    TParameter<double>("phi_yield_err", phiError).Write();
    return true;
}

void ProcessIntegralYieldDirectories(TDirectory& input, TDirectory& output, int& fitted, int& failed,
                                     TFile* mcProjection, bool fixMcAlpha, const TString& selection = "")
{
    TDirectory::TContext context(&output);
    for (const char* name : {"ptmin", "ptmax", "ptrange", "ymin", "ymax", "nEvents", "sourceDirectory"}) {
        if (auto* metadata = input.Get(name)) metadata->Write(name);
    }

    auto* signal = input.Get<TH1>("LikeSignSig");
    const auto* ptMin = input.Get<TParameter<double>>("ptmin");
    const auto* ptMax = input.Get<TParameter<double>>("ptmax");
    if (signal || ptMin || ptMax) {
        bool valid = false;
        if (!signal) {
            std::cerr << input.GetPath() << " has no LikeSignSig histogram\n";
        } else if (ptMin && ptMax && std::isfinite(ptMin->GetVal()) && std::isfinite(ptMax->GetVal()) &&
            ptMax->GetVal() > ptMin->GetVal()) {
            if (mcProjection) {
                TString mcSelection = GetEfficiencyDirectoryName(selection);
                if (!mcProjection->GetDirectory(mcSelection) && mcSelection.Contains("nodRcut")) {
                    mcSelection.ReplaceAll("nodRcut", "nodRut");
                }
                const TString ptBin = Form("Pt_%.2fto%.2f", ptMin->GetVal(), ptMax->GetVal());
                auto* omegaOutput = output.mkdir("mcTailFit/Omega", "", true);
                auto* phiOutput = output.mkdir("mcTailFit/Phi", "", true);
                if (omegaOutput && phiOutput) {
                    const std::array<CrystalBallTail, 2> mcTails = {
                        FitMcCrystalBallTail(*omegaOutput, *mcProjection, mcSelection, ptBin, "Omega", 0.782, fixMcAlpha),
                        FitMcCrystalBallTail(*phiOutput, *mcProjection, mcSelection, ptBin, "Phi", 1.019, fixMcAlpha)};
                    if (mcTails[0].n > 0.0 && mcTails[1].n > 0.0) {
                        valid = FitCrystalBallIntegralYields(output, *signal, ptMax->GetVal(), &mcTails);
                    }
                } else {
                    std::cerr << "Cannot create MC tail diagnostics in " << output.GetPath() << '\n';
                }
            } else {
                valid = FitCrystalBallIntegralYields(output, *signal, ptMax->GetVal(), nullptr);
            }
        } else {
            std::cerr << input.GetPath() << " has missing or invalid pT bin edges\n";
        }
        TParameter<int>("integralYieldValid", valid).Write();
        if (output.GetKey("totalfit") && !WriteIntegralFitCanvas(output, output, selection)) {
            std::cerr << "Could not save the fit canvas in " << output.GetPath() << '\n';
        }
        if (valid) ++fitted;
        else ++failed;
        return;
    }

    TIter next(input.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (key != input.GetKey(key->GetName())) continue;
        auto* childInput = input.GetDirectory(key->GetName());
        if (!childInput) continue;
        auto* childOutput = output.mkdir(key->GetName());
        if (!childOutput) {
            std::cerr << "Cannot create output directory for " << childInput->GetPath() << '\n';
            ++failed;
            continue;
        }
        ProcessIntegralYieldDirectories(*childInput, *childOutput, fitted, failed, mcProjection, fixMcAlpha,
                                        selection.IsNull() ? TString(key->GetName()) : selection);
    }
}
} // namespace

bool PeakFit_CrystalBall_IntegralYield(TFile& input, TFile* mcProjection, bool fixMcAlpha)
{
    TFile output(kIntegralYieldFitFile, "NEW");
    if (output.IsZombie()) {
        std::cerr << "Cannot create " << kIntegralYieldFitFile << '\n';
        return false;
    }

    output.cd();
    TParameter<double>("fitMassMin", kBackgroundFitMassMin).Write();
    TParameter<double>("fitMassMax", kBackgroundFitMassMax).Write();
    TParameter<double>("integralMassMin", kIntegralYieldMassMin).Write();
    TParameter<double>("integralMassMax", kIntegralYieldMassMax).Write();
    TParameter<double>("pol2PtBinUpperEdgeMax", kIntegralYieldPol2PtMax).Write();
    if (mcProjection) {
        TNamed("tailNSource", "Truth-matched reconstructed MC for each particle, pT bin and TTCA selection").Write();
        if (fixMcAlpha) {
            TNamed("tailAlphaSource", "Same reconstructed MC fit as n").Write();
        }
        TNamed("yieldStatisticalError", fixMcAlpha
            ? "TF1::IntegralError with simultaneous fit covariance conditional on MC alpha and n"
            : "TF1::IntegralError with simultaneous fit covariance conditional on MC n").Write();
    } else {
        TNamed("yieldStatisticalError", "TF1::IntegralError with simultaneous fit covariance").Write();
    }
    const double previousPol2PtMax = gPeakFitCrystalBallPol2PtMax;
    SetPeakFitCrystalBallPol2PtMax(kIntegralYieldPol2PtMax);
    int fitted = 0, failed = 0;
    ProcessIntegralYieldDirectories(input, output, fitted, failed, mcProjection, fixMcAlpha);
    SetPeakFitCrystalBallPol2PtMax(previousPol2PtMax);

    output.cd();
    TParameter<int>("nValidIntegralYieldFits", fitted).Write();
    TParameter<int>("nFailedIntegralYieldFits", failed).Write();
    output.Close();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "Write failed for " << kIntegralYieldFitFile << '\n';
        return false;
    }
    if (fitted == 0) std::cerr << "No valid LikeSignSig spectrum was fitted\n";
    std::cout << kIntegralYieldFitFile << " recorded " << fitted << " successful and "
              << failed << " failed mass spectra\n";
    return fitted > 0;
}

void PeakFit_CrystalBall_IntegralYield()
{
    TFile input(kIntegralYieldLikeSignFile, "READ");
    if (input.IsZombie()) {
        std::cerr << "Cannot open " << kIntegralYieldLikeSignFile << '\n';
        return;
    }
    PeakFit_CrystalBall_IntegralYield(input);
}
