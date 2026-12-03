#include <TCanvas.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TKey.h>
#include <TLegend.h>
#include <TMath.h>
#include <TObject.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <cmath>
#include <iostream>
#include <vector>

namespace {

TString sanitizedDirectoryPath()
{
    TString path = gDirectory ? gDirectory->GetPath() : "";
    const Ssiz_t fileSep = path.Index(":/");
    if (fileSep >= 0) path.Remove(0, fileSep + 2);
    path.ReplaceAll("/", "_");
    path.ReplaceAll(" ", "_");
    path.ReplaceAll(".", "p");
    path.ReplaceAll(":", "_");
    if (path.IsNull()) path = "canvas";
    return path;
}

void saveCanvasPng(TCanvas *canvas, const char *prefix)
{
    if (!canvas) return;
    gSystem->mkdir("png", kTRUE);
    canvas->SaveAs(Form("png/%s_%s.png", prefix, sanitizedDirectoryPath().Data()));
}

Double_t maskedPol2PtLt075(Double_t *x, Double_t *par)
{
    const double xx = x[0];
    const double val = par[0] + par[1] * xx + par[2] * std::pow(xx, 2);

    if (0.50 <= xx && xx < 0.70) return val;
    if (0.70 <= xx && xx <= 0.86) return 0.0;
    if (0.86 < xx && xx < 0.92) return val;
    if (0.92 <= xx && xx <= 1.15) return 0.0;
    if (1.15 < xx && xx <= 1.30) return val;
    return 0.0;
}

bool isPtLt075(TDirectory *ptDir)
{
    auto *pMin = static_cast<TParameter<double> *>(ptDir->Get("ptmin"));
    auto *pMax = static_cast<TParameter<double> *>(ptDir->Get("ptmax"));
    return pMin && pMax && pMin->GetVal() >= 0.0 && pMax->GetVal() <= 0.75;
}

Double_t maskedExpPtGe075(Double_t *x, Double_t *par)
{
    const double xx = x[0];
    const double val = par[0] * std::exp(-par[1] * xx);

    if (0.50 <= xx && xx < 0.70) return val;
    if (0.70 <= xx && xx <= 0.86) return 0.0;
    if (0.86 < xx && xx < 0.92) return val;
    if (0.92 <= xx && xx <= 1.15) return 0.0;
    if (1.15 < xx && xx <= 1.30) return val;
    return 0.0;
}

void writePtMetadata(TDirectory *ptDir)
{
    TObject *obj = nullptr;
    if ((obj = ptDir->Get("ptrange"))) obj->Write("ptrange");
    if ((obj = ptDir->Get("ptmin"))) obj->Write("ptmin");
    if ((obj = ptDir->Get("ptmax"))) obj->Write("ptmax");
    if ((obj = ptDir->Get("nEvents"))) obj->Write("nEvents");
}

void peakfitCrystalBallPol2PtLt075(TH1 *sig)
{
    if (!sig) return;
    TH1::SetDefaultSumw2();

    constexpr double omegaLow = 0.70;
    constexpr double omegaHigh = 0.86;
    constexpr double phiLow = 0.92;
    constexpr double phiHigh = 1.15;

    auto *bgHistogram = static_cast<TH1F *>(sig->Clone("BGHistogram"));
    auto *sigHistogram = static_cast<TH1F *>(sig->Clone("SigHistogram"));

    for (int bin = 1; bin <= bgHistogram->GetNbinsX(); ++bin) {
        const double center = bgHistogram->GetBinCenter(bin);
        if ((center >= omegaLow && center <= omegaHigh) ||
            (center >= phiLow && center <= phiHigh)) {
            bgHistogram->SetBinContent(bin, 0.0);
        }
    }

    auto *fitFunction = new TF1("fitFunction", maskedPol2PtLt075, 0.6, 1.4, 3);
    fitFunction->SetParameters(100.0, -50.0, -20.0);
    fitFunction->SetParLimits(2, -1.0e9, -1.0e-12);
    bgHistogram->Fit(fitFunction, "RQ");

    auto *bgFunction = new TF1("BGFunction", "pol2", 0.6, 1.4);
    for (int i = 0; i < 3; ++i) bgFunction->SetParameter(i, fitFunction->GetParameter(i));

    for (int bin = 1; bin <= sig->GetNbinsX(); ++bin) {
        const double center = sig->GetBinCenter(bin);
        sigHistogram->SetBinContent(bin, sig->GetBinContent(bin) - bgFunction->Eval(center));
    }

    auto *omegaFit = new TF1("omegafitfunc", "crystalball", omegaLow, omegaHigh);
    omegaFit->SetParameters(sigHistogram->GetMaximum() / 2.0, 0.78, 0.02, 0.5, 2.0);
    omegaFit->SetParLimits(1, 0.75, 0.85);
    omegaFit->SetParLimits(2, 0.01, 1.0);
    omegaFit->SetParLimits(3, 3.0, 10.0);
    omegaFit->SetParLimits(4, 5.0, 100.0);
    sigHistogram->Fit(omegaFit, "RQ");

    auto *phiFit = new TF1("phifitfunc", "crystalball", phiLow, phiHigh);
    phiFit->SetParameters(sigHistogram->GetMaximum() / 2.0, 1.02, 0.02, 1.5, 2.0);
    phiFit->SetParLimits(1, 0.9, 1.1);
    phiFit->SetParLimits(2, 0.01, 1.0);
    phiFit->SetParLimits(3, 3.0, 10.0);
    phiFit->SetParLimits(4, 5.0, 100.0);
    sigHistogram->Fit(phiFit, "RQ");

    auto *totalFit = new TF1("totalfit", "pol2(0) + crystalball(3) + crystalball(8)", 0.6, 1.2);
    for (int i = 0; i < 3; ++i) totalFit->SetParameter(i, fitFunction->GetParameter(i));
    if (totalFit->GetParameter(2) >= -1.0e-12) totalFit->SetParameter(2, -1.0e-12);
    totalFit->SetParLimits(2, -1.0e9, -1.0e-12);
    for (int i = 0; i < 5; ++i) {
        totalFit->SetParameter(3 + i, omegaFit->GetParameter(i));
        totalFit->SetParameter(8 + i, phiFit->GetParameter(i));
    }

    auto clamp = [](double val, double low, double high) {
        if (val <= low) return low + 0.0001;
        if (val >= high) return high - 0.0001;
        return val;
    };

    totalFit->SetParameter(4, clamp(totalFit->GetParameter(4), 0.75, 0.85));
    totalFit->SetParLimits(4, 0.75, 0.85);
    totalFit->SetParameter(9, clamp(totalFit->GetParameter(9), 0.9, 1.1));
    totalFit->SetParLimits(9, 0.9, 1.1);
    totalFit->SetParameter(5, clamp(totalFit->GetParameter(5), 0.01, 1.0));
    totalFit->SetParLimits(5, 0.01, 1.0);
    totalFit->SetParameter(10, clamp(totalFit->GetParameter(10), 0.01, 1.0));
    totalFit->SetParLimits(10, 0.01, 1.0);
    totalFit->SetParameter(6, clamp(totalFit->GetParameter(6), 3.0, 10.0));
    totalFit->SetParLimits(6, 3.0, 10.0);
    totalFit->SetParameter(7, clamp(totalFit->GetParameter(7), 5.0, 100.0));
    totalFit->SetParLimits(7, 5.0, 100.0);
    totalFit->SetParameter(11, clamp(totalFit->GetParameter(11), 3.0, 10.0));
    totalFit->SetParLimits(11, 3.0, 10.0);
    totalFit->SetParameter(12, clamp(totalFit->GetParameter(12), 5.0, 100.0));
    totalFit->SetParLimits(12, 5.0, 100.0);

    TFitResultPtr fitResult = sig->Fit(totalFit, "RQS");
    if (fitResult.Get()) fitResult->Write("fitResult");

    auto *sigOnly = static_cast<TH1F *>(sig->Clone("LikeSignSig_PeakOnly"));
    sigOnly->SetTitle("Signal after subtracting final pol2 background");
    sigOnly->GetListOfFunctions()->Clear();
    auto *finalBg = new TF1("fBG_final", "pol2", 0.6, 1.4);
    for (int i = 0; i < 3; ++i) finalBg->SetParameter(i, totalFit->GetParameter(i));
    for (int bin = 1; bin <= sigOnly->GetNbinsX(); ++bin) {
        const double center = sigOnly->GetBinCenter(bin);
        sigOnly->SetBinContent(bin, sigOnly->GetBinContent(bin) - finalBg->Eval(center));
    }

    sig->SetYTitle("Counts / (Mass bin)");
    sigOnly->SetYTitle("Counts / (Mass bin)");
    sig->Write("LikeSignSig_fit");
    totalFit->Write("totalfit");
    sigOnly->Write("LikeSignSig_PeakOnly");

    auto *canvas = new TCanvas("Signal_Overlay_Canvas", "pt < 0.75 GeV/c: CB + pol2 fit", 800, 600);
    sig->SetLineColor(kBlack);
    sig->SetMarkerColor(kBlack);
    sig->SetMarkerStyle(20);
    sig->SetMarkerSize(0.7);
    sig->SetTitle("Signal Comparison;Mass (GeV/c^{2});Counts / (Mass bin)");
    sig->GetXaxis()->SetRangeUser(0.6, 1.4);
    sig->Draw("E");

    sigOnly->SetLineColor(kRed);
    sigOnly->SetMarkerColor(kRed);
    sigOnly->SetMarkerStyle(20);
    sigOnly->SetMarkerSize(0.7);
    sigOnly->Draw("E SAME");

    auto *drawBg = new TF1("fBG_draw", "pol2", 0.6, 1.2);
    for (int i = 0; i < 3; ++i) drawBg->SetParameter(i, totalFit->GetParameter(i));
    drawBg->SetLineColor(kGreen + 2);
    drawBg->SetLineStyle(2);

    auto *drawOmega = new TF1("fOmega_draw", "crystalball", 0.6, 1.2);
    for (int i = 0; i < 5; ++i) drawOmega->SetParameter(i, totalFit->GetParameter(3 + i));
    drawOmega->SetLineColor(kBlue);
    drawOmega->SetLineStyle(2);

    auto *drawPhi = new TF1("fPhi_draw", "crystalball", 0.6, 1.2);
    for (int i = 0; i < 5; ++i) drawPhi->SetParameter(i, totalFit->GetParameter(8 + i));
    drawPhi->SetLineColor(kRed);
    drawPhi->SetLineStyle(2);

    drawBg->Draw("SAME");
    drawOmega->Draw("SAME");
    drawPhi->Draw("SAME");
    totalFit->SetLineColor(kMagenta);
    totalFit->SetLineWidth(3);
    totalFit->Draw("SAME");

    auto *legend = new TLegend(0.6, 0.6, 0.88, 0.88);
    legend->AddEntry(sig, "Data (incl. BG)", "lep");
    legend->AddEntry(sigOnly, "Data (BG sub)", "lep");
    legend->AddEntry(totalFit, "Total Fit", "l");
    legend->AddEntry(drawOmega, "#omega Signal (CB)", "l");
    legend->AddEntry(drawPhi, "#phi Signal (CB)", "l");
    legend->AddEntry(drawBg, "Background (pol2)", "l");
    legend->Draw();
    canvas->Write();
    saveCanvasPng(canvas, "peakfit_signal_overlay");

    delete legend;
    delete canvas;
    delete drawBg;
    delete drawOmega;
    delete drawPhi;
    delete sigOnly;
    delete finalBg;
    delete totalFit;
    delete phiFit;
    delete omegaFit;
    delete bgFunction;
    delete fitFunction;
    delete sigHistogram;
    delete bgHistogram;
}

void peakfitCrystalBallExpPtGe075(TH1 *sig)
{
    if (!sig) return;
    TH1::SetDefaultSumw2();

    constexpr double omegaLow = 0.70;
    constexpr double omegaHigh = 0.86;
    constexpr double phiLow = 0.92;
    constexpr double phiHigh = 1.15;

    auto *bgHistogram = static_cast<TH1F *>(sig->Clone("BGHistogram"));
    auto *sigHistogram = static_cast<TH1F *>(sig->Clone("SigHistogram"));

    for (int bin = 1; bin <= bgHistogram->GetNbinsX(); ++bin) {
        const double center = bgHistogram->GetBinCenter(bin);
        if ((center >= omegaLow && center <= omegaHigh) ||
            (center >= phiLow && center <= phiHigh)) {
            bgHistogram->SetBinContent(bin, 0.0);
        }
    }

    auto *fitFunction = new TF1("fitFunction", maskedExpPtGe075, 0.6, 1.4, 2);
    fitFunction->SetParameters(500.0, 0.7);
    bgHistogram->Fit(fitFunction, "RQ");

    auto *bgFunction = new TF1("BGFunction", "[0]*exp(-[1]*x)", 0.6, 1.4);
    bgFunction->SetParameters(fitFunction->GetParameter(0), fitFunction->GetParameter(1));

    for (int bin = 1; bin <= sig->GetNbinsX(); ++bin) {
        const double center = sig->GetBinCenter(bin);
        sigHistogram->SetBinContent(bin, sig->GetBinContent(bin) - bgFunction->Eval(center));
    }

    auto *omegaFit = new TF1("omegafitfunc", "crystalball", omegaLow, omegaHigh);
    omegaFit->SetParameters(fitFunction->GetParameter(0) / 10.0, 0.78, 0.02, 1.5, 2.0);
    omegaFit->SetParLimits(1, 0.75, 0.85);
    omegaFit->SetParLimits(2, 0.01, 0.4);
    omegaFit->SetParLimits(3, 0.5, 3.0);
    omegaFit->SetParLimits(4, 1.0, 10.0);
    sigHistogram->Fit(omegaFit, "RQ");

    auto *phiFit = new TF1("phifitfunc", "crystalball", phiLow, phiHigh);
    phiFit->SetParameters(fitFunction->GetParameter(0) / 10.0, 1.02, 0.02, 1.5, 2.0);
    phiFit->SetParLimits(1, 0.9, 1.1);
    phiFit->SetParLimits(2, 0.01, 0.4);
    phiFit->SetParLimits(3, 0.5, 3.0);
    phiFit->SetParLimits(4, 1.0, 10.0);
    sigHistogram->Fit(phiFit, "RQ");

    auto *totalFit = new TF1("totalfit", "[0]*exp(-[1]*x) + crystalball(2) + crystalball(7)", 0.6, 1.2);
    totalFit->SetParameter(0, fitFunction->GetParameter(0));
    totalFit->SetParameter(1, fitFunction->GetParameter(1));
    for (int i = 0; i < 5; ++i) {
        totalFit->SetParameter(2 + i, omegaFit->GetParameter(i));
        totalFit->SetParameter(7 + i, phiFit->GetParameter(i));
    }

    auto clamp = [](double val, double low, double high) {
        if (val <= low) return low + 0.0001;
        if (val >= high) return high - 0.0001;
        return val;
    };

    totalFit->SetParameter(3, clamp(totalFit->GetParameter(3), 0.75, 0.85));
    totalFit->SetParLimits(3, 0.75, 0.85);
    totalFit->SetParameter(8, clamp(totalFit->GetParameter(8), 0.9, 1.1));
    totalFit->SetParLimits(8, 0.9, 1.1);
    totalFit->SetParameter(4, clamp(totalFit->GetParameter(4), 0.01, 0.4));
    totalFit->SetParLimits(4, 0.01, 0.4);
    totalFit->SetParameter(9, clamp(totalFit->GetParameter(9), 0.01, 0.4));
    totalFit->SetParLimits(9, 0.01, 0.4);
    totalFit->SetParameter(5, clamp(totalFit->GetParameter(5), 0.5, 3.0));
    totalFit->SetParLimits(5, 0.5, 3.0);
    totalFit->SetParameter(6, clamp(totalFit->GetParameter(6), 1.0, 10.0));
    totalFit->SetParLimits(6, 1.0, 10.0);
    totalFit->SetParameter(10, clamp(totalFit->GetParameter(10), 0.5, 3.0));
    totalFit->SetParLimits(10, 0.5, 3.0);
    totalFit->SetParameter(11, clamp(totalFit->GetParameter(11), 1.0, 10.0));
    totalFit->SetParLimits(11, 1.0, 10.0);

    TFitResultPtr fitResult = sig->Fit(totalFit, "RQS");
    if (fitResult.Get()) fitResult->Write("fitResult");

    auto *sigOnly = static_cast<TH1F *>(sig->Clone("LikeSignSig_PeakOnly"));
    sigOnly->SetTitle("Signal after subtracting final exponential background");
    sigOnly->GetListOfFunctions()->Clear();
    auto *finalBg = new TF1("fBG_final", "[0]*exp(-[1]*x)", 0.6, 1.4);
    finalBg->SetParameters(totalFit->GetParameter(0), totalFit->GetParameter(1));
    for (int bin = 1; bin <= sigOnly->GetNbinsX(); ++bin) {
        const double center = sigOnly->GetBinCenter(bin);
        sigOnly->SetBinContent(bin, sigOnly->GetBinContent(bin) - finalBg->Eval(center));
    }

    sig->SetYTitle("Counts / (Mass bin)");
    sigOnly->SetYTitle("Counts / (Mass bin)");
    sig->Write("LikeSignSig_fit");
    totalFit->Write("totalfit");
    sigOnly->Write("LikeSignSig_PeakOnly");

    auto *canvas = new TCanvas("Signal_Overlay_Canvas", "pt >= 0.75 GeV/c: CB + exp fit", 800, 600);
    sig->SetLineColor(kBlack);
    sig->SetMarkerColor(kBlack);
    sig->SetMarkerStyle(20);
    sig->SetMarkerSize(0.7);
    sig->SetTitle("Signal Comparison;Mass (GeV/c^{2});Counts / (Mass bin)");
    sig->GetXaxis()->SetRangeUser(0.6, 1.4);
    sig->Draw("E");

    sigOnly->SetLineColor(kRed);
    sigOnly->SetMarkerColor(kRed);
    sigOnly->SetMarkerStyle(20);
    sigOnly->SetMarkerSize(0.7);
    sigOnly->Draw("E SAME");

    auto *drawBg = new TF1("fBG_draw", "[0]*exp(-[1]*x)", 0.6, 1.2);
    drawBg->SetParameters(totalFit->GetParameter(0), totalFit->GetParameter(1));
    drawBg->SetLineColor(kGreen + 2);
    drawBg->SetLineStyle(2);

    auto *drawOmega = new TF1("fOmega_draw", "crystalball", 0.6, 1.2);
    for (int i = 0; i < 5; ++i) drawOmega->SetParameter(i, totalFit->GetParameter(2 + i));
    drawOmega->SetLineColor(kBlue);
    drawOmega->SetLineStyle(2);

    auto *drawPhi = new TF1("fPhi_draw", "crystalball", 0.6, 1.2);
    for (int i = 0; i < 5; ++i) drawPhi->SetParameter(i, totalFit->GetParameter(7 + i));
    drawPhi->SetLineColor(kRed);
    drawPhi->SetLineStyle(2);

    drawBg->Draw("SAME");
    drawOmega->Draw("SAME");
    drawPhi->Draw("SAME");
    totalFit->SetLineColor(kMagenta);
    totalFit->SetLineWidth(3);
    totalFit->Draw("SAME");

    auto *legend = new TLegend(0.6, 0.6, 0.88, 0.88);
    legend->AddEntry(sig, "Data (incl. BG)", "lep");
    legend->AddEntry(sigOnly, "Data (BG sub)", "lep");
    legend->AddEntry(totalFit, "Total Fit", "l");
    legend->AddEntry(drawOmega, "#omega Signal (CB)", "l");
    legend->AddEntry(drawPhi, "#phi Signal (CB)", "l");
    legend->AddEntry(drawBg, "Background (exp)", "l");
    legend->Draw();
    canvas->Write();
    saveCanvasPng(canvas, "peakfit_signal_overlay");

    delete legend;
    delete canvas;
    delete drawBg;
    delete drawOmega;
    delete drawPhi;
    delete sigOnly;
    delete finalBg;
    delete totalFit;
    delete phiFit;
    delete omegaFit;
    delete bgFunction;
    delete fitFunction;
    delete sigHistogram;
    delete bgHistogram;
}

} // namespace

void PeakFit_CrystalBall_pol4_ptlt05(TFile *inputSig)
{
    if (!inputSig || inputSig->IsZombie()) {
        std::cerr << "Error: invalid LikeSignMethod input file" << std::endl;
        return;
    }

    auto *outfile = new TFile("PeakFit_CrystalBall_pol4_lowpt_exp_highpt_Results.root", "RECREATE");
    TIter next(inputSig->GetListOfKeys());
    TKey *key = nullptr;

    while ((key = static_cast<TKey *>(next()))) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;

        auto *topDir = static_cast<TDirectory *>(key->ReadObj());
        auto *outTopDir = outfile->mkdir(topDir->GetName());

        TIter nextPt(topDir->GetListOfKeys());
        TKey *keyPt = nullptr;
        while ((keyPt = static_cast<TKey *>(nextPt()))) {
            if (TString(keyPt->GetClassName()) != "TDirectoryFile") continue;

            auto *ptDir = static_cast<TDirectory *>(keyPt->ReadObj());
            auto *outPtDir = outTopDir->mkdir(ptDir->GetName());
            outPtDir->cd();

            auto *likeSignSig = static_cast<TH1F *>(ptDir->Get("LikeSignSig"));
            if (likeSignSig) {
                if (isPtLt075(ptDir)) {
                    peakfitCrystalBallPol2PtLt075(likeSignSig);
                } else {
                    peakfitCrystalBallExpPtGe075(likeSignSig);
                }
            }
            writePtMetadata(ptDir);
        }
    }

    outfile->Close();
    delete outfile;
    std::cout << "Finish Crystal Ball fitting: pol2 for pt < 0.75 GeV/c, exp for pt >= 0.75 GeV/c" << std::endl;
}
