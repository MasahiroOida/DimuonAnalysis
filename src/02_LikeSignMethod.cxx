#include <TFile.h>
#include <TList.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TObject.h>
#include <TStyle.h>
#include <TLegend.h>
#include <cmath>
#include "TMath.h"
#include <iostream>
#include "myAnalysis.h"
#include <TKey.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TLatex.h>

const double EPSILON = 1e-7;
const char* kLikeSignMassTitle = "#it{m}_{#mu#mu} (GeV/#it{c}^{2})";
TString gLikeSignCollisionLabel = "p-p, #sqrt{#it{s}} = 13.6 TeV";
TString gLikeSignKinematicLabel = "#it{p}_{T,#mu} > 0.3 GeV/#it{c}, -3.6 < #eta_{#mu} < -2.5";
TString gLikeSignRapidityLabel = "-3.6 < y_{#mu#mu} < -2.5";
bool gLikeSignImageOutputEnabled = true;
bool gLikeSignCanvasOutputEnabled = true;
TString gLikeSignOutputFileName = "LikeSignMethod.root";

void SetLikeSignImageOutputEnabled(bool enabled)
{
    gLikeSignImageOutputEnabled = enabled;
}

void SetLikeSignCanvasOutputEnabled(bool enabled)
{
    gLikeSignCanvasOutputEnabled = enabled;
}

void SetLikeSignOutputFileName(const char *outputFileName)
{
    if (outputFileName && outputFileName[0] != '\0') gLikeSignOutputFileName = outputFileName;
}

void SetLikeSignCollisionLabel(const char *label)
{
    gLikeSignCollisionLabel = label ? label : "";
}

void SetLikeSignKinematicLabel(const char *label)
{
    gLikeSignKinematicLabel = label ? label : "";
}

void SetLikeSignRapidityLabel(const char *label)
{
    gLikeSignRapidityLabel = label ? label : "";
}

double CalcSignalToBackgroundError(double S, double S_err, double B, double B_err)
{
    if (B <= EPSILON) return 0.0;
    double variance = 0.0;
    variance += pow(S_err / B, 2);
    variance += pow(S * B_err / pow(B, 2), 2);
    return TMath::Sqrt(std::max(0.0, variance));
}

double CalcSignificancePerBinError(double S, double S_err, double B, double B_err)
{
    const double total = S + 2.0 * B;
    if (total <= EPSILON) return 0.0;
    const double total32 = pow(total, 1.5);
    const double dFdS = (S + 4.0 * B) / (2.0 * total32);
    const double dFdB = -S / total32;
    const double variance = pow(dFdS * S_err, 2) + pow(dFdB * B_err, 2);
    return TMath::Sqrt(std::max(0.0, variance));
}

void DrawMetricCanvas(TH1 *hist, const TString &canvasName, const TString &canvasTitle,
                      const TString &yAxisTitle, const TString &ptRangeLabel,
                      const TString &pngPath, Color_t color)
{
    if (!hist) return;

    TCanvas *canvas = new TCanvas(canvasName, canvasTitle, 800, 600);
    canvas->cd();
    canvas->SetGrid();

    hist->SetLineColor(color);
    hist->SetMarkerColor(color);
    hist->SetMarkerStyle(20);
    hist->SetMarkerSize(0.6);
    hist->SetStats(0);
    hist->GetXaxis()->SetRangeUser(0, 1.5);
    hist->GetXaxis()->SetTitle(kLikeSignMassTitle);
    hist->GetYaxis()->SetTitle(yAxisTitle);
    const bool useLogY = (canvasName == "SignalToBg_Canvas" || canvasName == "Significance_Canvas");
    double histMax = 0.0;
    for (int bin = 1; bin <= hist->GetNbinsX(); ++bin) {
        const double value = hist->GetBinContent(bin);
        if (useLogY && value <= 0.0) continue;
        histMax = std::max(histMax, value + hist->GetBinError(bin));
    }
    if (useLogY) {
        canvas->SetLogy();
        hist->SetMinimum(1e-2);
        hist->SetMaximum(1e2);
    } else if (histMax > 0.0) {
        hist->SetMaximum(histMax * 1.45);
    }
    hist->Draw("E");

    TLatex *latex = new TLatex();
    latex->SetNDC();
    latex->SetTextFont(42);
    latex->SetTextSize(0.035);
    latex->DrawLatex(0.18, 0.86, gLikeSignCollisionLabel.Data());
    latex->DrawLatex(0.18, 0.81, gLikeSignKinematicLabel.Data());
    if (!gLikeSignRapidityLabel.IsNull()) {
        latex->DrawLatex(0.18, 0.76, gLikeSignRapidityLabel.Data());
        latex->DrawLatex(0.18, 0.71, ptRangeLabel);
    } else {
        latex->DrawLatex(0.18, 0.76, ptRangeLabel);
    }

    canvas->Write();
    if (!pngPath.IsNull()) canvas->SaveAs(pngPath);

    delete latex;
    delete canvas;
}

void LikeSignMethod_cal(TH1 *SEPM, TH1 *SEPP, TH1 *SEMM, TH1 *MEPM, TH1 *MEPP, TH1 *MEMM,
                        const TString &overlayPngPath, const TString &rfactorPngPath,
                        const TString &ptRangeLabel,
                        const TString &signalToBgPngPath,
                        const TString &significancePngPath)
{
    if (!SEPM || !SEPP || !SEMM) return;
    TH1::SetDefaultSumw2();
    bool noRfactor = (MEPM == nullptr);
    
    TAxis *xAxis = SEPM->GetXaxis();
    xAxis->SetTitle(kLikeSignMassTitle);
    int numBins = xAxis->GetNbins();
    TH1D* BG = (TH1D*)SEPM->Clone("BG");
    TH1D* Sig = (TH1D*)SEPM->Clone("Sig");
    TH1D* SEBG = (TH1D*)SEPM->Clone("SEBG");
    TH1D* Rfactor = (TH1D*)SEPM->Clone("Rfactor");
    TH1D* SignalToBg = (TH1D*)SEPM->Clone("SignalToBg");
    TH1D* Significance = (TH1D*)SEPM->Clone("Significance");
    BG->Reset(); Sig->Reset(); SEBG->Reset(); Rfactor->Reset(); SignalToBg->Reset(); Significance->Reset();

    for (int bin = 1; bin <= numBins; ++bin)
    {
        double SEPMValue = SEPM->GetBinContent(bin);
        double SEPPValue = SEPP->GetBinContent(bin);
        double SEMMValue = SEMM->GetBinContent(bin);
        double SEPMValue_err = SEPM->GetBinError(bin);
        double SEPPValue_err = SEPP->GetBinError(bin);
        double SEMMValue_err = SEMM->GetBinError(bin);

        double MEPMValue = 0, MEPPValue = 0, MEMMValue = 0;
        double MEPMValue_err = 0, MEPPValue_err = 0, MEMMValue_err = 0;

        if (!noRfactor)
        {
            MEPMValue = MEPM->GetBinContent(bin);
            MEPPValue = MEPP->GetBinContent(bin);
            MEMMValue = MEMM->GetBinContent(bin);
            MEPMValue_err = MEPM->GetBinError(bin);
            MEPPValue_err = MEPP->GetBinError(bin);
            MEMMValue_err = MEMM->GetBinError(bin);
        }

        double SEsqrtValue = TMath::Sqrt(SEPPValue * SEMMValue);
        double RfactorValue = 1.0;
        
        if (!noRfactor)
        {
            double MEsqrtValue = TMath::Sqrt(MEPPValue * MEMMValue);
            RfactorValue = 0.5 * MEPMValue / std::max(MEsqrtValue, EPSILON);
        }
        
        double BGValue = 2 * RfactorValue * SEsqrtValue;
        double SigValue = SEPMValue - BGValue;

        // SEsqrt Error
        double SEsqrtValue_err = 0.5 * TMath::Sqrt( 
            (SEMMValue / std::max(SEPPValue, EPSILON)) * pow(SEPPValue_err, 2) + 
            (SEPPValue / std::max(SEMMValue, EPSILON)) * pow(SEMMValue_err, 2) 
        );

        // Rfactor Error
        double RfactorValue_err = 0;
        if (!noRfactor) {
            double term1 = pow(MEPMValue_err / std::max(MEPMValue, EPSILON), 2);
            double term2 = 0.25 * pow(MEPPValue_err / std::max(MEPPValue, EPSILON), 2);
            double term3 = 0.25 * pow(MEMMValue_err / std::max(MEMMValue, EPSILON), 2);
            RfactorValue_err = RfactorValue * TMath::Sqrt(term1 + term2 + term3);
        }

        double BGValue_err = BGValue * TMath::Sqrt(
            pow(RfactorValue_err / std::max(RfactorValue, EPSILON), 2) + 
            pow(SEsqrtValue_err / std::max(SEsqrtValue, EPSILON), 2)
        );

        double SigValue_err = TMath::Sqrt(pow(SEPMValue_err, 2) + pow(BGValue_err, 2));
        double signalToBgValue = 0.0;
        double signalToBgValue_err = 0.0;
        if (BGValue > EPSILON) {
            signalToBgValue = SigValue / BGValue;
            signalToBgValue_err = CalcSignalToBackgroundError(SigValue, SigValue_err, BGValue, BGValue_err);
        }

        double significanceValue = 0.0;
        double significanceValue_err = 0.0;
        if (SigValue + 2.0 * BGValue > EPSILON) {
            significanceValue = SigValue / TMath::Sqrt(SigValue + 2.0 * BGValue);
            significanceValue_err = CalcSignificancePerBinError(SigValue, SigValue_err, BGValue, BGValue_err);
        }

        Sig->SetBinContent(bin, SigValue); Sig->SetBinError(bin, SigValue_err);
        BG->SetBinContent(bin, BGValue); BG->SetBinError(bin, BGValue_err);
        SEBG->SetBinContent(bin, SEsqrtValue); SEBG->SetBinError(bin, SEsqrtValue_err);
        Rfactor->SetBinContent(bin, RfactorValue); Rfactor->SetBinError(bin, RfactorValue_err);
        SignalToBg->SetBinContent(bin, signalToBgValue); SignalToBg->SetBinError(bin, signalToBgValue_err);
        Significance->SetBinContent(bin, significanceValue); Significance->SetBinError(bin, significanceValue_err);
    }

    SEPM->Write("SEPM"); SEPP->Write("SEPP"); SEMM->Write("SEMM"); SEBG->Write("SEBG");
    if (!noRfactor) { MEPM->Write("MEPM"); MEPP->Write("MEPP"); MEMM->Write("MEMM"); }
    Rfactor->Write("Rfactor"); BG->Write("LikeSignBG"); Sig->Write("LikeSignSig");
    SignalToBg->Write("LikeSign_S_over_B");
    Significance->Write("LikeSign_S_over_sqrtSplus2B");
    if (!gLikeSignCanvasOutputEnabled) {
        delete SEBG; delete Rfactor; delete BG; delete Sig; delete SignalToBg; delete Significance;
        return;
    }

    // Create a canvas to overlay SEPM, BG, and Sig
    TCanvas *c1 = new TCanvas("LikeSign_Canvas", "LikeSign Method Results", 800, 600);
    c1->cd();
    
    SEPM->SetLineColor(kBlack);
    SEPM->SetMarkerColor(kBlack);
    SEPM->SetMarkerStyle(20);
    SEPM->SetMarkerSize(0.7);
    SEPM->SetStats(0);
    SEPM->GetXaxis()->SetRangeUser(0, 1.5);
    SEPM->GetXaxis()->SetTitle(kLikeSignMassTitle);
    SEPM->GetYaxis()->SetTitle("Counts");
    const double xMin = SEPM->GetXaxis()->GetXmin();
    const double xMax = 1.5;
    double overlayMax = 0.0;
    TH1 *overlayHists[] = {SEPM, static_cast<TH1 *>(BG), static_cast<TH1 *>(Sig)};
    for (TH1 *hist : overlayHists) {
        for (int bin = 1; bin <= hist->GetNbinsX(); ++bin) {
            const double binCenter = hist->GetXaxis()->GetBinCenter(bin);
            if (binCenter < xMin || binCenter > xMax) continue;
            overlayMax = std::max(overlayMax,
                                  hist->GetBinContent(bin) + hist->GetBinError(bin));
        }
    }
    if (overlayMax > 0.0) SEPM->SetMaximum(overlayMax * 1.55);
    SEPM->Draw("E");

    BG->SetLineColor(kBlue);
    BG->SetMarkerColor(kBlue);
    BG->SetMarkerStyle(20);
    BG->SetMarkerSize(0.7);
    BG->Draw("E SAME");

    Sig->SetLineColor(kRed);
    Sig->SetMarkerColor(kRed);
    Sig->SetMarkerStyle(20);
    Sig->SetMarkerSize(0.7);
    Sig->Draw("E SAME");

    TLegend *leg = new TLegend(0.6, 0.7, 0.88, 0.88);
    leg->AddEntry(SEPM, "SEPM", "lep");
    leg->AddEntry(BG, "Background (LS)", "lep");
    leg->AddEntry(Sig, "Signal (SEPM - BG)", "lep");
    leg->Draw();

    TLatex *latex1 = new TLatex();
    latex1->SetNDC();
    latex1->SetTextFont(42);
    latex1->SetTextSize(0.035);
    latex1->DrawLatex(0.18, 0.74, gLikeSignCollisionLabel.Data());
    latex1->DrawLatex(0.18, 0.69, gLikeSignKinematicLabel.Data());
    if (!gLikeSignRapidityLabel.IsNull()) {
        latex1->DrawLatex(0.18, 0.64, gLikeSignRapidityLabel.Data());
        latex1->DrawLatex(0.18, 0.59, ptRangeLabel);
    } else {
        latex1->DrawLatex(0.18, 0.64, ptRangeLabel);
    }

    c1->Write();
    if (!overlayPngPath.IsNull()) c1->SaveAs(overlayPngPath);
    delete latex1;
    delete c1;

    // Create a canvas for Rfactor
    TCanvas *c2 = new TCanvas("Rfactor_Canvas", "R-factor", 800, 600);
    c2->cd();
    c2->SetGrid();
    
    Rfactor->SetLineColor(kBlue);
    Rfactor->SetMarkerColor(kBlue);
    Rfactor->SetMarkerStyle(20);
    Rfactor->SetMarkerSize(0.7);
    Rfactor->SetStats(0);
    Rfactor->GetXaxis()->SetRangeUser(0, 1.5);
    Rfactor->GetXaxis()->SetTitle(kLikeSignMassTitle);
    Rfactor->GetYaxis()->SetTitle("Rfactor");
    double rfactorMax = 0.0;
    for (int bin = 1; bin <= Rfactor->GetNbinsX(); ++bin) {
        rfactorMax = std::max(rfactorMax, Rfactor->GetBinContent(bin) + Rfactor->GetBinError(bin));
    }
    if (rfactorMax > 0.0) Rfactor->SetMaximum(rfactorMax * 1.45);
    Rfactor->Draw("E");

    TLatex *latex2 = new TLatex();
    latex2->SetNDC();
    latex2->SetTextFont(42);
    latex2->SetTextSize(0.035);
    latex2->DrawLatex(0.18, 0.82, gLikeSignCollisionLabel.Data());
    latex2->DrawLatex(0.18, 0.77, gLikeSignKinematicLabel.Data());
    if (!gLikeSignRapidityLabel.IsNull()) {
        latex2->DrawLatex(0.18, 0.72, gLikeSignRapidityLabel.Data());
        latex2->DrawLatex(0.18, 0.67, ptRangeLabel);
    } else {
        latex2->DrawLatex(0.18, 0.72, ptRangeLabel);
    }
    
    c2->Write();
    if (!rfactorPngPath.IsNull()) c2->SaveAs(rfactorPngPath);
    delete latex2;
    delete c2;

    DrawMetricCanvas(SignalToBg, "SignalToBg_Canvas", "S over B", "S/B",
                     ptRangeLabel, signalToBgPngPath, kBlack);
    DrawMetricCanvas(Significance, "Significance_Canvas", "S over sqrt(S+2B)",
                     "S/#sqrt{S+2B}", ptRangeLabel, significancePngPath, kBlack);
    
    delete SEBG; delete Rfactor; delete BG; delete Sig; delete SignalToBg; delete Significance;
}

void ProcessPtDirectory(TDirectory *inputDir, TDirectory *outputDir,
                        const TString &overlayPngPath, const TString &rfactorPngPath,
                        const TString &signalToBgPngPath, const TString &significancePngPath) {
    outputDir->cd();
    TH1F *SEPM = (TH1F *)inputDir->Get("SEPM");
    TH1F *SEPP = (TH1F *)inputDir->Get("SEPP");
    TH1F *SEMM = (TH1F *)inputDir->Get("SEMM");
    TObject *p;
    if((p = inputDir->Get("ptrange"))) p->Write("ptrange");
    if((p = inputDir->Get("ptmin"))) p->Write("ptmin");
    if((p = inputDir->Get("ptmax"))) p->Write("ptmax");
    if((p = inputDir->Get("nEvents"))) p->Write("nEvents");
    TParameter<double> *pPtMin = dynamic_cast<TParameter<double> *>(inputDir->Get("ptmin"));
    TParameter<double> *pPtMax = dynamic_cast<TParameter<double> *>(inputDir->Get("ptmax"));
    TString ptRangeLabel = "#it{p}_{T,#mu#mu} range not available";
    if (pPtMin && pPtMax) {
        ptRangeLabel = Form("%.2f < #it{p}_{T,#mu#mu} < %.2f GeV/#it{c}",
                            pPtMin->GetVal(), pPtMax->GetVal());
    }
    TH1F *MEPM = (TH1F *)inputDir->Get("MEPM");
    TH1F *MEPP = (TH1F *)inputDir->Get("MEPP");
    TH1F *MEMM = (TH1F *)inputDir->Get("MEMM");
    LikeSignMethod_cal(SEPM, SEPP, SEMM, MEPM, MEPP, MEMM, overlayPngPath, rfactorPngPath,
                       ptRangeLabel, signalToBgPngPath, significancePngPath);
}

void ProcessLikeSignDirectoryTree(TDirectory *inputDir, TDirectory *outputDir, const TString &path)
{
    outputDir->cd();
    TObject *metadata;
    if ((metadata = inputDir->Get("ymin"))) metadata->Write("ymin");
    if ((metadata = inputDir->Get("ymax"))) metadata->Write("ymax");
    if ((metadata = inputDir->Get("sourceDirectory"))) metadata->Write("sourceDirectory");
    if (inputDir->Get("SEPM")) {
        TString overlayPngPath;
        TString rfactorPngPath;
        TString signalToBgPngPath;
        TString significancePngPath;
        if (gLikeSignCanvasOutputEnabled && gLikeSignImageOutputEnabled) {
            const TString pngDir = Form("LikeSignMethod_png/%s", path.Data());
            gSystem->mkdir(pngDir, kTRUE);
            overlayPngPath = Form("%s/overlay.png", pngDir.Data());
            rfactorPngPath = Form("%s/rfactor.png", pngDir.Data());
            signalToBgPngPath = Form("%s/s_over_b.png", pngDir.Data());
            significancePngPath = Form("%s/s_over_sqrt_s_plus_2b.png", pngDir.Data());
        }
        ProcessPtDirectory(inputDir, outputDir,
                           overlayPngPath,
                           rfactorPngPath,
                           signalToBgPngPath,
                           significancePngPath);
        return;
    }
    TIter next(inputDir->GetListOfKeys());
    TKey *key;
    while ((key = static_cast<TKey *>(next()))) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;
        auto *childInput = static_cast<TDirectory *>(key->ReadObj());
        auto *childOutput = outputDir->mkdir(childInput->GetName());
        ProcessLikeSignDirectoryTree(childInput, childOutput, path + "/" + childInput->GetName());
    }
}

void LikeSignMethod(TFile *input_SeparetePt) {
    TFile *outfile = new TFile(gLikeSignOutputFileName, "RECREATE");
    TIter next(input_SeparetePt->GetListOfKeys());
    TKey *key;
    while ((key = (TKey *)next())) {
        if (TString(key->GetClassName()) == "TDirectoryFile") {
            TDirectory *topDir = (TDirectory *)key->ReadObj();
            TDirectory *outTopDir = outfile->mkdir(topDir->GetName());
            ProcessLikeSignDirectoryTree(topDir, outTopDir, topDir->GetName());
        }
    }
    outfile->Close();
    delete outfile;
}
