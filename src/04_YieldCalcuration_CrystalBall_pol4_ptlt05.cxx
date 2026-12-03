#include <TCanvas.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TKey.h>
#include <TLegend.h>
#include <TMath.h>
#include <TObject.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <algorithm>
#include <iostream>
#include <utility>
#include <vector>

namespace {

struct PtLt05Yield {
    double omegaYield;
    double omegaYieldErr;
    double omegaBg;
    double phiYield;
    double phiYieldErr;
    double phiBg;
};

TString gPtLt05CollisionLabel = "p-p, #sqrt{s}=13.6 TeV";
TString gPtLt05KinematicLabel = "p_{T,#mu} > 0.3 GeV/c, -3.6 < #eta_{#mu} < -2.5";
TString gPtLt05RapidityLabel = "-3.6 < y_{#mu#mu} < -2.5";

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

bool isPol2Fit(TF1 *totalFun)
{
    return totalFun && totalFun->GetNpar() == 13;
}

TLegend *CreateSignificanceSelectionLegend()
{
    auto *leg = new TLegend(0.16, 0.72, 0.62, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.032);
    leg->AddEntry((TObject *)nullptr, gPtLt05CollisionLabel.Data(), "");
    leg->AddEntry((TObject *)nullptr, gPtLt05KinematicLabel.Data(), "");
    leg->AddEntry((TObject *)nullptr, gPtLt05RapidityLabel.Data(), "");
    return leg;
}

PtLt05Yield yieldCalCrystalBallPol2PtLt075(TH1 *sig, TF1 *totalFun)
{
    if (!sig || !totalFun) return {0, 0, 0, 0, 0, 0};

    const double omegaMass = totalFun->GetParameter(4);
    const double omegaWidth = totalFun->GetParameter(5);
    const double phiMass = totalFun->GetParameter(9);
    const double phiWidth = totalFun->GetParameter(10);

    auto *bg = new TF1("fBG", "pol2", 0.6, 1.4);
    for (int i = 0; i < 3; ++i) bg->SetParameter(i, totalFun->GetParameter(i));

    auto integratePeak = [&](double low, double high, double &background) {
        double yield = 0.0;
        double err2 = 0.0;
        background = 0.0;
        for (int i = sig->FindBin(low); i <= sig->FindBin(high); ++i) {
            const double center = sig->GetBinCenter(i);
            const double bgVal = bg->Eval(center);
            yield += sig->GetBinContent(i) - bgVal;
            background += bgVal;
            err2 += sig->GetBinError(i) * sig->GetBinError(i);
        }
        return std::pair<double, double>(yield, TMath::Sqrt(err2));
    };

    double omegaBg = 0.0;
    double phiBg = 0.0;
    const auto omega = integratePeak(omegaMass - 3.0 * omegaWidth, omegaMass + 3.0 * omegaWidth, omegaBg);
    const auto phi = integratePeak(phiMass - 3.0 * phiWidth, phiMass + 3.0 * phiWidth, phiBg);

    delete bg;
    return {omega.first, omega.second, omegaBg, phi.first, phi.second, phiBg};
}

PtLt05Yield yieldCalCrystalBallExpPtGe075(TH1 *sig, TF1 *totalFun)
{
    if (!sig || !totalFun) return {0, 0, 0, 0, 0, 0};

    const double omegaMass = totalFun->GetParameter(3);
    const double omegaWidth = totalFun->GetParameter(4);
    const double phiMass = totalFun->GetParameter(8);
    const double phiWidth = totalFun->GetParameter(9);

    auto *bg = new TF1("fBG", "[0]*exp(-[1]*x)", 0.6, 1.4);
    bg->SetParameters(totalFun->GetParameter(0), totalFun->GetParameter(1));

    auto integratePeak = [&](double low, double high, double &background) {
        double yield = 0.0;
        double err2 = 0.0;
        background = 0.0;
        for (int i = sig->FindBin(low); i <= sig->FindBin(high); ++i) {
            const double center = sig->GetBinCenter(i);
            const double bgVal = bg->Eval(center);
            yield += sig->GetBinContent(i) - bgVal;
            background += bgVal;
            err2 += sig->GetBinError(i) * sig->GetBinError(i);
        }
        return std::pair<double, double>(yield, TMath::Sqrt(err2));
    };

    double omegaBg = 0.0;
    double phiBg = 0.0;
    const auto omega = integratePeak(omegaMass - 3.0 * omegaWidth, omegaMass + 3.0 * omegaWidth, omegaBg);
    const auto phi = integratePeak(phiMass - 3.0 * phiWidth, phiMass + 3.0 * phiWidth, phiBg);

    delete bg;
    return {omega.first, omega.second, omegaBg, phi.first, phi.second, phiBg};
}

void saveGraph(const std::vector<double> &pt, const std::vector<double> &ptErr,
               const std::vector<double> &y, const std::vector<double> &yErr,
               const char *name, const char *title, const char *yTitle, int color)
{
    if (pt.empty()) return;
    auto *graph = new TGraphErrors(pt.size(), pt.data(), y.data(), ptErr.data(), yErr.data());
    graph->SetName(name);
    graph->SetTitle(Form("%s;p_{T} (GeV/c);%s", title, yTitle));
    graph->SetMarkerStyle(20);
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->Write();

    auto *canvas = new TCanvas(Form("%s_canvas", name), title, 800, 600);
    canvas->SetGrid();
    graph->Draw("AP");
    canvas->Write();
    saveCanvasPng(canvas, name);

    delete canvas;
    delete graph;
}

bool shouldSkipSignificancePoint(double ptMin, double ptMax)
{
    constexpr double eps = 1e-6;
    const bool isAllPt = ptMax >= 9.999 && (ptMax - ptMin) >= 8.999;
    const bool isPt0To05 = ptMin <= eps && ptMax <= 0.5 + eps;
    return isAllPt || isPt0To05;
}

void saveSignificanceGraph(const std::vector<double> &pt, const std::vector<double> &ptErr,
                           const std::vector<double> &ptMin, const std::vector<double> &ptMax,
                           const std::vector<double> &y, const std::vector<double> &yErr,
                           const char *name, const char *title, const char *yTitle, int color)
{
    std::vector<double> filteredPt;
    std::vector<double> filteredPtErr;
    std::vector<double> filteredY;
    std::vector<double> filteredYErr;

    for (size_t i = 0; i < pt.size(); ++i) {
        if (i >= ptMin.size() || i >= ptMax.size() || i >= ptErr.size() ||
            i >= y.size() || i >= yErr.size()) {
            continue;
        }
        if (shouldSkipSignificancePoint(ptMin[i], ptMax[i])) continue;

        filteredPt.push_back(pt[i]);
        filteredPtErr.push_back(ptErr[i]);
        filteredY.push_back(y[i]);
        filteredYErr.push_back(yErr[i]);
    }

    if (filteredPt.empty()) return;

    auto *graph = new TGraphErrors(filteredPt.size(), filteredPt.data(), filteredY.data(),
                                   filteredPtErr.data(), filteredYErr.data());
    graph->SetName(name);
    graph->SetTitle(Form("%s;p_{T} (GeV/c);%s", title, yTitle));
    graph->SetMarkerStyle(20);
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetMinimum(1.0);
    graph->SetMaximum(250.0);
    graph->Write();

    auto *canvas = new TCanvas(Form("%s_canvas", name), title, 800, 600);
    canvas->SetGrid();
    canvas->SetLogy();
    graph->Draw("AP");
    auto *selectionLeg = CreateSignificanceSelectionLegend();
    selectionLeg->Draw();
    canvas->Write();
    saveCanvasPng(canvas, name);

    delete selectionLeg;
    delete canvas;
    delete graph;
}

void saveOmegaPhiSignificanceCanvas(const std::vector<double> &pt, const std::vector<double> &ptErr,
                                    const std::vector<double> &ptMin, const std::vector<double> &ptMax,
                                    const std::vector<double> &omegaY, const std::vector<double> &omegaYErr,
                                    const std::vector<double> &phiY, const std::vector<double> &phiYErr,
                                    const char *canvasName, const char *title, const char *yTitle)
{
    std::vector<double> filteredPt;
    std::vector<double> filteredPtErr;
    std::vector<double> filteredOmegaY;
    std::vector<double> filteredOmegaYErr;
    std::vector<double> filteredPhiY;
    std::vector<double> filteredPhiYErr;

    for (size_t i = 0; i < pt.size(); ++i) {
        if (i >= ptMin.size() || i >= ptMax.size() || i >= ptErr.size() ||
            i >= omegaY.size() || i >= omegaYErr.size() ||
            i >= phiY.size() || i >= phiYErr.size()) {
            continue;
        }
        if (shouldSkipSignificancePoint(ptMin[i], ptMax[i])) continue;

        filteredPt.push_back(pt[i]);
        filteredPtErr.push_back(ptErr[i]);
        filteredOmegaY.push_back(omegaY[i]);
        filteredOmegaYErr.push_back(omegaYErr[i]);
        filteredPhiY.push_back(phiY[i]);
        filteredPhiYErr.push_back(phiYErr[i]);
    }

    if (filteredPt.empty()) return;

    auto *gOmega = new TGraphErrors(filteredPt.size(), filteredPt.data(), filteredOmegaY.data(),
                                    filteredPtErr.data(), filteredOmegaYErr.data());
    auto *gPhi = new TGraphErrors(filteredPt.size(), filteredPt.data(), filteredPhiY.data(),
                                  filteredPtErr.data(), filteredPhiYErr.data());

    gOmega->SetName(Form("%s_omega", canvasName));
    gPhi->SetName(Form("%s_phi", canvasName));
    gOmega->SetTitle(Form("%s;p_{T} (GeV/c);%s", title, yTitle));
    gOmega->SetMarkerStyle(20);
    gOmega->SetMarkerColor(kBlue);
    gOmega->SetLineColor(kBlue);
    gOmega->SetMinimum(1.0);
    gOmega->SetMaximum(250.0);

    gPhi->SetMarkerStyle(21);
    gPhi->SetMarkerColor(kRed);
    gPhi->SetLineColor(kRed);

    auto *canvas = new TCanvas(canvasName, title, 800, 600);
    canvas->SetGrid();
    canvas->SetLogy();
    gOmega->Draw("APE1");
    gPhi->Draw("PE1 SAME");

    auto *legend = new TLegend(0.62, 0.74, 0.88, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(gOmega, "#omega", "lep");
    legend->AddEntry(gPhi, "#phi", "lep");
    legend->Draw();

    auto *selectionLeg = CreateSignificanceSelectionLegend();
    selectionLeg->Draw();
    canvas->Write();
    saveCanvasPng(canvas, canvasName);

    delete selectionLeg;
    delete legend;
    delete canvas;
    delete gPhi;
    delete gOmega;
}

} // namespace

void SetPtLt05YieldCollisionLabel(const char *label)
{
    gPtLt05CollisionLabel = label ? label : "";
}

void SetPtLt05YieldKinematicLabel(const char *label)
{
    gPtLt05KinematicLabel = label ? label : "";
}

void SetPtLt05YieldRapidityLabel(const char *label)
{
    gPtLt05RapidityLabel = label ? label : "";
}

void YieldCalcuration_CrystalBall_pol4_ptlt05(TFile *inputFitResult)
{
    if (!inputFitResult || inputFitResult->IsZombie()) {
        std::cerr << "Error: invalid peak-fit input file" << std::endl;
        return;
    }

    auto *outfile = new TFile("Yield_Results_CrystalBall_pol4_lowpt_exp_highpt.root", "RECREATE");
    TIter next(inputFitResult->GetListOfKeys());
    TKey *key = nullptr;

    while ((key = static_cast<TKey *>(next()))) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;

        auto *topDir = static_cast<TDirectory *>(key->ReadObj());
        auto *outTopDir = outfile->mkdir(topDir->GetName());

        std::vector<double> ptVec, ptErrVec, ptMinVec, ptMaxVec;
        std::vector<double> omegaYieldVec, omegaYieldErrVec, phiYieldVec, phiYieldErrVec;
        std::vector<double> omegaSBVec, omegaSBErrVec, phiSBVec, phiSBErrVec;
        std::vector<double> omegaSigVec, omegaSigErrVec, phiSigVec, phiSigErrVec;

        TIter nextPt(topDir->GetListOfKeys());
        TKey *keyPt = nullptr;
        while ((keyPt = static_cast<TKey *>(nextPt()))) {
            if (TString(keyPt->GetClassName()) != "TDirectoryFile") continue;

            auto *ptDir = static_cast<TDirectory *>(keyPt->ReadObj());
            auto *likeSignSig = static_cast<TH1F *>(ptDir->Get("LikeSignSig_fit"));
            auto *totalFit = static_cast<TF1 *>(ptDir->Get("totalfit"));
            auto *pRange = static_cast<TParameter<double> *>(ptDir->Get("ptrange"));
            auto *pMin = static_cast<TParameter<double> *>(ptDir->Get("ptmin"));
            auto *pMax = static_cast<TParameter<double> *>(ptDir->Get("ptmax"));

            if (!likeSignSig || !totalFit || !pRange || !pMin || !pMax) continue;

            auto *outPtDir = outTopDir->mkdir(ptDir->GetName());
            outPtDir->cd();

            PtLt05Yield y = isPol2Fit(totalFit) ?
                yieldCalCrystalBallPol2PtLt075(likeSignSig, totalFit) :
                yieldCalCrystalBallExpPtGe075(likeSignSig, totalFit);
            ptVec.push_back(0.5 * (pMin->GetVal() + pMax->GetVal()));
            ptErrVec.push_back(0.5 * pRange->GetVal());
            ptMinVec.push_back(pMin->GetVal());
            ptMaxVec.push_back(pMax->GetVal());
            omegaYieldVec.push_back(y.omegaYield);
            omegaYieldErrVec.push_back(y.omegaYieldErr);
            phiYieldVec.push_back(y.phiYield);
            phiYieldErrVec.push_back(y.phiYieldErr);

            const double omegaTotal = y.omegaYield + 2.0 * y.omegaBg;
            const double phiTotal = y.phiYield + 2.0 * y.phiBg;
            omegaSBVec.push_back(y.omegaBg > 0.0 ? y.omegaYield / y.omegaBg : 0.0);
            omegaSBErrVec.push_back(y.omegaBg > 0.0 ? y.omegaYieldErr / y.omegaBg : 0.0);
            phiSBVec.push_back(y.phiBg > 0.0 ? y.phiYield / y.phiBg : 0.0);
            phiSBErrVec.push_back(y.phiBg > 0.0 ? y.phiYieldErr / y.phiBg : 0.0);
            omegaSigVec.push_back(omegaTotal > 0.0 ? y.omegaYield / TMath::Sqrt(omegaTotal) : 0.0);
            omegaSigErrVec.push_back(omegaTotal > 0.0 ? TMath::Abs((y.omegaYield + 4.0 * y.omegaBg) / (2.0 * TMath::Power(omegaTotal, 1.5))) * y.omegaYieldErr : 0.0);
            phiSigVec.push_back(phiTotal > 0.0 ? y.phiYield / TMath::Sqrt(phiTotal) : 0.0);
            phiSigErrVec.push_back(phiTotal > 0.0 ? TMath::Abs((y.phiYield + 4.0 * y.phiBg) / (2.0 * TMath::Power(phiTotal, 1.5))) * y.phiYieldErr : 0.0);

            (new TParameter<double>("omega_yield", y.omegaYield))->Write();
            (new TParameter<double>("omega_yield_err", y.omegaYieldErr))->Write();
            (new TParameter<double>("omega_bg_under_peak", y.omegaBg))->Write();
            (new TParameter<double>("phi_yield", y.phiYield))->Write();
            (new TParameter<double>("phi_yield_err", y.phiYieldErr))->Write();
            (new TParameter<double>("phi_bg_under_peak", y.phiBg))->Write();
            pRange->Write("ptrange");
            pMin->Write("ptmin");
            pMax->Write("ptmax");

            auto *canvas = new TCanvas("cFitResult", Form("Fit Result %s", ptDir->GetName()), 800, 600);
            likeSignSig->SetMarkerStyle(20);
            likeSignSig->SetMarkerSize(0.8);
            likeSignSig->Draw("E1P");
            likeSignSig->GetXaxis()->SetRangeUser(0.0, 1.5);

            TF1 *bg = nullptr;
            TF1 *omega = nullptr;
            TF1 *phi = nullptr;
            if (isPol2Fit(totalFit)) {
                bg = new TF1("fBG_draw", "pol2", 0.6, 1.2);
                for (int i = 0; i < 3; ++i) bg->SetParameter(i, totalFit->GetParameter(i));
                omega = new TF1("fOmega_draw", "crystalball", 0.6, 1.2);
                for (int i = 0; i < 5; ++i) omega->SetParameter(i, totalFit->GetParameter(3 + i));
                phi = new TF1("fPhi_draw", "crystalball", 0.6, 1.2);
                for (int i = 0; i < 5; ++i) phi->SetParameter(i, totalFit->GetParameter(8 + i));
            } else {
                bg = new TF1("fBG_draw", "[0]*exp(-[1]*x)", 0.6, 1.2);
                bg->SetParameters(totalFit->GetParameter(0), totalFit->GetParameter(1));
                omega = new TF1("fOmega_draw", "crystalball", 0.6, 1.2);
                for (int i = 0; i < 5; ++i) omega->SetParameter(i, totalFit->GetParameter(2 + i));
                phi = new TF1("fPhi_draw", "crystalball", 0.6, 1.2);
                for (int i = 0; i < 5; ++i) phi->SetParameter(i, totalFit->GetParameter(7 + i));
            }
            bg->SetLineColor(kGreen + 2);
            bg->SetLineStyle(2);

            omega->SetLineColor(kBlue);
            omega->SetLineStyle(2);

            phi->SetLineColor(kRed);
            phi->SetLineStyle(2);

            bg->Draw("SAME");
            omega->Draw("SAME");
            phi->Draw("SAME");
            totalFit->SetLineColor(kMagenta);
            totalFit->SetLineWidth(3);
            totalFit->Draw("SAME");

            auto *legend = new TLegend(0.6, 0.4, 0.88, 0.65);
            legend->AddEntry(likeSignSig, "Data (LS Subtracted)", "lp");
            legend->AddEntry(totalFit, "Total Fit", "l");
            legend->AddEntry(omega, "#omega Signal (CB)", "l");
            legend->AddEntry(phi, "#phi Signal (CB)", "l");
            legend->AddEntry(bg, isPol2Fit(totalFit) ? "Background (pol2)" : "Background (exp)", "l");
            legend->Draw();
            canvas->Write();
            saveCanvasPng(canvas, "yield_fit_result");

            delete legend;
            delete canvas;
            delete bg;
            delete omega;
            delete phi;
        }

        outTopDir->cd();
        saveGraph(ptVec, ptErrVec, omegaYieldVec, omegaYieldErrVec, "omega_yield_ptspectrum", "Omega Yield", "raw yield", kBlue);
        saveGraph(ptVec, ptErrVec, phiYieldVec, phiYieldErrVec, "phi_yield_ptspectrum", "Phi Yield", "raw yield", kRed);
        saveGraph(ptVec, ptErrVec, omegaSBVec, omegaSBErrVec, "omega_s_over_b_ptspectrum", "Omega S/B", "S/B", kBlue);
        saveGraph(ptVec, ptErrVec, phiSBVec, phiSBErrVec, "phi_s_over_b_ptspectrum", "Phi S/B", "S/B", kRed);
        saveSignificanceGraph(ptVec, ptErrVec, ptMinVec, ptMaxVec,
                              omegaSigVec, omegaSigErrVec,
                              "omega_significance_s_over_sqrt_s_plus_2b_ptspectrum",
                              "Omega Significance", "S/#sqrt{S+2B}", kBlue);
        saveSignificanceGraph(ptVec, ptErrVec, ptMinVec, ptMaxVec,
                              phiSigVec, phiSigErrVec,
                              "phi_significance_s_over_sqrt_s_plus_2b_ptspectrum",
                              "Phi Significance", "S/#sqrt{S+2B}", kRed);
        saveOmegaPhiSignificanceCanvas(ptVec, ptErrVec, ptMinVec, ptMaxVec,
                                       omegaSigVec, omegaSigErrVec,
                                       phiSigVec, phiSigErrVec,
                                       "omega_phi_significance_s_over_sqrt_s_plus_2b_ptspectrum_canvas",
                                       "Omega/Phi Significance", "S/#sqrt{S+2B}");
    }

    outfile->Close();
    delete outfile;
    std::cout << "Finish yield calculation: pol2 for pt < 0.75 GeV/c, exp for pt >= 0.75 GeV/c" << std::endl;
}
