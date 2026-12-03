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
#include <TNamed.h>
#include <TVectorF.h>
#include <TGraphErrors.h>
#include <TMath.h>
#include <TFitResult.h>
#include <TMatrixDSym.h>
#include <algorithm>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

TString gYieldCrystalBallPol4OutputFileName = "Yield_Results_CrystalBall_pol4.root";
double gYieldCrystalBallPol4InclusivePtMin = 0.0;
double gYieldCrystalBallPol4InclusivePtMax = 10.0;
bool gYieldCrystalBallPol4PerEventSpectraEnabled = false;

void SetYieldCrystalBallPol4OutputFileName(const char *outputFileName)
{
    if (outputFileName && outputFileName[0] != '\0') gYieldCrystalBallPol4OutputFileName = outputFileName;
}

void SetYieldCrystalBallPol4InclusivePtRange(double ptMin, double ptMax)
{
    if (ptMin < ptMax) {
        gYieldCrystalBallPol4InclusivePtMin = ptMin;
        gYieldCrystalBallPol4InclusivePtMax = ptMax;
    }
}

void SetYieldCrystalBallPol4PerEventSpectraEnabled(bool enabled)
{
    gYieldCrystalBallPol4PerEventSpectraEnabled = enabled;
}

struct Yield {
    double Omega_yield;
    double Omega_yield_err;
    double Omega_bg;
    double Phi_yield;
    double Phi_yield_err;
    double Phi_bg;
};

struct RapidityYieldSeries {
    std::vector<double> center;
    std::vector<double> halfWidth;
    std::vector<double> omega;
    std::vector<double> omegaErr;
    std::vector<double> phi;
    std::vector<double> phiErr;
    std::vector<double> nEvents;
};

Yield yieldCal_CrystalBall_pol4(TH1 *Sig, TF1 *Totalfun) {
    if (!Sig || !Totalfun) return {0,0,0,0,0,0};
    
    double Omega_mass = Totalfun->GetParameter(6);
    double Omega_width = Totalfun->GetParameter(7);
    double Phi_mass = Totalfun->GetParameter(11);
    double Phi_width = Totalfun->GetParameter(12);

    double Omega_Down = Omega_mass - 3 * Omega_width;
    double Omega_UP = Omega_mass + 3 * Omega_width;
    double Phi_Down = Phi_mass - 3 * Phi_width;
    double Phi_UP = Phi_mass + 3 * Phi_width;

    TF1 *fBG = new TF1("fBG", "pol4", 0.6, 1.4);
    for(int i=0; i<5; ++i) fBG->SetParameter(i, Totalfun->GetParameter(i));

    double Omega_yield = 0;
    double Omega_err2 = 0;
    double Omega_bg = 0;
    for (int i = Sig->FindBin(Omega_Down); i <= Sig->FindBin(Omega_UP); ++i) {
        double bin_center = Sig->GetBinCenter(i);
        double bin_content = Sig->GetBinContent(i);
        double bin_err = Sig->GetBinError(i);
        double bg_val = fBG->Eval(bin_center);
        
        Omega_yield += (bin_content - bg_val);
        Omega_bg += bg_val;
        Omega_err2 += bin_err * bin_err;
    }
    double Omega_yield_err = TMath::Sqrt(Omega_err2);

    double Phi_yield = 0;
    double Phi_err2 = 0;
    double Phi_bg = 0;
    for (int i = Sig->FindBin(Phi_Down); i <= Sig->FindBin(Phi_UP); ++i) {
        double bin_center = Sig->GetBinCenter(i);
        double bin_content = Sig->GetBinContent(i);
        double bin_err = Sig->GetBinError(i);
        double bg_val = fBG->Eval(bin_center);
        
        Phi_yield += (bin_content - bg_val);
        Phi_bg += bg_val;
        Phi_err2 += bin_err * bin_err;
    }
    double Phi_yield_err = TMath::Sqrt(Phi_err2);

    delete fBG;

    return {Omega_yield, Omega_yield_err, Omega_bg, Phi_yield, Phi_yield_err, Phi_bg};
}

void ProcessRapidityYieldTree(TDirectory *inputDir, TDirectory *outputDir,
                              RapidityYieldSeries &series, double yMin = 0., double yMax = 0.)
{
    if (auto *parameter = dynamic_cast<TParameter<double> *>(inputDir->Get("ymin"))) yMin = parameter->GetVal();
    if (auto *parameter = dynamic_cast<TParameter<double> *>(inputDir->Get("ymax"))) yMax = parameter->GetVal();
    outputDir->cd();
    TObject *metadata;
    if ((metadata = inputDir->Get("ymin"))) metadata->Write("ymin");
    if ((metadata = inputDir->Get("ymax"))) metadata->Write("ymax");
    if ((metadata = inputDir->Get("sourceDirectory"))) metadata->Write("sourceDirectory");

    auto *signal = dynamic_cast<TH1 *>(inputDir->Get("LikeSignSig_fit"));
    auto *fit = dynamic_cast<TF1 *>(inputDir->Get("totalfit"));
    auto *ptRange = dynamic_cast<TParameter<double> *>(inputDir->Get("ptrange"));
    auto *ptMin = dynamic_cast<TParameter<double> *>(inputDir->Get("ptmin"));
    auto *ptMax = dynamic_cast<TParameter<double> *>(inputDir->Get("ptmax"));
    auto *nEvents = dynamic_cast<TParameter<double> *>(inputDir->Get("nEvents"));
    if (signal && fit && ptRange && ptMin && ptMax) {
        const Yield yield = yieldCal_CrystalBall_pol4(signal, fit);
        (new TParameter<double>("omega_yield", yield.Omega_yield))->Write();
        (new TParameter<double>("omega_yield_err", yield.Omega_yield_err))->Write();
        (new TParameter<double>("phi_yield", yield.Phi_yield))->Write();
        (new TParameter<double>("phi_yield_err", yield.Phi_yield_err))->Write();
        ptRange->Write("ptrange");
        ptMin->Write("ptmin");
        ptMax->Write("ptmax");
        if (nEvents) nEvents->Write("nEvents");
        const bool isInclusivePt =
            ptMin->GetVal() <= gYieldCrystalBallPol4InclusivePtMin + 1.e-6 &&
            ptMax->GetVal() >= gYieldCrystalBallPol4InclusivePtMax - 1.e-6;
        if (isInclusivePt && yMax > yMin) {
            series.center.push_back(0.5 * (yMin + yMax));
            series.halfWidth.push_back(0.5 * (yMax - yMin));
            series.omega.push_back(yield.Omega_yield);
            series.omegaErr.push_back(yield.Omega_yield_err);
            series.phi.push_back(yield.Phi_yield);
            series.phiErr.push_back(yield.Phi_yield_err);
            series.nEvents.push_back(nEvents ? nEvents->GetVal() : -1.0);
        }
        return;
    }
    TIter next(inputDir->GetListOfKeys());
    TKey *key;
    while ((key = static_cast<TKey *>(next()))) {
        if (TString(key->GetClassName()) != "TDirectoryFile") continue;
        auto *childInput = static_cast<TDirectory *>(key->ReadObj());
        auto *childOutput = outputDir->mkdir(childInput->GetName());
        ProcessRapidityYieldTree(childInput, childOutput, series, yMin, yMax);
    }
}

void WriteRapidityYieldGraphs(TDirectory *outputDir, const RapidityYieldSeries &series)
{
    if (series.center.empty()) return;
    std::cout << "Writing inclusive-pT rapidity yields with " << series.center.size()
              << " rapidity bins" << std::endl;
    outputDir->cd();
    auto writeGraph = [&](const std::vector<double> &yield, const std::vector<double> &yieldErr,
                          const char *name, const char *title, const char *yAxisTitle) {
        auto *graph = new TGraphErrors(series.center.size(), series.center.data(), yield.data(),
                                       series.halfWidth.data(), yieldErr.data());
        graph->SetName(name);
        graph->SetTitle(Form("%s;#it{y}_{#mu#mu};%s", title, yAxisTitle));
        graph->SetMarkerStyle(kFullCircle);
        graph->SetMarkerColor(kBlack);
        graph->SetLineColor(kBlack);
        graph->Write();
        auto *canvas = new TCanvas(Form("%s_canvas", name), title, 800, 600);
        canvas->SetGrid();
        graph->Draw("APZ");
        double rapidityMin = series.center.front() - series.halfWidth.front();
        double rapidityMax = series.center.front() + series.halfWidth.front();
        for (size_t i = 1; i < series.center.size(); ++i) {
            rapidityMin = std::min(rapidityMin, series.center[i] - series.halfWidth[i]);
            rapidityMax = std::max(rapidityMax, series.center[i] + series.halfWidth[i]);
        }
        graph->GetXaxis()->SetLimits(rapidityMin, rapidityMax);
        canvas->Write();
        delete canvas;
        delete graph;
    };
    writeGraph(series.omega, series.omegaErr, "omega_yield_rapidity",
               "#omega rapidity yield", "raw yield");
    writeGraph(series.phi, series.phiErr, "phi_yield_rapidity",
               "#phi rapidity yield", "raw yield");

    if (gYieldCrystalBallPol4PerEventSpectraEnabled) {
        const bool hasValidEventCounts =
            series.nEvents.size() == series.center.size() &&
            std::all_of(series.nEvents.begin(), series.nEvents.end(),
                        [](double nEvents) { return nEvents > 0.0; });
        if (!hasValidEventCounts) {
            std::cerr << "Warning: Missing or non-positive nEvents; skipping per-event rapidity yield graphs"
                      << std::endl;
            return;
        }

        std::vector<double> omegaPerEvent(series.center.size());
        std::vector<double> omegaPerEventErr(series.center.size());
        std::vector<double> phiPerEvent(series.center.size());
        std::vector<double> phiPerEventErr(series.center.size());
        for (size_t i = 0; i < series.center.size(); ++i) {
            omegaPerEvent[i] = series.omega[i] / series.nEvents[i];
            omegaPerEventErr[i] = series.omegaErr[i] / series.nEvents[i];
            phiPerEvent[i] = series.phi[i] / series.nEvents[i];
            phiPerEventErr[i] = series.phiErr[i] / series.nEvents[i];
        }
        writeGraph(omegaPerEvent, omegaPerEventErr,
                   "omega_yield_per_event_rapidity", "#omega yield per event vs rapidity",
                   "yield / N_{events}");
        writeGraph(phiPerEvent, phiPerEventErr,
                   "phi_yield_per_event_rapidity", "#phi yield per event vs rapidity",
                   "yield / N_{events}");
    }
}

void YieldCalcuration_CrystalBall_pol4(TFile *input_FitResult) {
    TFile *outfile = new TFile(gYieldCrystalBallPol4OutputFileName, "RECREATE");
    TIter next(input_FitResult->GetListOfKeys());
    TKey *key;
    while ((key = (TKey *)next())) {
        if (TString(key->GetClassName()) == "TDirectoryFile") {
            TDirectory *topDir = (TDirectory *)key->ReadObj();
            TDirectory *outTopDir = outfile->mkdir(topDir->GetName());
            std::vector<double> pt_vec, pt_err_vec, omega_yield_vec, omega_yield_err_vec, phi_yield_vec, phi_yield_err_vec;
            std::vector<double> n_events_vec;
            std::vector<double> omega_s_over_b_vec, omega_s_over_b_err_vec, omega_significance_vec, omega_significance_err_vec;
            std::vector<double> phi_s_over_b_vec, phi_s_over_b_err_vec, phi_significance_vec, phi_significance_err_vec;
            std::vector<double> omega_mean_vec, omega_mean_err_vec, omega_sigma_vec, omega_sigma_err_vec;
            std::vector<double> omega_alpha_vec, omega_alpha_err_vec, omega_n_vec, omega_n_err_vec;
            std::vector<double> phi_mean_vec, phi_mean_err_vec, phi_sigma_vec, phi_sigma_err_vec;
            std::vector<double> phi_alpha_vec, phi_alpha_err_vec, phi_n_vec, phi_n_err_vec;
            
            TIter nextPt(topDir->GetListOfKeys());
            TKey *keyPt;
            while ((keyPt = (TKey *)nextPt())) {
                if (TString(keyPt->GetClassName()) == "TDirectoryFile") {
                    TDirectory *ptDir = (TDirectory *)keyPt->ReadObj();
                    if (TString(ptDir->GetName()) == "rapiditySlices") continue;
                    TDirectory *outPtDir = outTopDir->mkdir(ptDir->GetName());

                    TH1F *LikeSignSig = (TH1F *)ptDir->Get("LikeSignSig_fit");
                    TF1 *totalfit = (TF1 *)ptDir->Get("totalfit");
                    TFitResult *fitRes = (TFitResult*)ptDir->Get("fitResult");
                    TParameter<double>* p_range = (TParameter<double>*)ptDir->Get("ptrange");
                    TParameter<double>* p_min = (TParameter<double>*)ptDir->Get("ptmin");
                    TParameter<double>* p_max = (TParameter<double>*)ptDir->Get("ptmax");
                    TParameter<double>* p_nEvents = (TParameter<double>*)ptDir->Get("nEvents");

                    if(LikeSignSig && totalfit && p_range && p_min && p_max) {
                        Yield y = yieldCal_CrystalBall_pol4(LikeSignSig, totalfit);

                        // Only add to spectrum vectors if it's not a total pt bin (e.g., range < 9.0)
                        if (p_range->GetVal() < 9.0) {
                            pt_vec.push_back(0.5 * (p_max->GetVal() + p_min->GetVal()));
                            pt_err_vec.push_back(0.5 * p_range->GetVal());
                            omega_yield_vec.push_back(y.Omega_yield);
                            omega_yield_err_vec.push_back(y.Omega_yield_err);
                            phi_yield_vec.push_back(y.Phi_yield);
                            phi_yield_err_vec.push_back(y.Phi_yield_err);
                            n_events_vec.push_back(p_nEvents ? p_nEvents->GetVal() : -1.0);

                            const double omega_bg = y.Omega_bg;
                            const double phi_bg = y.Phi_bg;
                            const double omega_total_for_sig = y.Omega_yield + 2.0 * omega_bg;
                            const double phi_total_for_sig = y.Phi_yield + 2.0 * phi_bg;

                            omega_s_over_b_vec.push_back(omega_bg > 0.0 ? y.Omega_yield / omega_bg : 0.0);
                            omega_s_over_b_err_vec.push_back(omega_bg > 0.0 ? y.Omega_yield_err / omega_bg : 0.0);
                            omega_significance_vec.push_back(omega_total_for_sig > 0.0 ? y.Omega_yield / TMath::Sqrt(omega_total_for_sig) : 0.0);
                            omega_significance_err_vec.push_back(omega_total_for_sig > 0.0 ? TMath::Abs((y.Omega_yield + 4.0 * omega_bg) / (2.0 * TMath::Power(omega_total_for_sig, 1.5))) * y.Omega_yield_err : 0.0);

                            phi_s_over_b_vec.push_back(phi_bg > 0.0 ? y.Phi_yield / phi_bg : 0.0);
                            phi_s_over_b_err_vec.push_back(phi_bg > 0.0 ? y.Phi_yield_err / phi_bg : 0.0);
                            phi_significance_vec.push_back(phi_total_for_sig > 0.0 ? y.Phi_yield / TMath::Sqrt(phi_total_for_sig) : 0.0);
                            phi_significance_err_vec.push_back(phi_total_for_sig > 0.0 ? TMath::Abs((y.Phi_yield + 4.0 * phi_bg) / (2.0 * TMath::Power(phi_total_for_sig, 1.5))) * y.Phi_yield_err : 0.0);

                            // Omega parameters (Pars 5-9)
                            omega_mean_vec.push_back(totalfit->GetParameter(6));
                            omega_mean_err_vec.push_back(totalfit->GetParError(6));
                            omega_sigma_vec.push_back(totalfit->GetParameter(7));
                            omega_sigma_err_vec.push_back(totalfit->GetParError(7));
                            omega_alpha_vec.push_back(totalfit->GetParameter(8));
                            omega_alpha_err_vec.push_back(totalfit->GetParError(8));
                            omega_n_vec.push_back(totalfit->GetParameter(9));
                            omega_n_err_vec.push_back(totalfit->GetParError(9));

                            // Phi parameters (Pars 10-14)
                            phi_mean_vec.push_back(totalfit->GetParameter(11));
                            phi_mean_err_vec.push_back(totalfit->GetParError(11));
                            phi_sigma_vec.push_back(totalfit->GetParameter(12));
                            phi_sigma_err_vec.push_back(totalfit->GetParError(12));
                            phi_alpha_vec.push_back(totalfit->GetParameter(13));
                            phi_alpha_err_vec.push_back(totalfit->GetParError(13));
                            phi_n_vec.push_back(totalfit->GetParameter(14));
                            phi_n_err_vec.push_back(totalfit->GetParError(14));
                        }

                        // --- Add Canvas for Fit Visualization ---
                        outPtDir->cd();
                        // Save calculated Yields
                        (new TParameter<double>("omega_yield", y.Omega_yield))->Write();
                        (new TParameter<double>("omega_yield_err", y.Omega_yield_err))->Write();
                        (new TParameter<double>("omega_bg_under_peak", y.Omega_bg))->Write();
                        (new TParameter<double>("phi_yield", y.Phi_yield))->Write();
                        (new TParameter<double>("phi_yield_err", y.Phi_yield_err))->Write();
                        (new TParameter<double>("phi_bg_under_peak", y.Phi_bg))->Write();
                        p_range->Write("ptrange");
                        p_min->Write("ptmin");
                        p_max->Write("ptmax");
                        if (p_nEvents) p_nEvents->Write("nEvents");

                        TCanvas *cFit = new TCanvas("cFitResult", Form("Fit Result %s", ptDir->GetName()), 800, 600);
                        gStyle->SetOptFit(1111);
                        LikeSignSig->SetMarkerStyle(20); LikeSignSig->SetMarkerSize(0.8);
                        LikeSignSig->Draw("E1P");
                        LikeSignSig->GetXaxis()->SetRangeUser(0,1.5);

                        TF1 *fBG = new TF1("fBG_draw", "pol4", 0.6, 1.2);
                        for(int i=0; i<5; ++i) fBG->SetParameter(i, totalfit->GetParameter(i));
                        fBG->SetLineColor(kGreen+2); fBG->SetLineStyle(2);

                        TF1 *fOmega = new TF1("fOmega_draw", "crystalball", 0.6, 1.2);
                        for(int i=0; i<5; ++i) fOmega->SetParameter(i, totalfit->GetParameter(5+i));
                        fOmega->SetLineColor(kBlue); fOmega->SetLineStyle(2);

                        TF1 *fPhi = new TF1("fPhi_draw", "crystalball", 0.6, 1.2);
                        for(int i=0; i<5; ++i) fPhi->SetParameter(i, totalfit->GetParameter(10+i));
                        fPhi->SetLineColor(kRed); fPhi->SetLineStyle(2);

                        fBG->Draw("SAME"); fOmega->Draw("SAME"); fPhi->Draw("SAME");
                        totalfit->SetLineColor(kMagenta); totalfit->SetLineWidth(3);
                        totalfit->Draw("SAME");

                        TLegend *leg = new TLegend(0.6, 0.4, 0.88, 0.65);
                        leg->AddEntry(LikeSignSig, "Data (LS Subtracted)", "lp");
                        leg->AddEntry(totalfit, "Total Fit", "l");
                        leg->AddEntry(fOmega, "#omega Signal (CB)", "l");
                        leg->AddEntry(fPhi, "#phi Signal (CB)", "l");
                        leg->AddEntry(fBG, "Background (Pol4)", "l");
                        leg->Draw();

                        cFit->Write();
                        delete cFit; delete fBG; delete fOmega; delete fPhi;
                    }
                }
            }
            auto *inputRapiditySlices = dynamic_cast<TDirectory *>(topDir->Get("rapiditySlices"));
            if (inputRapiditySlices) {
                auto *outputRapiditySlices = outTopDir->mkdir("rapiditySlices");
                RapidityYieldSeries rapiditySeries;
                ProcessRapidityYieldTree(inputRapiditySlices, outputRapiditySlices, rapiditySeries);
                auto *rapidityYieldDir = outTopDir->mkdir("rapidityYield");
                WriteRapidityYieldGraphs(rapidityYieldDir, rapiditySeries);
            }

            outTopDir->cd();
            if (!pt_vec.empty()) {
                TGraphErrors *g_omega = new TGraphErrors(pt_vec.size(), &pt_vec[0], &omega_yield_vec[0], &pt_err_vec[0], &omega_yield_err_vec[0]);
                g_omega->SetMarkerColor(kBlack);
                g_omega->SetLineColor(kBlack);
                g_omega->Write("omega_yield_ptspectrum");
                TGraphErrors *g_phi = new TGraphErrors(pt_vec.size(), &pt_vec[0], &phi_yield_vec[0], &pt_err_vec[0], &phi_yield_err_vec[0]);
                g_phi->SetMarkerColor(kBlack);
                g_phi->SetLineColor(kBlack);
                g_phi->Write("phi_yield_ptspectrum");

                if (gYieldCrystalBallPol4PerEventSpectraEnabled) {
                    const bool hasValidEventCounts =
                        n_events_vec.size() == pt_vec.size() &&
                        std::all_of(n_events_vec.begin(), n_events_vec.end(),
                                    [](double nEvents) { return nEvents > 0.0; });
                    if (hasValidEventCounts) {
                        std::vector<double> omegaPerEvent(pt_vec.size());
                        std::vector<double> omegaPerEventErr(pt_vec.size());
                        std::vector<double> phiPerEvent(pt_vec.size());
                        std::vector<double> phiPerEventErr(pt_vec.size());
                        for (size_t i = 0; i < pt_vec.size(); ++i) {
                            omegaPerEvent[i] = omega_yield_vec[i] / n_events_vec[i];
                            omegaPerEventErr[i] = omega_yield_err_vec[i] / n_events_vec[i];
                            phiPerEvent[i] = phi_yield_vec[i] / n_events_vec[i];
                            phiPerEventErr[i] = phi_yield_err_vec[i] / n_events_vec[i];
                        }

                        auto writePerEventPtGraph = [&](const std::vector<double> &yield,
                                                        const std::vector<double> &yieldErr,
                                                        const char *name, const char *title) {
                            auto *graph = new TGraphErrors(pt_vec.size(), pt_vec.data(), yield.data(),
                                                           pt_err_vec.data(), yieldErr.data());
                            graph->SetName(name);
                            graph->SetTitle(Form("%s;#it{p}_{T} (GeV/#it{c});yield / N_{events}", title));
                            graph->SetMarkerStyle(kFullCircle);
                            graph->SetMarkerColor(kBlack);
                            graph->SetLineColor(kBlack);
                            graph->Write();

                            auto *canvas = new TCanvas(Form("%s_canvas", name), title, 800, 600);
                            canvas->SetGrid();
                            graph->Draw("APZ");
                            canvas->Write();
                            delete canvas;
                            delete graph;
                        };
                        writePerEventPtGraph(omegaPerEvent, omegaPerEventErr,
                                             "omega_yield_per_event_ptspectrum",
                                             "#omega yield per event vs p_{T}");
                        writePerEventPtGraph(phiPerEvent, phiPerEventErr,
                                             "phi_yield_per_event_ptspectrum",
                                             "#phi yield per event vs p_{T}");
                    } else {
                        std::cerr << "Warning: Missing or non-positive nEvents; skipping per-event pT yield graphs in "
                                  << topDir->GetName() << std::endl;
                    }
                }

                auto saveParamGraph = [&](std::vector<double>& y, std::vector<double>& yerr, const char* name, const char* title, const char* ytitle, int color) {
                    TGraphErrors *gr = new TGraphErrors(pt_vec.size(), &pt_vec[0], &y[0], &pt_err_vec[0], &yerr[0]);
                    gr->SetName(name);
                    gr->SetTitle(Form("%s;p_{T} (GeV/c);%s", title, ytitle));
                    gr->SetMarkerStyle(20);
                    gr->SetMarkerColor(color);
                    gr->SetLineColor(color);
                    gr->Write();

                    TCanvas *c = new TCanvas(Form("%s_canvas", name), title, 800, 600);
                    c->SetGrid();
                    gr->Draw("AP");
                    c->Write();
                    delete c;
                    delete gr;
                };

                auto saveOmegaPhiOverlayCanvas = [&](std::vector<double>& omegaY, std::vector<double>& omegaYerr,
                                                     std::vector<double>& phiY, std::vector<double>& phiYerr,
                                                     const char* canvasName, const char* title, const char* ytitle) {
                    TGraphErrors *gOmega = new TGraphErrors(pt_vec.size(), &pt_vec[0], &omegaY[0], &pt_err_vec[0], &omegaYerr[0]);
                    TGraphErrors *gPhi = new TGraphErrors(pt_vec.size(), &pt_vec[0], &phiY[0], &pt_err_vec[0], &phiYerr[0]);

                    gOmega->SetName(Form("%s_omega", canvasName));
                    gPhi->SetName(Form("%s_phi", canvasName));
                    gOmega->SetTitle(Form("%s;p_{T} (GeV/c);%s", title, ytitle));
                    gOmega->SetMarkerStyle(20);
                    gOmega->SetMarkerColor(kBlue);
                    gOmega->SetLineColor(kBlue);
                    gPhi->SetMarkerStyle(21);
                    gPhi->SetMarkerColor(kRed);
                    gPhi->SetLineColor(kRed);

                    double yMin = 0.0;
                    double yMax = 0.0;
                    bool first = true;
                    for (size_t i = 0; i < pt_vec.size(); ++i) {
                        const double vals[] = {omegaY[i] - omegaYerr[i], phiY[i] - phiYerr[i],
                                               omegaY[i] + omegaYerr[i], phiY[i] + phiYerr[i]};
                        for (double v : vals) {
                            if (first) {
                                yMin = yMax = v;
                                first = false;
                            } else {
                                yMin = std::min(yMin, v);
                                yMax = std::max(yMax, v);
                            }
                        }
                    }

                    TCanvas *c = new TCanvas(canvasName, title, 800, 600);
                    c->SetGrid();
                    gOmega->Draw("APE1");
                    if (yMax > yMin) {
                        gOmega->SetMinimum(yMin < 0.0 ? yMin * 1.2 : 0.0);
                        gOmega->SetMaximum(yMax * 1.25);
                    }
                    gPhi->Draw("PE1 SAME");

                    TLegend *leg = new TLegend(0.62, 0.74, 0.88, 0.88);
                    leg->SetBorderSize(0);
                    leg->SetFillStyle(0);
                    leg->AddEntry(gOmega, "#omega", "lep");
                    leg->AddEntry(gPhi, "#phi", "lep");
                    leg->Draw();

                    c->Write();
                    delete leg;
                    delete c;
                    delete gOmega;
                    delete gPhi;
                };

                saveParamGraph(omega_mean_vec, omega_mean_err_vec, "omega_mean_ptspectrum", "Omega Mean Mass", "Mean (GeV/c^{2})", kBlue);
                saveParamGraph(omega_sigma_vec, omega_sigma_err_vec, "omega_sigma_ptspectrum", "Omega Sigma", "#sigma (GeV/c^{2})", kBlue);
                saveParamGraph(omega_alpha_vec, omega_alpha_err_vec, "omega_alpha_ptspectrum", "Omega Alpha", "#alpha", kBlue);
                saveParamGraph(omega_n_vec, omega_n_err_vec, "omega_n_ptspectrum", "Omega n", "n", kBlue);
                saveParamGraph(omega_s_over_b_vec, omega_s_over_b_err_vec, "omega_s_over_b_ptspectrum", "Omega S/B", "S/B", kBlue);
                saveParamGraph(omega_significance_vec, omega_significance_err_vec, "omega_significance_s_over_sqrt_s_plus_2b_ptspectrum", "Omega Significance", "S/#sqrt{S+2B}", kBlue);

                saveParamGraph(phi_mean_vec, phi_mean_err_vec, "phi_mean_ptspectrum", "Phi Mean Mass", "Mean (GeV/c^{2})", kRed);
                saveParamGraph(phi_sigma_vec, phi_sigma_err_vec, "phi_sigma_ptspectrum", "Phi Sigma", "#sigma (GeV/c^{2})", kRed);
                saveParamGraph(phi_alpha_vec, phi_alpha_err_vec, "phi_alpha_ptspectrum", "Phi Alpha", "#alpha", kRed);
                saveParamGraph(phi_n_vec, phi_n_err_vec, "phi_n_ptspectrum", "Phi n", "n", kRed);
                saveParamGraph(phi_s_over_b_vec, phi_s_over_b_err_vec, "phi_s_over_b_ptspectrum", "Phi S/B", "S/B", kRed);
                saveParamGraph(phi_significance_vec, phi_significance_err_vec, "phi_significance_s_over_sqrt_s_plus_2b_ptspectrum", "Phi Significance", "S/#sqrt{S+2B}", kRed);
                saveOmegaPhiOverlayCanvas(omega_s_over_b_vec, omega_s_over_b_err_vec,
                                          phi_s_over_b_vec, phi_s_over_b_err_vec,
                                          "omega_phi_s_over_b_ptspectrum_canvas", "Omega/Phi S/B", "S/B");
                saveOmegaPhiOverlayCanvas(omega_significance_vec, omega_significance_err_vec,
                                          phi_significance_vec, phi_significance_err_vec,
                                          "omega_phi_significance_s_over_sqrt_s_plus_2b_ptspectrum_canvas",
                                          "Omega/Phi Significance", "S/#sqrt{S+2B}");

                // --- Add Canvas for Omega Spectrum ---
                TCanvas *c_omega = new TCanvas("omega_yield_canvas", "Omega Yield Spectrum", 800, 600);
                c_omega->SetLogy();
                c_omega->SetGrid();
                g_omega->SetMarkerStyle(20);
                g_omega->SetMarkerSize(1.0);
                g_omega->SetMarkerColor(kBlack);
                g_omega->GetXaxis()->SetTitle("p_{T} (GeV/c)");
                g_omega->GetYaxis()->SetTitle("raw yield");
                g_omega->Draw("AP"); // AP: Axis and Points (no lines)
                c_omega->Write();
                delete c_omega;

                // --- Add Canvas for Phi Spectrum ---
                TCanvas *c_phi = new TCanvas("phi_yield_canvas", "Phi Yield Spectrum", 800, 600);
                c_phi->SetLogy();
                c_phi->SetGrid();
                g_phi->SetMarkerStyle(20);
                g_phi->SetMarkerSize(1.0);
                g_phi->SetMarkerColor(kBlack);
                g_phi->GetXaxis()->SetTitle("p_{T} (GeV/c)");
                g_phi->GetYaxis()->SetTitle("raw yield");
                g_phi->Draw("AP"); // AP: Axis and Points (no lines)
                c_phi->Write();
                delete c_phi;
            }
        }
    }
    outfile->Close();
    delete outfile;
    std::cout << "Finish Yield calculation (pol4) with correct error propagation" << std::endl;
}
