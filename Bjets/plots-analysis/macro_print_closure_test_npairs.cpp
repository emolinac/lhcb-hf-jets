#include <TCanvas.h>
#include <vector>
#include <iostream>
#include "../Settings.h"

#include "../../Helpers_IC.h"

#include "../../include/analysis-constants.h"
#include "../../include/analysis-binning.h"
#include "../../include/analysis-cuts.cpp"
#include "../../include/analysis-cuts.h"
#include "../../include/directories.h"
#include "../../include/names.h"
#include "../../include/TBJetsMC.h"
#include "../../include/TBJetsMC.C"
#include "../../include/utils.cpp"
#include "../../include/utils.h"
#include "../../include/utils-visual.cpp"
#include "../../include/utils-visual.h"

double size_xlabel_text = 33;
double size_ylabel_text = 33;

double size_xtitle_text = 35;
double size_ytitle_text = 35;

double size_legend_text = 30;

double size_latex_tag = 35;

double xtitle_offset = 1.25;
double ytitle_offset = 1.50;

using namespace std;

void macro_print_closure_test_npairs(const int bin = 4)
{
        TCanvas* c = new TCanvas("c","",1080,720);
        c->Draw();

        gStyle->SetPaintTextFormat("4.2f");
        gStyle->SetLegendFont(133);
        gStyle->SetLegendTextSize(size_legend_text);
        gStyle->SetEndErrorSize(10);

        TFile *f_rljetpthfpt   = new TFile((output_folder + "bjets_closuretest_npairs_rljetpthfpt.root").c_str());
        TFile *f_rljetptweight = new TFile((output_folder + "bjets_closuretest_npairs_rljetptweight.root").c_str());

        TH1F* h_ct_rljetpthfpt;
        TH1F* h_ct_rljetptweight;
        THStack* hs = new THStack();
        TLegend* l = new TLegend(0.65,0.7,0.90 - gPad->GetRightMargin(),1- gPad->GetTopMargin());

        h_ct_rljetpthfpt   = (TH1F*) f_rljetpthfpt->Get(Form("pseudodata_to_truth_eec%i",bin));
        h_ct_rljetptweight = (TH1F*) f_rljetptweight->Get(Form("pseudodata_to_truth_eec%i",bin));

        set_histogram_style(h_ct_rljetpthfpt, corr_marker_color_jet_pt[bin], std_line_width, corr_marker_style_jet_pt[bin], std_marker_size + 1);
        set_histogram_style(h_ct_rljetptweight, corr_marker_color_jet_pt[bin], std_line_width, std_marker_style_jet_pt[bin], std_marker_size + 1);

        hs->Add(h_ct_rljetpthfpt  , "E1 P X0");
        hs->Add(h_ct_rljetptweight, "E1 P X0");
        l->SetHeader(Form("%.1f<p_{T,jet}<%.1f GeV", pt_binedges[bin], pt_binedges[bin + 1]),"c");
        l->AddEntry(h_ct_rljetpthfpt,"3^{rd} dim: #it{p}_{T, HF}","p");
        l->AddEntry(h_ct_rljetptweight,"3^{rd} dim: #it{p}_{T} weights","p");

        hs->Draw("NOSTACK");
        
        hs->GetXaxis()->SetLabelFont(133);
        hs->GetXaxis()->SetTitleFont(133);
        hs->GetXaxis()->SetLabelSize(size_xlabel_text);
        hs->GetXaxis()->SetLabelOffset(0.005);
        hs->GetXaxis()->SetTitleSize(size_xtitle_text);
        hs->GetXaxis()->SetTitleOffset(xtitle_offset);        
        hs->GetYaxis()->SetLabelFont(133);
        hs->GetYaxis()->SetTitleFont(133);
        hs->GetYaxis()->SetLabelSize(size_ylabel_text);
        hs->GetYaxis()->SetLabelOffset(0.0075);
        hs->GetYaxis()->SetTitleSize(size_ytitle_text);
        hs->GetYaxis()->SetTitleOffset(ytitle_offset);
        
        hs->SetTitle(";#it{R}_{L};EEC(Pseudodata/Truth)");

        hs->GetXaxis()->SetRangeUser(rl_nominal_binning[0],rl_nominal_binning[nbin_rl_nominal]);
        hs->SetMaximum(1.5);
        hs->SetMinimum(0.5);

        l->Draw("same");

        gPad->SetLogx(1);

        TLine* line = new TLine(unfolding_rl_nominal_binning[1], 1, unfolding_rl_nominal_binning[nbin_rl_nominal_unfolding-1], 1);

        line->Draw("same");

        c->Print(Form("./plots/closure_test_npairs_jetpt%i.pdf",bin));
}
