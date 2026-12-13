#include <TCanvas.h>
#include <vector>
#include <iostream>
#include "Settings.h"

#include "../Helpers_IC.h"

#include "../include/analysis-constants.h"
#include "../include/analysis-binning.h"
#include "../include/analysis-cuts.cpp"
#include "../include/analysis-cuts.h"
#include "../include/directories.h"
#include "../include/names.h"
#include "../include/utils.cpp"
#include "../include/utils.h"
#include "../include/utils-visual.cpp"
#include "../include/utils-visual.h"

using namespace std;

void ClosureTestMagSeparation(int niter_njet = 4, int niter_npair = 4, bool DoShapeClosure = false)
{
        std::string input_file_name = namef_3duncorrecteddistributions_closure_test;

        if(gSystem->AccessPathName((output_folder + input_file_name).c_str())) {
                std::cout<<"MCReco file not found. Check file or variation given as input."<<std::endl;

                return;
        }

        std::string file_name_ct_corrections = (DoShapeClosure) ? namef_corrections_shape_closure_test : namef_corrections_closure_test;

        if(gSystem->AccessPathName((output_folder + file_name_ct_corrections).c_str())) {
                std::cout<<"Corrections file not found. Check file or variation given as input."<<std::endl;

                return;
        }
        
        // Necessary files
        TFile *file_reco   = new TFile((output_folder + input_file_name).c_str(), "READ"); 
        TFile *file_truth  = new TFile((output_folder + "bjets_3duncorrecteddistributions_mc_magdown.root").c_str(), "READ"); 
        TFile *file_unfold = new TFile((output_folder + file_name_ct_corrections).c_str(), "READ"); 

        std::string output_file_name = (DoShapeClosure) ? "bjets_shapeclosuretest_eec_magsep.root" : "bjets_closuretest_eec_magsep.root";
        TFile *file_write = new TFile((output_folder + output_file_name).c_str(), "RECREATE");

        std::cout << "############################## Unfolding 1D Jet distribution ##############################" << std::endl;

        // 1D jet correction
        TH1D *h1_jetpt_reco = (TH1D *)file_reco->Get("Jet_pT");

        std::cout<<"MCReco jet pt entries = "<<h1_jetpt_reco->Integral()<<std::endl;

        TH1D *h1_jetpt_pseudodata = (TH1D*) h1_jetpt_reco->Clone("jetpt_pseudodata");
        TH1D *h1_jetpt_truth      = (TH1D*) file_truth->Get("Jet_pT");
        TH1F *h1_purity_jetpt     = (TH1F*) file_unfold->Get("purity_jetpt");
        TH1F *h1_efficiency_jetpt = (TH1F*) file_unfold->Get("efficiency_jetpt");
        TH1F *h1_purity_HFpt      = (TH1F*) file_unfold->Get("purity_HFpt");
        TH1F *h1_efficiency_HFpt  = (TH1F*) file_unfold->Get("efficiency_HFpt");

        RooUnfoldResponse* response_jetpt = (RooUnfoldResponse*) file_unfold->Get("Roo_response_jetpt");

        TH2 *h2_response_jetpt = (TH2*) response_jetpt->Hresponse();

        h1_jetpt_pseudodata->Write("jetpt_uncorr");

        h1_jetpt_pseudodata->Multiply(h1_purity_jetpt);

        h1_jetpt_pseudodata->Write("jetpt_pur");
        
        RooUnfoldBayes unfold_jetpt(response_jetpt, h1_jetpt_pseudodata, niter_njet);
        
        h1_jetpt_pseudodata = (TH1D *)unfold_jetpt.Hreco();

        h1_jetpt_pseudodata->Write("jetpt_pur_unf");

        h1_jetpt_pseudodata->Divide(h1_efficiency_jetpt);

        h1_jetpt_pseudodata->Write("jetpt_pur_unf_eff");

        TH1D* h1_jetpt_pseudodata_ratio = (TH1D*) h1_jetpt_pseudodata->Clone("h1_jetpt_pseudodata_ratio");
        
        h1_jetpt_pseudodata_ratio->Divide(h1_jetpt_truth);

        h1_jetpt_reco->Write("h1_jetpt_reco");
        h1_jetpt_truth->Write("h1_jetpt_truth");
        h1_jetpt_pseudodata->Write("h1_jetpt_pseudodata");
        h1_jetpt_pseudodata_ratio->Write("pseudodata_to_truth_jetpt");  
        h1_purity_jetpt->Write("purity_jetpt");
        h1_efficiency_jetpt->Write("efficiency_jetpt");
        h2_response_jetpt->Write("response_jetpt");

        std::cout<<"Njets_reco       = "<<h1_jetpt_reco->Integral()<<std::endl;
        std::cout<<"Njets_truth      = "<<h1_jetpt_truth->Integral()<<std::endl;
        std::cout<<"Njets_pseudodata = "<<h1_jetpt_pseudodata->Integral()<<std::endl;
        
        std::cout << "############################## Unfolding 3D Jet distribution ##############################" << std::endl;

        // 3D jet corrections
        TH3D* h3_jet_reco = (TH3D*) file_reco->Get("h3_HFptetajetpt");

        std::cout<<"MCReco jet pt entries = "<<h3_jet_reco->Integral()<<std::endl;

        TH3D* h3_jet_pseudodata          = (TH3D*) h3_jet_reco->Clone("h3_jet_pseudodata");
        TH3D* h3_jet_truth               = (TH3D*) file_truth->Get("h3_HFptetajetpt");
        TH3F* h3_purity_HFptetajetpt     = (TH3F*) file_unfold->Get("purity_HFptetajetpt");
        TH3F* h3_efficiency_HFptetajetpt = (TH3F*) file_unfold->Get("efficiency_HFptetajetpt");

        RooUnfoldResponse *response_jet = (RooUnfoldResponse *)file_unfold->Get("Roo_response_HFptetajetpt");

        h3_jet_pseudodata->Multiply(h3_purity_HFptetajetpt);

        RooUnfoldBayes unfold_jet(response_jet, h3_jet_pseudodata, niter_njet);
        
        h3_jet_pseudodata = (TH3D *)unfold_jet.Hreco();

        h3_jet_pseudodata->Divide(h3_efficiency_HFptetajetpt);

        TH1F* h1_jet_3dcorr = new TH1F("h1_jet_3dcorr", "", ptbinsize, pt_binedges);

        h1_jet_3dcorr = (TH1F*) h3_jet_pseudodata->ProjectionZ();

        h1_jet_3dcorr->Write("h1_jet_3dcorr");

        TH1D *h1_jet_pseudodata_ratio = (TH1D *)h1_jet_3dcorr->Clone("h1_jet_pseudodata_ratio");
        
        h1_jet_pseudodata_ratio->Divide(h1_jetpt_truth);

        h1_jet_pseudodata_ratio->Write("h1_jet_3dcorr_ratio");

        std::cout << "############################## Unfolding 3D Npair distribution ##############################" << std::endl;
        
        TH3D* h3_rl_jetpt_weight_truth      = (TH3D*) file_truth->Get("h_npair_mc");
        TH3D* h3_rl_jetpt_weight            = (TH3D*) file_reco->Get("h3_rl_jetpt_weight");
        TH3D* h3_rl_jetpt_weight_pseudodata = (TH3D*) h3_rl_jetpt_weight->Clone("h3_rl_jetpt_weight_pseudodata");
        
        TH3D* h3_eff_rl_jetpt_weight    = (TH3D*) file_unfold->Get("efficiency_rl_jetpt_weight");
        TH3D* h3_purity_rl_jetpt_weight = (TH3D*) file_unfold->Get("purity_rl_jetpt_weight");
        
        RooUnfoldResponse *response_rl_jetpt_weight = (RooUnfoldResponse *)file_unfold->Get("Roo_response_npair");
        
        TH3D* h3_rl_jetpt_weight_uncorr = (TH3D*) h3_rl_jetpt_weight_pseudodata->Clone("h3_rl_jetpt_weight_uncorr");
        
        h3_rl_jetpt_weight_pseudodata->Multiply(h3_purity_rl_jetpt_weight);

        TH3D* h3_rl_jetpt_weight_pur = (TH3D*) h3_rl_jetpt_weight_pseudodata->Clone("h3_rl_jetpt_weight_pur");
        
        RooUnfoldBayes unfold_rl_jetpt_weight(response_rl_jetpt_weight, h3_rl_jetpt_weight_pseudodata, niter_npair);

        h3_rl_jetpt_weight_pseudodata = (TH3D *)unfold_rl_jetpt_weight.Hreco();

        TH3D* h3_rl_jetpt_weight_unf = (TH3D*) h3_rl_jetpt_weight_pseudodata->Clone("h3_rl_jetpt_weight_unf");
        
        h3_rl_jetpt_weight_pseudodata->Divide(h3_eff_rl_jetpt_weight);

        TH3D* h3_rl_jetpt_weight_eff = (TH3D*) h3_rl_jetpt_weight_pseudodata->Clone("h3_rl_jetpt_weight_eff");

        std::cout << "############################## Unfolding 3D Npair with HF distribution ##############################" << std::endl;
        TH3D *h3_rl_jetpt_weight_truth_whf      = (TH3D*) file_truth->Get("h_npair_whf_mc");
        TH3D *h3_rl_jetpt_weight_whf            = (TH3D*) file_reco->Get("h3_rl_jetpt_weight_whf");
        TH3D *h3_rl_jetpt_weight_pseudodata_whf = (TH3D*) h3_rl_jetpt_weight_whf->Clone("h3_rl_jetpt_weight_pseudodata_whf");
        
        TH3D *h3_eff_rl_jetpt_weight_whf    = (TH3D *)file_unfold->Get("efficiency_rl_jetpt_weight_whf");
        TH3D *h3_purity_rl_jetpt_weight_whf = (TH3D *)file_unfold->Get("purity_rl_jetpt_weight_whf");
        
        RooUnfoldResponse *response_rl_jetpt_weight_whf = (RooUnfoldResponse *)file_unfold->Get("Roo_response_npair_whf");
        
        h3_rl_jetpt_weight_pseudodata_whf->Multiply(h3_purity_rl_jetpt_weight_whf);
        
        RooUnfoldBayes unfold_rl_jetpt_weight_whf(response_rl_jetpt_weight_whf, h3_rl_jetpt_weight_pseudodata_whf, niter_npair);

        h3_rl_jetpt_weight_pseudodata_whf = (TH3D *)unfold_rl_jetpt_weight_whf.Hreco();
        
        h3_rl_jetpt_weight_pseudodata_whf->Divide(h3_eff_rl_jetpt_weight_whf);

        std::cout << "############################## Unfolding 3D Npair without HF distribution ##############################" << std::endl;
        
        TH3D *h3_rl_jetpt_weight_truth_wohf      = (TH3D*) file_truth->Get("h_npair_wohf_mc");
        TH3D *h3_rl_jetpt_weight_wohf            = (TH3D*) file_reco->Get("h3_rl_jetpt_weight_wohf");
        TH3D *h3_rl_jetpt_weight_pseudodata_wohf = (TH3D*) h3_rl_jetpt_weight_wohf->Clone("h3_rl_jetpt_weight_pseudodata_wohf");
        
        TH3D *h3_eff_rl_jetpt_weight_wohf    = (TH3D *)file_unfold->Get("efficiency_rl_jetpt_weight_wohf");
        TH3D *h3_purity_rl_jetpt_weight_wohf = (TH3D *)file_unfold->Get("purity_rl_jetpt_weight_wohf");
        
        RooUnfoldResponse *response_rl_jetpt_weight_wohf = (RooUnfoldResponse *)file_unfold->Get("Roo_response_npair_wohf");
        
        // Correct the distributions
        h3_rl_jetpt_weight_pseudodata_wohf->Multiply(h3_purity_rl_jetpt_weight_wohf);
        
        RooUnfoldBayes unfold_rl_jetpt_weight_wohf(response_rl_jetpt_weight_wohf, h3_rl_jetpt_weight_pseudodata_wohf, niter_npair);

        h3_rl_jetpt_weight_pseudodata_wohf = (TH3D *)unfold_rl_jetpt_weight_wohf.Hreco();
        
        h3_rl_jetpt_weight_pseudodata_wohf->Divide(h3_eff_rl_jetpt_weight_wohf);

        // Calculate EECs from the npair 3D distributions
        TH2D *h2_eec_pseudodata = new TH2D("h2_eec_pseudodata", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        TH2D *h2_eec_truth      = new TH2D("h2_eec_truth"     , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        TH2D *h2_eec            = new TH2D("h2_eec"           , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        
        TH2D *h2_eec_pseudodata_whf = new TH2D("h2_eec_pseudodata_whf", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        TH2D *h2_eec_truth_whf      = new TH2D("h2_eec_truth_whf"     , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        TH2D *h2_eec_whf            = new TH2D("h2_eec_whf"           , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        
        TH2D *h2_eec_pseudodata_wohf = new TH2D("h2_eec_pseudodata_wohf", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        TH2D *h2_eec_truth_wohf      = new TH2D("h2_eec_truth_wohf"     , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        TH2D *h2_eec_wohf            = new TH2D("h2_eec_wohf"           , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges);
        
        TH2D *h2_npair_jetpt_weight_pseudodata = new TH2D("h2_npair_jetpt_weight_pseudodata", "", ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH2D *h2_npair_jetpt_weight_truth      = new TH2D("h2_npair_jetpt_weight_truth"     , "", ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH2D *h2_npair_jetpt_weight            = new TH2D("h2_npair_jetpt_weight"           , "", ptbinsize, pt_binedges, nbin_weight, weight_binning);
        
        apply_unfolded_weights(h3_rl_jetpt_weight_pseudodata, h2_eec_pseudodata, 1);
        apply_unfolded_weights(h3_rl_jetpt_weight_truth     , h2_eec_truth, 1);
        apply_unfolded_weights(h3_rl_jetpt_weight           , h2_eec, 1);
        // apply_unfolded_weights(h3_rl_jetpt_weight_pseudodata_whf, h2_eec_pseudodata_whf, 1);
        // apply_unfolded_weights(h3_rl_jetpt_weight_truth_whf     , h2_eec_truth_whf, 1);
        // apply_unfolded_weights(h3_rl_jetpt_weight_whf           , h2_eec_whf, 1);
        // apply_unfolded_weights(h3_rl_jetpt_weight_pseudodata_wohf, h2_eec_pseudodata_wohf, 1);
        // apply_unfolded_weights(h3_rl_jetpt_weight_truth_wohf     , h2_eec_truth_wohf, 1);
        // apply_unfolded_weights(h3_rl_jetpt_weight_wohf           , h2_eec_wohf, 1);

        apply_unfolded_weights_whf(h3_rl_jetpt_weight_pseudodata_whf, h2_eec_pseudodata_whf, 1);
        apply_unfolded_weights_whf(h3_rl_jetpt_weight_truth_whf     , h2_eec_truth_whf, 1);
        apply_unfolded_weights_whf(h3_rl_jetpt_weight_whf           , h2_eec_whf, 1);
        apply_unfolded_weights_wohf(h3_rl_jetpt_weight_pseudodata_wohf, h2_eec_pseudodata_wohf, 1);
        apply_unfolded_weights_wohf(h3_rl_jetpt_weight_truth_wohf     , h2_eec_truth_wohf, 1);
        apply_unfolded_weights_wohf(h3_rl_jetpt_weight_wohf           , h2_eec_wohf, 1);

        // h2_eec_pseudodata = (TH2D*) h3_rl_jetpt_weight_pseudodata->Project3D("yx");
        // h2_eec_truth      = (TH2D*) h3_rl_jetpt_weight_truth->Project3D("yx");
        // h2_eec            = (TH2D*) h3_rl_jetpt_weight->Project3D("yx");

        // h2_eec_pseudodata_whf = (TH2D*) h3_rl_jetpt_weight_pseudodata_whf->Project3D("yx");
        // h2_eec_truth_whf      = (TH2D*) h3_rl_jetpt_weight_truth_whf->Project3D("yx");
        // h2_eec_whf            = (TH2D*) h3_rl_jetpt_weight_whf->Project3D("yx");

        // h2_eec_pseudodata_wohf = (TH2D*) h3_rl_jetpt_weight_pseudodata_wohf->Project3D("yx");
        // h2_eec_truth_wohf      = (TH2D*) h3_rl_jetpt_weight_truth_wohf->Project3D("yx");
        // h2_eec_wohf            = (TH2D*) h3_rl_jetpt_weight_wohf->Project3D("yx");

        file_write->cd();
        h2_npair_jetpt_weight_pseudodata = (TH2D*) h3_rl_jetpt_weight_pseudodata->Project3D("zy");
        h2_npair_jetpt_weight_truth      = (TH2D*) h3_rl_jetpt_weight_truth->Project3D("zy");
        h2_npair_jetpt_weight            = (TH2D*) h3_rl_jetpt_weight->Project3D("zy");

        // Project EECs into 1D histograms
        TH1F* hmc_eec[ptbinsize]; 
        TH1F* hmcreco_eec[ptbinsize]; 
        TH1F* h_eec_mcreco_truth_ratio[ptbinsize]; 

        TH1F* hmc_eec_whf[ptbinsize]; 
        TH1F* hmcreco_eec_whf[ptbinsize]; 
        TH1F* h_eec_mcreco_truth_ratio_whf[ptbinsize]; 

        TH1F* hmc_eec_wohf[ptbinsize]; 
        TH1F* hmcreco_eec_wohf[ptbinsize]; 
        TH1F* h_eec_mcreco_truth_ratio_wohf[ptbinsize]; 

        TH1F* hmcreco_eec_jet3dcorr[ptbinsize]; 
        TH1F* h_eec_mcreco_jet3dcorr_truth_ratio[ptbinsize]; 

        TH1F* hmc_npair_weight[ptbinsize]; 
        TH1F* hmcreco_npair_weight[ptbinsize]; 
        TH1F* h_npair_weight_mcreco_truth_ratio[ptbinsize]; 

        for (int bin = 0 ; bin < ptbinsize ; bin++) {
                if (h1_jetpt_truth->GetBinContent(bin + 1) == 0)
                        continue;

                hmc_eec[bin]                  = new TH1F(Form("hmc_eec%i",bin)    , "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                hmcreco_eec[bin]              = new TH1F(Form("hmcreco_eec%i",bin), "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                h_eec_mcreco_truth_ratio[bin] = new TH1F(Form("pseudodata_to_truth_eec%i",bin), "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                
                hmc_eec_whf[bin]                  = new TH1F(Form("hmc_eec_whf%i",bin)    , "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                hmcreco_eec_whf[bin]              = new TH1F(Form("hmcreco_eec_whf%i",bin), "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                h_eec_mcreco_truth_ratio_whf[bin] = new TH1F(Form("pseudodata_to_truth_eec_whf%i",bin), "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                
                hmc_eec_wohf[bin]                  = new TH1F(Form("hmc_eec_wohf%i",bin)    , "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                hmcreco_eec_wohf[bin]              = new TH1F(Form("hmcreco_eec_wohf%i",bin), "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                h_eec_mcreco_truth_ratio_wohf[bin] = new TH1F(Form("pseudodata_to_truth_eec_wohf%i",bin), "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                
                hmcreco_eec_jet3dcorr[bin]              = new TH1F(Form("hmcreco_jet3dcorr_eec%i",bin), "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                h_eec_mcreco_jet3dcorr_truth_ratio[bin] = new TH1F(Form("pseudodata_jet3dcorr_to_truth_eec%i",bin), "", nbin_rl_nominal_unfolding,unfolding_rl_nominal_binning);
                
                hmc_npair_weight[bin]                  = new TH1F(Form("hmc_npair_weight%i",bin)                 , "", nbin_weight, weight_binning);
                hmcreco_npair_weight[bin]              = new TH1F(Form("hmcreco_npair_weight%i",bin)             , "", nbin_weight, weight_binning);
                h_npair_weight_mcreco_truth_ratio[bin] = new TH1F(Form("h_npair_weight_mcreco_truth_ratio%i",bin), "", nbin_weight, weight_binning);
                
                set_histogram_style(hmc_eec[bin]              , corr_marker_color_jet_pt[bin], std_line_width-1, corr_marker_style_jet_pt[bin], std_marker_size+1);
                set_histogram_style(hmcreco_eec[bin]          , corr_marker_color_jet_pt[bin], std_line_width, corr_marker_style_jet_pt[bin], std_marker_size+1);
                set_histogram_style(hmcreco_eec_jet3dcorr[bin], corr_marker_color_jet_pt[bin], std_line_width, corr_marker_style_jet_pt[bin], std_marker_size+1);

                set_histogram_style(hmc_eec_whf[bin]           , corr_marker_color_jet_pt[bin], std_line_width-1, corr_marker_style_jet_pt[bin], std_marker_size+1);
                set_histogram_style(hmcreco_eec_whf[bin]       , corr_marker_color_jet_pt[bin], std_line_width, corr_marker_style_jet_pt[bin], std_marker_size+1);

                set_histogram_style(hmc_eec_wohf[bin]          , corr_marker_color_jet_pt[bin], std_line_width-1, corr_marker_style_jet_pt[bin], std_marker_size+1);
                set_histogram_style(hmcreco_eec_wohf[bin]      , corr_marker_color_jet_pt[bin], std_line_width, corr_marker_style_jet_pt[bin], std_marker_size+1);

                project_nominal_phase_space(h2_eec_truth     , hmc_eec[bin]    , bin + 1);
                project_nominal_phase_space(h2_eec_pseudodata, hmcreco_eec[bin], bin + 1);
                project_nominal_phase_space(h2_eec_pseudodata, hmcreco_eec_jet3dcorr[bin], bin + 1);

                project_nominal_phase_space(h2_eec_truth_whf     , hmc_eec_whf[bin]    , bin + 1);
                project_nominal_phase_space(h2_eec_pseudodata_whf, hmcreco_eec_whf[bin], bin + 1);

                project_nominal_phase_space(h2_eec_truth_wohf     , hmc_eec_wohf[bin]    , bin + 1);
                project_nominal_phase_space(h2_eec_pseudodata_wohf, hmcreco_eec_wohf[bin], bin + 1);

                // Note weight dimension
                for (int i = 1 ; i <= h2_npair_jetpt_weight->GetNbinsY() ; i++) {
                        hmc_npair_weight[bin]->SetBinContent(i, h2_npair_jetpt_weight_truth->GetBinContent(bin + 1, i));
                        hmcreco_npair_weight[bin]->SetBinContent(i, h2_npair_jetpt_weight_pseudodata->GetBinContent(bin + 1, i));

                        hmc_npair_weight[bin]->SetBinError(i, h2_npair_jetpt_weight_truth->GetBinError(bin + 1, i));
                        hmcreco_npair_weight[bin]->SetBinError(i, h2_npair_jetpt_weight_pseudodata->GetBinError(bin + 1, i));
                }
                // Note weight dimension

                hmc_eec[bin]->Scale(1./h1_jetpt_truth->GetBinContent(bin + 1),"width");
                hmcreco_eec[bin]->Scale(1./h1_jetpt_pseudodata->GetBinContent(bin + 1),"width");
                hmcreco_eec_jet3dcorr[bin]->Scale(1./h1_jet_3dcorr->GetBinContent(bin + 1),"width");

                hmc_eec_whf[bin]->Scale(1./h1_jetpt_truth->GetBinContent(bin + 1),"width");
                hmcreco_eec_whf[bin]->Scale(1./h1_jetpt_pseudodata->GetBinContent(bin + 1),"width");
                
                hmc_eec_wohf[bin]->Scale(1./h1_jetpt_truth->GetBinContent(bin + 1),"width");
                hmcreco_eec_wohf[bin]->Scale(1./h1_jetpt_pseudodata->GetBinContent(bin + 1),"width");
                
                hmc_npair_weight[bin]->Scale(1./h1_jetpt_truth->GetBinContent(bin + 1),"width");
                hmcreco_npair_weight[bin]->Scale(1./h1_jetpt_pseudodata->GetBinContent(bin + 1),"width");
                
                h_eec_mcreco_truth_ratio[bin]->Divide(hmcreco_eec[bin], hmc_eec[bin]);
                h_eec_mcreco_jet3dcorr_truth_ratio[bin]->Divide(hmcreco_eec_jet3dcorr[bin], hmc_eec[bin]);

                h_eec_mcreco_truth_ratio_whf[bin]->Divide(hmcreco_eec_whf[bin], hmc_eec_whf[bin]);
                h_eec_mcreco_truth_ratio_wohf[bin]->Divide(hmcreco_eec_wohf[bin], hmc_eec_wohf[bin]);

                h_npair_weight_mcreco_truth_ratio[bin]->Divide(hmcreco_npair_weight[bin], hmc_npair_weight[bin]);
                
                hmc_eec[bin]->Write();
                hmcreco_eec[bin]->Write();
                h_eec_mcreco_truth_ratio[bin]->Write();

                hmc_eec_whf[bin]->Write();
                hmcreco_eec_whf[bin]->Write();
                h_eec_mcreco_truth_ratio_whf[bin]->Write();

                hmc_eec_wohf[bin]->Write();
                hmcreco_eec_wohf[bin]->Write();
                h_eec_mcreco_truth_ratio_wohf[bin]->Write();
                
                hmcreco_eec_jet3dcorr[bin]->Write();
                h_eec_mcreco_jet3dcorr_truth_ratio[bin]->Write();

                hmc_npair_weight[bin]->Write();
                hmcreco_npair_weight[bin]->Write();
                h_npair_weight_mcreco_truth_ratio[bin]->Write();

                hmcreco_eec_whf[bin]->Add(hmcreco_eec_wohf[bin]);
                hmc_eec_whf[bin]->Add(hmc_eec_wohf[bin]);
                hmcreco_eec_whf[bin]->Divide(hmc_eec_whf[bin]);
                hmcreco_eec_whf[bin]->Write(Form("pseudodata2truth_whfwohf_%i", bin));
        }
        
        // Smearing the Observables
        TH1F* h_eec_nonclosure_syst[ptbinsize]; 

        for (int bin = 0 ; bin < ptbinsize ; bin++){
                h_eec_nonclosure_syst[bin] = (TH1F*) hmc_eec[bin]->Clone(Form("h_syst_variation%i",bin));

                h_eec_nonclosure_syst[bin]->Divide(hmc_eec[bin]);

                h_eec_nonclosure_syst[bin]->Add(h_eec_mcreco_truth_ratio[bin], -1);

                h_eec_nonclosure_syst[bin]->Write(Form("h_syst_variation%i",bin));
        }
        
        file_write->Close();
}
