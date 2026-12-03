#include <TCanvas.h>
#include <vector>
#include <iostream>
#include <TF1.h>
#include <TLatex.h>
#include <THStack.h>
#include <TChain.h>
#include <TStyle.h>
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

using namespace std;

void Make3DUncorrDistributions(bool isData = true, std::string variation = "nominal")
{
        if(gSystem->AccessPathName((output_folder + namef_corrections[variation]).c_str())) {
                std::cout<<"Correction file not found!"<<std::endl;
                std::cout<<"Check existence of corrections file or variations name."<<std::endl;

                return;
        }

        std::string input_massfits_file_name = (isData) ? namef_massfits_results_data[variation] : namef_massfits_results_mcreco[variation];
        if(gSystem->AccessPathName((output_folder_massfits + input_massfits_file_name).c_str())) {
                std::cout<<"Mass fit file not found!"<<std::endl;
                std::cout<<"Check existence of mass fits or locations."<<std::endl;

                return;
        }

        std::string input_file_name = (isData) ? namef_data_variations[variation] : namef_mcreco_variations[variation];
        if(gSystem->AccessPathName((output_folder + input_file_name).c_str())) {
                std::cout<<"Input file not found!"<<std::endl;
                std::cout<<"Check existence of input file or locations."<<std::endl;

                return;
        }
        
        // Parameter initialization
        bool DoJetID                  = false;
        bool DoJESJER                 = false;
        bool DoUnfoldPrior            = false;
        bool DoRecSelEff              = false;
        bool DoSignalSys              = false;
        bool DoTrackEff_SysCrossCheck = false; 

        int DoTrackEff = 0;
        int DoTrigEff  = 0;
        int DoPIDEff   = 0; 
        int DoMassFit  = 0;

        if (variation == "jetid")
                DoJetID = true;
        if (variation == "jesjer")
                DoJESJER = true;
        if (variation == "prior")
                DoUnfoldPrior = true;
        if (variation == "recseleff")
                DoRecSelEff = true;
        if (variation == "fitsignal")
                DoSignalSys = true;
        if (variation == "trackeff-hi")
                DoTrackEff = 1;
        if (variation == "trackeff-lo")
                DoTrackEff = 2; 
        if (variation == "trigeff-hi")
                DoTrigEff = 1;
        if (variation == "trigeff-lo")
                DoTrigEff = 2;
        if (variation == "pideff-hi")
                DoPIDEff = 1; 
        if (variation == "pideff-lo")
                DoPIDEff = 2;
        if (variation == "massfit-near")
                DoMassFit = 1;
        if (variation == "massfit-far")
                DoMassFit = 2; 
        if (variation == "massfit-lower")
                DoMassFit = 3;
        if (variation == "massfit-upper")
                DoMassFit = 4;
        if (variation == "trackeff-cc")
                DoTrackEff_SysCrossCheck = true; 

        // Open correction files to apply jet reconstruction associated weights
        TFile* f_corrections = new TFile((output_folder + namef_corrections[variation]).c_str());

        TH1D* h1_jet_eff = (TH1D*) f_corrections->Get("efficiency_jetpt");
        TH1D* h1_jet_pur = (TH1D*) f_corrections->Get("purity_jetpt");

        TH2D* h2_HF_jet_eff = (TH2D*) f_corrections->Get("efficiency_HFptjetpt");
        TH2D* h2_HF_jet_pur = (TH2D*) f_corrections->Get("purity_HFptjetpt");
        
        TH3D* h3_HF_jet_eff = (TH3D*) f_corrections->Get("efficiency_HFptetajetpt");
        TH3D* h3_HF_jet_pur = (TH3D*) f_corrections->Get("purity_HFptetajetpt");
        
        // Open mass fit results
        TFile f_massfit((output_folder_massfits + input_massfits_file_name).c_str(), "READ"); 
        
        TH1D *h1_MassMin = (TH1D *)f_massfit.Get("h1_MassMin");
        TH1D *h1_MassMax = (TH1D *)f_massfit.Get("h1_MassMax");

        TH1D *h1_Sideband1Min = (TH1D *)f_massfit.Get("h1_Sideband1Min");
        TH1D *h1_Sideband1Max = (TH1D *)f_massfit.Get("h1_Sideband1Max");
        TH1D *h1_Sideband2Min = (TH1D *)f_massfit.Get("h1_Sideband2Min");
        TH1D *h1_Sideband2Max = (TH1D *)f_massfit.Get("h1_Sideband2Max");
        
        TH1D *h1_BkgScale = (TH1D *)f_massfit.Get("h1_BkgScale");
        TH1D *h1_BkgScale_forSysNear = (TH1D *)f_massfit.Get("h1_BkgScale_forSysNear");
        TH1D *h1_BkgScale_forSysFar  = (TH1D *)f_massfit.Get("h1_BkgScale_forSysFar");
        TH1D *h1_BkgScale_forSysLower = (TH1D *)f_massfit.Get("h1_BkgScale_forSysLower");
        TH1D *h1_BkgScale_forSysUpper = (TH1D *)f_massfit.Get("h1_BkgScale_forSysUpper");

        //  Triggers
        TString extension_trig_MC = "PhotonHadronElectronTIS_jpsieff_reco_ev_-1_b_PID_91599.root";
        TString extension_trig_Data = "PhotonHadronElectronTIS_jpsieff_data_ev_-1_b_PID_91599.root";

        TFile file_trigeffMC("./efficiencies/TrigEff/" + extension_trig_MC, "READ");
        TFile file_trigeffData("./efficiencies/TrigEff/" + extension_trig_Data, "READ");

        TH2D* h2_trigeff_Data  = (TH2D *)file_trigeffData.Get("efficiency_Jpsiptrap");
        TH2D* h2_trigeff_MC    = (TH2D *)file_trigeffMC.Get("efficiency_Jpsiptrap");
        TH2D* h2_trigeff_ratio = (TH2D *)h2_trigeff_Data->Clone("h2_trigeff_ratio");

        h2_trigeff_ratio->Divide(h2_trigeff_MC);

        TH2D *h2_trig_ratio = (TH2D *)file_trigeffMC.Get("h2_eff_ratio");

        TFile* f_input = new TFile((output_folder + input_file_name).c_str());
        
        TTree* BTree = (TTree*) f_input->Get("BTree");

        double NumEvts = BTree->GetEntries();\

        // Determine name of file depending on type
        std::string output_file_name = (isData) ? namef_3duncorrecteddistributions_data[variation] : namef_3duncorrecteddistributions_mcreco[variation];
        
        TFile f((output_folder + output_file_name).c_str(), "RECREATE");

        TH3D *h3_rl_jetpt_weight       = new TH3D("h3_rl_jetpt_weight"      , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_eqch  = new TH3D("h3_rl_jetpt_weight_eqch" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_neqch = new TH3D("h3_rl_jetpt_weight_neqch", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_whf   = new TH3D("h3_rl_jetpt_weight_whf"  , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_whf, weight_binning_whf);
        TH3D *h3_rl_jetpt_weight_wohf  = new TH3D("h3_rl_jetpt_weight_wohf" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_wohf, weight_binning_wohf);

        TH3D *h3_rl_jetpt_weight_nobgsub       = new TH3D("h3_rl_jetpt_weight_nobgsub"      , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_nobgsub_eqch  = new TH3D("h3_rl_jetpt_weight_nobgsub_eqch" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_nobgsub_neqch = new TH3D("h3_rl_jetpt_weight_nobgsub_neqch", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_nobgsub_whf   = new TH3D("h3_rl_jetpt_weight_nobgsub_whf"  , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_whf, weight_binning_whf);
        TH3D *h3_rl_jetpt_weight_nobgsub_wohf  = new TH3D("h3_rl_jetpt_weight_nobgsub_wohf" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_wohf, weight_binning_wohf);

        TH3D *h3_rl_jetpt_weight_uncorrected       = new TH3D("h3_rl_jetpt_weight_uncorrected"      , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_uncorrected_eqch  = new TH3D("h3_rl_jetpt_weight_uncorrected_eqch" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_uncorrected_neqch = new TH3D("h3_rl_jetpt_weight_uncorrected_neqch", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_uncorrected_whf   = new TH3D("h3_rl_jetpt_weight_uncorrected_whf"  , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_whf, weight_binning_whf);
        TH3D *h3_rl_jetpt_weight_uncorrected_wohf  = new TH3D("h3_rl_jetpt_weight_uncorrected_wohf" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_wohf, weight_binning_wohf);

        TH3D *h3_rl_jetpt_weight_uncorrected_nomasscond       = new TH3D("h3_rl_jetpt_weight_uncorrected_nomasscond"      , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_uncorrected_nomasscond_eqch  = new TH3D("h3_rl_jetpt_weight_uncorrected_nomasscond_eqch" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_uncorrected_nomasscond_neqch = new TH3D("h3_rl_jetpt_weight_uncorrected_nomasscond_neqch", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_uncorrected_nomasscond_whf   = new TH3D("h3_rl_jetpt_weight_uncorrected_nomasscond_whf"  , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_whf, weight_binning_whf);
        TH3D *h3_rl_jetpt_weight_uncorrected_nomasscond_wohf  = new TH3D("h3_rl_jetpt_weight_uncorrected_nomasscond_wohf" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_wohf, weight_binning_wohf);
        
        TH1D *h1_z_ptHFcut_g5 = new TH1D("z_ptHFcut_g5", ";z;", zbinsize, z_binedges);
        TH1D *h1_z_ptHFcut_l5 = new TH1D("z_ptHFcut_l5", ";z;", zbinsize, z_binedges); 
        
        TH3D *h3_HFptetajetpt = new TH3D("h3_HFptetajetpt", "", ptHFbinsize, ptHF_binedges, HFetabinsize, HFeta_binedges, ptbinsize, pt_binedges);

        TH3D *h3_HFptetajetpt_uncorrected = new TH3D("h3_HFptetajetpt_uncorrected", "", ptHFbinsize, ptHF_binedges, HFetabinsize, HFeta_binedges, ptbinsize, pt_binedges);

        TH3D *h3_rl_jetpt_HFpt = new TH3D("h3_rl_jetpt_HFpt", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, ptHFbinsize, ptHF_binedges);

        TH3D *h_rl_jetptHFpt_weight = new TH3D("h_rl_jetptHFpt_weight", "",nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, nbin_jetpt_HFpt_1dim, jetpt_HFpt_1dim, nbin_weight, weight_binning);
        
        /// ------------------------------------------ COMBINATORIAL --------------------------------------------- ///
        TH1D *h1_jet_pt_comb = new TH1D("Jet_pT_comb", "", ptbinsize, pt_binedges);
        
        TH3D *h3_HFptetajetpt_comb = new TH3D("h3_HFptetajetpt_comb", "", ptHFbinsize, ptHF_binedges, HFetabinsize, HFeta_binedges, ptbinsize, pt_binedges);

        TH3D *h3_rl_jetpt_weight_comb       = new TH3D("h3_rl_jetpt_weight_comb"      , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_comb_eqch  = new TH3D("h3_rl_jetpt_weight_comb_eqch" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_comb_neqch = new TH3D("h3_rl_jetpt_weight_comb_neqch", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_comb_whf   = new TH3D("h3_rl_jetpt_weight_comb_whf"  , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_whf, weight_binning_whf);
        TH3D *h3_rl_jetpt_weight_comb_wohf  = new TH3D("h3_rl_jetpt_weight_comb_wohf" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_wohf, weight_binning_wohf);

        TH3D *h3_rl_jetpt_weight_comb_nobkgweight       = new TH3D("h3_rl_jetpt_weight_comb_nobkgweight"      , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_comb_nobkgweight_eqch  = new TH3D("h3_rl_jetpt_weight_comb_nobkgweight_eqch" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_comb_nobkgweight_neqch = new TH3D("h3_rl_jetpt_weight_comb_nobkgweight_neqch", "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight, weight_binning);
        TH3D *h3_rl_jetpt_weight_comb_nobkgweight_whf   = new TH3D("h3_rl_jetpt_weight_comb_nobkgweight_whf"  , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_whf, weight_binning_whf);
        TH3D *h3_rl_jetpt_weight_comb_nobkgweight_wohf  = new TH3D("h3_rl_jetpt_weight_comb_nobkgweight_wohf" , "", nbin_rl_nominal_unfolding, unfolding_rl_nominal_binning, ptbinsize, pt_binedges, nbin_weight_wohf, weight_binning_wohf);

        /// ------------------------------------------ END COMBINATORIAL --------------------------------------------- ///

        /// ------------------------------------------ QA --------------------------------------------- ///
        TH2D *h2_jetpteta = new TH2D("h2_jetpteta", "", ptbinsize, pt_binedges, etabinsize, eta_binedges);
        TH2D *h2_jetpt_HFpt = new TH2D("jetpt_HFpt", "", 50, 0, 100, 50, 0, 100);

        TH1D *h1_jet_pt = new TH1D("Jet_pT", "", ptbinsize, pt_binedges);
        TH1D *h1_jet_pt_uncorrected = new TH1D("Jet_pT_uncorrected", "", ptbinsize, pt_binedges);
        TH1D *h1_jet_eta = new TH1D("Jet_eta", "", 12, etaMin, etaMax);
        TH1D *h1_jet_rap = new TH1D("Jet_rap", "", 12, etaMin, etaMax);
        TH1D *h1_jet_phi = new TH1D("Jet_phi", "", 20, -3.14, 3.14);

        TH1D *h1_Jpsi_rap = new TH1D("Jpsi_rap", "", 12, etaMin - jetradius, etaMax + jetradius);
        TH1D *h1_Jpsi_pt = new TH1D("Jpsi_pT", "", 50, 0, 100);
        TH1D *h1_Jpsi_phi = new TH1D("Jpsi_phi", "", 20, -3.14, 3.14);
        TH1D *h1_Jpsi_mass = new TH1D("Jpsi_mass", "", 30, 3.1 - 0.2, 3.1 + 0.2);
        TH1D *h1_Jpsi_ipchi2 = new TH1D("Jpsi_ipchi2", "", 80, -3, 5);

        TH1D *h1_HF_rap = new TH1D("HF_rap", "", 12, etaMin - jetradius, etaMax + jetradius);
        TH1D *h1_HF_pt = new TH1D("HF_pT", "", 50, 0, 100);
        TH1D *h1_HF_phi = new TH1D("HF_phi", "", 20, -3.14, 3.14);
        TH1D *h1_HF_mass = new TH1D("HF_mass", "", 80, 5.15, 5.55);
        TH1D *h1_HF_mass_dtfcut = new TH1D("HF_mass_dtfcut", "", 80, 5.15, 5.55);
        TH1D *h1_HF_mass_sweight = new TH1D("HF_mass_sweight", "", 80, 5.15, 5.55);
        vector<TH1D *> h1_mass_HFpt, h1_mass_HFpt_sweight;

        for (int i = 0; i < ptHFbinsize; i++) {
                TH1D *h1_temp = new TH1D(Form("HF_mass%d", i), "", 80, 5.15, 5.55);
                TH1D *h1_temp_sweight = new TH1D(Form("HF_sweight_mass%d", i), "", 80, 5.15, 5.55);

                h1_mass_HFpt.push_back(h1_temp);
                h1_mass_HFpt_sweight.push_back(h1_temp_sweight);
        }

        TH2D *h2_mB_mJpsi = new TH2D("mB_mJpsi", ";m_{#mu #mu K}; m_{#mu #mu}", 40, 5.15, 5.55, 40, 2.997, 3.197);

        TH1D *h1_nSPDHits = new TH1D("nSPDHits", ";N_{SPD};", 100, 0., 1000.);
                        
        vector<float> *dtr_pt(0), *dtr_rap(0), *dtr_id(0), *dtr_3charge(0);
        vector<float> *sv_ipchi2(0), *sv_keys(0), *sv_pids(0);

        float jet_pt, jet_eta, tr_jet_pt, tr_jet_eta;
        float jet_rap, tr_jet_rap;
        float jet_px, jet_py, jet_pz, jet_e, jet_charge;
        float HF_px, HF_py, HF_pz, HF_e, HF_pt;
        float Z_px, Z_py, Z_pz, Z_e;
        float mup_px, mup_py, mup_pz, mup_e;
        float mum_px, mum_py, mum_pz, mum_e;
        float K_px, K_py, K_pz, K_e;
        float mup_CHI2NDOF, mup_GHOSTPROB, mup_IPCHI2;
        float mum_CHI2NDOF, mum_GHOSTPROB, mum_IPCHI2;
        float K_CHI2NDOF, K_GHOSTPROB, K_IPCHI2;
        float Jpsi_CHI2NDOF, Jpsi_CHI2, Jpsi_FDCHI2, Jpsi_IPCHI2, Jpsi_BPVDLS;
        float Bu_CHI2NDOF, Bu_CHI2, Bu_IPCHI2;
        float K_PIDK;
        int nTracks;

        float tr_jet_px, tr_jet_py, tr_jet_pz, tr_jet_e;
        float tr_mup_px, tr_mup_py, tr_mup_pz, tr_mup_e;
        float tr_mum_px, tr_mum_py, tr_mum_pz, tr_mum_e;
        float tr_K_px, tr_K_py, tr_K_pz, tr_K_e;
        
        double z, jt, r;
        double tr_z, tr_jt, tr_r;
        double zg, jtg, rg;

        bool isTrueBjet, Hasbbbar, TOS;
        float bmass_dtf;
        int nSV, NumBHads_tr;
        float jpsi_ipchi2;
        int eventNumber;
        float sv_mass, sv_chi2, sv_ntrks, sv_cosine;
        int SVTag;
        float chi2ndf_dtf, tau_dtf;
        int nSPDHits;
        
        float pideff_K(1.0), pideff_mup(1.0), pideff_mum(1.0);
        float pideff_K_err(1.0), pideff_mup_err(1.0), pideff_mum_err(1.0);
        float trkeff_ratio_K(1.0), trkeff_ratio_mup(1.0), trkeff_ratio_mum(1.0);
        float trkeff_ratio_K_errhi(1.0), trkeff_ratio_mup_errhi(1.0), trkeff_ratio_mum_errhi(1.0);
        float trkeff_ratio_K_errlo(1.0), trkeff_ratio_mup_errlo(1.0), trkeff_ratio_mum_errlo(1.0);
        float trigeff_Data(1.0), trigeff_MC(1.0), trigeff_ratio(1.0);
        
        vector<float> *pair_rl = 0, *pair_weight = 0, *pair_chargeprod = 0, *pair_has_hf = 0;

        double WTA_dist;
        
        BTree->SetBranchAddress("eventNumber", &eventNumber);

        BTree->SetBranchAddress("WTA_reco_dist", &WTA_dist);
        
        BTree->SetBranchAddress("pair_rl"        , &pair_rl);
        BTree->SetBranchAddress("pair_weight"    , &pair_weight);
        BTree->SetBranchAddress("pair_chargeprod", &pair_chargeprod);
        BTree->SetBranchAddress("pair_has_hf"    , &pair_has_hf);

        BTree->SetBranchAddress("dtr_pt", &dtr_pt);
        BTree->SetBranchAddress("dtr_rap", &dtr_rap);
        BTree->SetBranchAddress("dtr_id", &dtr_id);
        BTree->SetBranchAddress("dtr_3charge", &dtr_3charge);

        BTree->SetBranchAddress("jet_pt", &jet_pt);
        BTree->SetBranchAddress("jet_eta", &jet_eta);
        BTree->SetBranchAddress("jet_rap", &jet_rap);

        BTree->SetBranchAddress("jet_px", &jet_px);
        BTree->SetBranchAddress("jet_py", &jet_py);
        BTree->SetBranchAddress("jet_pz", &jet_pz);
        BTree->SetBranchAddress("jet_e", &jet_e);

        BTree->SetBranchAddress("HF_px", &HF_px);
        BTree->SetBranchAddress("HF_py", &HF_py);
        BTree->SetBranchAddress("HF_pz", &HF_pz);
        BTree->SetBranchAddress("HF_e", &HF_e);
        BTree->SetBranchAddress("HF_pt", &HF_pt);

        BTree->SetBranchAddress("Bu_IPCHI2", &Bu_IPCHI2);
        BTree->SetBranchAddress("Bu_CHI2", &Bu_CHI2);
        BTree->SetBranchAddress("Bu_CHI2NDOF", &Bu_CHI2NDOF);
        
        BTree->SetBranchAddress("mum_px", &mum_px);
        BTree->SetBranchAddress("mum_py", &mum_py);
        BTree->SetBranchAddress("mum_pz", &mum_pz);
        BTree->SetBranchAddress("mum_e", &mum_e);
        BTree->SetBranchAddress("mum_IPCHI2", &mum_IPCHI2);
        BTree->SetBranchAddress("mum_CHI2NDOF", &mum_CHI2NDOF);
        BTree->SetBranchAddress("mum_GHOSTPROB", &mum_GHOSTPROB);
        
        BTree->SetBranchAddress("mup_px", &mup_px);
        BTree->SetBranchAddress("mup_py", &mup_py);
        BTree->SetBranchAddress("mup_pz", &mup_pz);
        BTree->SetBranchAddress("mup_e", &mup_e);
        BTree->SetBranchAddress("mup_IPCHI2", &mup_IPCHI2);
        BTree->SetBranchAddress("mup_CHI2NDOF", &mup_CHI2NDOF);
        BTree->SetBranchAddress("mup_GHOSTPROB", &mup_GHOSTPROB);

        BTree->SetBranchAddress("K_px", &K_px);
        BTree->SetBranchAddress("K_py", &K_py);
        BTree->SetBranchAddress("K_pz", &K_pz);
        BTree->SetBranchAddress("K_e", &K_e);
        BTree->SetBranchAddress("K_IPCHI2", &K_IPCHI2);
        BTree->SetBranchAddress("K_CHI2NDOF", &K_CHI2NDOF);
        BTree->SetBranchAddress("K_GHOSTPROB", &K_GHOSTPROB);
        
        BTree->SetBranchAddress("nTracks", &nTracks);
        
        BTree->SetBranchAddress("Jpsi_FDCHI2", &Jpsi_FDCHI2);
        BTree->SetBranchAddress("Jpsi_CHI2", &Jpsi_CHI2);
        BTree->SetBranchAddress("Jpsi_CHI2NDOF", &Jpsi_CHI2NDOF);
        BTree->SetBranchAddress("Jpsi_BPVDLS", &Jpsi_BPVDLS);  
        
        BTree->SetBranchAddress("jpsi_ipchi2", &jpsi_ipchi2);


        BTree->SetBranchAddress("tr_jet_pt", &tr_jet_pt);
        BTree->SetBranchAddress("tr_jet_eta", &tr_jet_eta);
        BTree->SetBranchAddress("tr_jet_rap", &tr_jet_rap);

        BTree->SetBranchAddress("tr_jet_px", &tr_jet_px);
        BTree->SetBranchAddress("tr_jet_py", &tr_jet_py);
        BTree->SetBranchAddress("tr_jet_pz", &tr_jet_pz);
        BTree->SetBranchAddress("tr_jet_e", &tr_jet_e);

        BTree->SetBranchAddress("tr_mum_px", &tr_mum_px);
        BTree->SetBranchAddress("tr_mum_py", &tr_mum_py);
        BTree->SetBranchAddress("tr_mum_pz", &tr_mum_pz);
        BTree->SetBranchAddress("tr_mum_e", &tr_mum_e);

        BTree->SetBranchAddress("tr_mup_px", &tr_mup_px);
        BTree->SetBranchAddress("tr_mup_py", &tr_mup_py);
        BTree->SetBranchAddress("tr_mup_pz", &tr_mup_pz);
        BTree->SetBranchAddress("tr_mup_e", &tr_mup_e);

        BTree->SetBranchAddress("tr_K_px", &tr_K_px);
        BTree->SetBranchAddress("tr_K_py", &tr_K_py);
        BTree->SetBranchAddress("tr_K_pz", &tr_K_pz);
        BTree->SetBranchAddress("tr_K_e", &tr_K_e);

        BTree->SetBranchAddress("isTrueBjet", &isTrueBjet);

        BTree->SetBranchAddress("nSV", &nSV);
        BTree->SetBranchAddress("sv_mass", &sv_mass);
        BTree->SetBranchAddress("sv_chi2", &sv_chi2);
        BTree->SetBranchAddress("sv_cosine", &sv_cosine);
        BTree->SetBranchAddress("sv_ntrks", &sv_ntrks);
        BTree->SetBranchAddress("sv_ipchi2", &sv_ipchi2);
        BTree->SetBranchAddress("sv_keys", &sv_keys);
        BTree->SetBranchAddress("sv_pids", &sv_pids);    
        BTree->SetBranchAddress("SVTag", &SVTag);
        
        BTree->SetBranchAddress("bmass_dtf", &bmass_dtf);
        BTree->SetBranchAddress("chi2ndf_dtf", &chi2ndf_dtf);
        BTree->SetBranchAddress("tau_dtf", &tau_dtf);
        BTree->SetBranchAddress("NumBHads_tr", &NumBHads_tr);
        BTree->SetBranchAddress("Hasbbbar", &Hasbbbar);
        BTree->SetBranchAddress("K_PIDK", &K_PIDK);
        BTree->SetBranchAddress("pideff_K", &pideff_K);
        BTree->SetBranchAddress("pideff_mum", &pideff_mum);
        BTree->SetBranchAddress("pideff_mup", &pideff_mup);
        BTree->SetBranchAddress("pideff_K_err", &pideff_K_err);
        BTree->SetBranchAddress("pideff_mum_err", &pideff_mum_err);
        BTree->SetBranchAddress("pideff_mup_err", &pideff_mup_err);

        BTree->SetBranchAddress("trkeff_ratio_K", &trkeff_ratio_K);
        BTree->SetBranchAddress("trkeff_ratio_mup", &trkeff_ratio_mup);
        BTree->SetBranchAddress("trkeff_ratio_mum", &trkeff_ratio_mum);

        BTree->SetBranchAddress("trkeff_ratio_K_errhi", &trkeff_ratio_K_errhi);
        BTree->SetBranchAddress("trkeff_ratio_mup_errhi", &trkeff_ratio_mup_errhi);
        BTree->SetBranchAddress("trkeff_ratio_mum_errhi", &trkeff_ratio_mum_errhi);
        BTree->SetBranchAddress("trkeff_ratio_K_errlo", &trkeff_ratio_K_errlo);
        BTree->SetBranchAddress("trkeff_ratio_mup_errlo", &trkeff_ratio_mup_errlo);
        BTree->SetBranchAddress("trkeff_ratio_mum_errlo", &trkeff_ratio_mum_errlo);

        BTree->SetBranchAddress("trigeff_Data", &trigeff_Data);
        BTree->SetBranchAddress("trigeff_MC", &trigeff_MC);
        //BTree->SetBranchAddress("trigeff_ratio", &trigeff_ratio);
        BTree->SetBranchAddress("TOS", &TOS);
        BTree->SetBranchAddress("nSPDHits", &nSPDHits);
        
        int eventNum;

        cout << "Requested # of events : " << NumEvts << endl;

        int nan_counter = 0;
        
        TLorentzVector HFmeson, HFjet, mum, mup, Kmeson, Jpsi;
        TLorentzVector tr_HFmeson, tr_HFjet, tr_mum, tr_mup, tr_Kmeson, tr_Jpsi;
        
        // Event loop
        for (int ev = 0; ev < NumEvts; ev++) {
                BTree->GetEntry(ev);
                
                if (ev%10000 == 0) {
                        double percentage = 100.*ev/NumEvts;
                        std::cout<<"\r"<<percentage<<"\% jets processed."<< std::flush;
                }
                
                HFjet.SetPxPyPzE(jet_px, jet_py, jet_pz, jet_e);
                mup.SetPxPyPzE(mup_px, mup_py, mup_pz, mup_e);
                mum.SetPxPyPzE(mum_px, mum_py, mum_pz, mum_e);
                Kmeson.SetPxPyPzE(K_px, K_py, K_pz, K_e);

                bool pt_cond  = (jet_pt > pTLow);
                bool rap_cond = (jet_rap > etaMin && jet_rap < etaMax);

                if (!TOS)
                        continue;

                if (!pt_cond || !rap_cond)
                        continue;

                if (WTA_dist > WTA_dist_max)
                        continue;

                bool StrippingCuts = false; // EFMC: what?

                if (StrippingCuts) {
                        if (mup_CHI2NDOF > 4 || mum_CHI2NDOF > 4 || K_CHI2NDOF > 4)
                                continue;
                        if (mup_GHOSTPROB > 0.4 || mum_GHOSTPROB > 0.4 || K_GHOSTPROB > 0.4)
                                continue;
                        if (mup_IPCHI2 < 25 || mum_IPCHI2 < 25 || K_IPCHI2 < 25)
                                continue;
                }

                tr_HFjet.SetPxPyPzE(tr_jet_px, tr_jet_py, tr_jet_pz, tr_jet_e);
                tr_mup.SetPxPyPzE(tr_mup_px, tr_mup_py, tr_mup_pz, tr_mup_e);
                tr_mum.SetPxPyPzE(tr_mum_px, tr_mum_py, tr_mum_pz, tr_mum_e);
                tr_Kmeson.SetPxPyPzE(tr_K_px, tr_K_py, tr_K_pz, tr_K_e);
                tr_HFmeson = tr_mup + tr_mum + tr_Kmeson;
                tr_Jpsi = tr_mup + tr_mum;
                // HFmeson = mup + mum + Kmeson;
                HFmeson.SetPxPyPzE(HF_px, HF_py, HF_pz, HF_e);
                Jpsi = mup + mum;
                float HF_eta = HFmeson.Eta();

                double event_whf_weight  = 1.0;
                double event_wohf_weight = 1.0;
                double jet_weight        = 1.0;

                float reweight = 1.0;
                float bkg_weight = h1_BkgScale != NULL ? h1_BkgScale->GetBinContent(h1_BkgScale->FindBin(HFmeson.Pt())) : 1.0;
                float MassHigh = h1_MassMax != NULL ? h1_MassMax->GetBinContent(h1_MassMax->FindBin(HFmeson.Pt())) : 5.31;
                float MassLow = h1_MassMin != NULL ? h1_MassMin->GetBinContent(h1_MassMin->FindBin(HFmeson.Pt())) : 5.24;

                float Sideband1Min = h1_Sideband1Min != NULL ? h1_Sideband1Min->GetBinContent(h1_Sideband1Min->FindBin(HFmeson.Pt())) : 5.24;
                float Sideband1Max = h1_Sideband1Max != NULL ? h1_Sideband1Max->GetBinContent(h1_Sideband1Max->FindBin(HFmeson.Pt())) : 5.31;
                float Sideband2Min = h1_Sideband2Min != NULL ? h1_Sideband2Min->GetBinContent(h1_Sideband2Min->FindBin(HFmeson.Pt())) : 5.24;
                float Sideband2Max = h1_Sideband2Max != NULL ? h1_Sideband2Max->GetBinContent(h1_Sideband2Max->FindBin(HFmeson.Pt())) : 5.31;
                
                //  Set Trigger Correction Weight
                if (isData && h2_trigeff_ratio != NULL)
                {
                        double rap = (Jpsi.Rapidity() > 2.00) ? Jpsi.Rapidity() : 2.1;
                        double pt = (Jpsi.Pt() > 2.00) ? Jpsi.Pt() : 2.1;
                        
                        trigeff_ratio = h2_trigeff_ratio->GetBinContent(h2_trigeff_ratio->GetXaxis()->FindBin(pt), h2_trigeff_ratio->GetYaxis()->FindBin(rap));
                        
                        if (std::isnan(trigeff_ratio) || std::isinf(trigeff_ratio) || trigeff_ratio == 0) 
                                trigeff_ratio = trigeff_Data = trigeff_MC = 1.0;
                } else {
                        if (isData)
                                std::cout << "h2_trigeff_ratio is NULL! Setting ratio to 1.0, need to investigate" << std::endl;
                        
                        trigeff_ratio = 1.0;
                }
                
                if (DoMassFit == 1) {
                        TH1D *h1_Sideband1Min_forSysNear = (TH1D *)f_massfit.Get("h1_Sideband1Min_forSysNear");
                        TH1D *h1_Sideband1Max_forSysNear = (TH1D *)f_massfit.Get("h1_Sideband1Max_forSysNear");
                        TH1D *h1_Sideband2Min_forSysNear = (TH1D *)f_massfit.Get("h1_Sideband2Min_forSysNear");
                        TH1D *h1_Sideband2Max_forSysNear = (TH1D *)f_massfit.Get("h1_Sideband2Max_forSysNear");

                        Sideband1Min = h1_Sideband1Min_forSysNear != NULL ? h1_Sideband1Min_forSysNear->GetBinContent(h1_Sideband1Min_forSysNear->FindBin(HFmeson.Pt())) : 5.24;
                        Sideband1Max = h1_Sideband1Max_forSysNear != NULL ? h1_Sideband1Max_forSysNear->GetBinContent(h1_Sideband1Max_forSysNear->FindBin(HFmeson.Pt())) : 5.31;
                        Sideband2Min = h1_Sideband2Min_forSysNear != NULL ? h1_Sideband2Min_forSysNear->GetBinContent(h1_Sideband2Min_forSysNear->FindBin(HFmeson.Pt())) : 5.24;
                        Sideband2Max = h1_Sideband2Max_forSysNear != NULL ? h1_Sideband2Max_forSysNear->GetBinContent(h1_Sideband2Max_forSysNear->FindBin(HFmeson.Pt())) : 5.31;
                        
                        bkg_weight = h1_BkgScale_forSysNear != NULL ? h1_BkgScale_forSysNear->GetBinContent(h1_BkgScale_forSysNear->FindBin(HFmeson.Pt())) : 1.0;
                }

                if (DoMassFit == 2) {
                        TH1D *h1_Sideband1Min_forSysFar = (TH1D *)f_massfit.Get("h1_Sideband1Min_forSysFar");
                        TH1D *h1_Sideband1Max_forSysFar = (TH1D *)f_massfit.Get("h1_Sideband1Max_forSysFar");
                        TH1D *h1_Sideband2Min_forSysFar = (TH1D *)f_massfit.Get("h1_Sideband2Min_forSysFar");
                        TH1D *h1_Sideband2Max_forSysFar = (TH1D *)f_massfit.Get("h1_Sideband2Max_forSysFar");
                        
                        Sideband1Min = h1_Sideband1Min_forSysFar != NULL ? h1_Sideband1Min_forSysFar->GetBinContent(h1_Sideband1Min_forSysFar->FindBin(HFmeson.Pt())) : 5.24;
                        Sideband1Max = h1_Sideband1Max_forSysFar != NULL ? h1_Sideband1Max_forSysFar->GetBinContent(h1_Sideband1Max_forSysFar->FindBin(HFmeson.Pt())) : 5.31;
                        Sideband2Min = h1_Sideband2Min_forSysFar != NULL ? h1_Sideband2Min_forSysFar->GetBinContent(h1_Sideband2Min_forSysFar->FindBin(HFmeson.Pt())) : 5.24;
                        Sideband2Max = h1_Sideband2Max_forSysFar != NULL ? h1_Sideband2Max_forSysFar->GetBinContent(h1_Sideband2Max_forSysFar->FindBin(HFmeson.Pt())) : 5.31;
                        
                        bkg_weight = h1_BkgScale_forSysFar != NULL ? h1_BkgScale_forSysFar->GetBinContent(h1_BkgScale_forSysFar->FindBin(HFmeson.Pt())) : 1.0;
                }

                if (DoMassFit == 3) {
                        bkg_weight = h1_BkgScale_forSysLower != NULL ? h1_BkgScale_forSysLower->GetBinContent(h1_BkgScale_forSysLower->FindBin(HFmeson.Pt())) : 1.0;
                }    

                if (DoMassFit == 4) {
                        bkg_weight = h1_BkgScale_forSysUpper != NULL ? h1_BkgScale_forSysUpper->GetBinContent(h1_BkgScale_forSysUpper->FindBin(HFmeson.Pt())) : 1.0;
                }    

                bool PID_cond  = (K_PIDK > 0);
                bool mass_cond = (bmass_dtf > MassLow && bmass_dtf < MassHigh);
                bool bkg_cond  = (bmass_dtf > Sideband1Min && bmass_dtf < Sideband1Max) || (bmass_dtf > Sideband2Min && bmass_dtf < Sideband2Max);
                
                if (DoMassFit == 3) {
                        bkg_cond = (bmass_dtf > Sideband1Min && bmass_dtf < Sideband1Max);
                } else if (DoMassFit == 4) {
                        bkg_cond = (bmass_dtf > Sideband2Min && bmass_dtf < Sideband2Max);
                }
                
                bool gluon_cond  = mass_cond && Hasbbbar;
                bool SV_cond     = (nSV > 0) && mass_cond && sv_mass > 0.4;
                bool signal_cond = mass_cond;

                if (PID_cut && isData) {
                        signal_cond = signal_cond && PID_cond;
                        bkg_cond = bkg_cond && PID_cond;
                        SV_cond = SV_cond && PID_cond;
                }

                if (DoTrackEff == 1) {
                        trkeff_ratio_K = trkeff_ratio_K + trkeff_ratio_K_errhi;
                        trkeff_ratio_mum = trkeff_ratio_mum + trkeff_ratio_mum_errhi;
                        trkeff_ratio_mup = trkeff_ratio_mup + trkeff_ratio_mup_errhi;
                        
                        // Standard Run 2 track eff systematic uncertainty is 0.8%
                        if (DoTrackEff_SysCrossCheck) {
                                trkeff_ratio_K = (1 + sqrt(0.0127*0.0127 + 0.008*0.008)) * trkeff_ratio_K; // Material Budget of 1.27% on Kaons
                                trkeff_ratio_mum = (1 + 0.008) * trkeff_ratio_mum; 
                                trkeff_ratio_mup = (1 + 0.008) * trkeff_ratio_mup; 
                        } else {
                                trkeff_ratio_K = (1 + 0.0127) * trkeff_ratio_K; // Material Budget of 1.27% on Kaons
                        }
                } else if (DoTrackEff == 2) {
                        trkeff_ratio_K = trkeff_ratio_K - trkeff_ratio_K_errlo;
                        trkeff_ratio_mum = trkeff_ratio_mum - trkeff_ratio_mum_errlo;
                        trkeff_ratio_mup = trkeff_ratio_mup - trkeff_ratio_mup_errlo;

                        // Standard Run 2 track eff systematic uncertainty is 0.8%
                        if (DoTrackEff_SysCrossCheck) {
                                trkeff_ratio_K = (1 - sqrt(0.0127*0.0127 + 0.008*0.008)) * trkeff_ratio_K; // Material Budget of 1.27% on Kaons
                                trkeff_ratio_mum = (1 - 0.008) * trkeff_ratio_mum; 
                                trkeff_ratio_mup = (1 - 0.008) * trkeff_ratio_mup; 
                        } else {
                                trkeff_ratio_K = (1 - 0.0127) * trkeff_ratio_K; // Material Budget of 1.27% on Kaons
                        }

                        if (trkeff_ratio_K_errlo > 0.1 || trkeff_ratio_mup_errlo > 0.1 || trkeff_ratio_mum_errlo > 0.1) {
                                // cout << trkeff_ratio_K << endl;
                                // cout << trkeff_ratio_mum_errlo << ", " << trkeff_ratio_mup_errlo << ", " << trkeff_ratio_K_errlo << endl;
                                // cout << mup.Pt() << ", " << mup.Eta() << endl;
                                // cout << mum.Pt() << ", " << mum.Eta() << endl;
                                // cout << Kmeson.P() << ", " << Kmeson.Eta() << endl;
                        }
                }

                if (DoPIDEff == 1) {
                        pideff_K = pideff_K + pideff_K_err;
                        pideff_mum = pideff_mum + pideff_mum_err;
                        pideff_mup = pideff_mup + pideff_mup_err;
                } else if (DoPIDEff == 2) {
                        pideff_K = pideff_K - pideff_K_err;
                        pideff_mum = pideff_mum - pideff_mum_err;
                        pideff_mup = pideff_mup - pideff_mup_err;
                }

                if (DoRecSelEff) {
                        if (Bu_IPCHI2 > 22)
                                continue;
                        if (Bu_CHI2 > 42)
                                continue;
                        if (Jpsi_CHI2 > 22)
                                continue;
                        if (Jpsi_CHI2NDOF > 18)
                                continue;
                        if (fabs(Jpsi_BPVDLS) < 3.2)
                                continue;
                }

                // FIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIXXXXXXXX
                if (DoTrigEff == 1) {
                        double rap = (Jpsi.Rapidity() > 2.00) ? Jpsi.Rapidity() : 2.1;
                        double pt = (Jpsi.Pt() > 2.00) ? Jpsi.Pt() : 2.1;
                        
                        double trig_var = h2_trig_ratio->GetBinContent(h2_trig_ratio->GetXaxis()->FindBin(pt), h2_trig_ratio->GetYaxis()->FindBin(rap));
                        double trig_err = h2_trig_ratio->GetBinError(h2_trig_ratio->GetXaxis()->FindBin(pt), h2_trig_ratio->GetYaxis()->FindBin(rap));
                        trig_var = fabs(1.0 - trig_var);
                        trig_var = (trig_err > trig_var) ? trig_err : trig_var;
                        trigeff_ratio = trigeff_ratio * (1 + trig_var);
                }

                if (DoTrigEff == 2) {
                        double rap = (Jpsi.Rapidity() > 2.00) ? Jpsi.Rapidity() : 2.1;
                        double pt = (Jpsi.Pt() > 2.00) ? Jpsi.Pt() : 2.1;
                        
                        double trig_var = h2_trig_ratio->GetBinContent(h2_trig_ratio->GetXaxis()->FindBin(pt), h2_trig_ratio->GetYaxis()->FindBin(rap));
                        double trig_err = h2_trig_ratio->GetBinError(h2_trig_ratio->GetXaxis()->FindBin(pt), h2_trig_ratio->GetYaxis()->FindBin(rap));
                        trig_var = fabs(1.0 - trig_var);
                        trig_var = (trig_err > trig_var) ? trig_err : trig_var;
                        trigeff_ratio = trigeff_ratio * (1 - trig_var);
                }

                // double jet_reconstruction_pur = h1_jet_pur->GetBinContent(h1_jet_pur->FindBin(jet_pt));
                // double jet_reconstruction_eff = h1_jet_eff->GetBinContent(h1_jet_eff->FindBin(jet_pt));

                double jet_reconstruction_pur = h2_HF_jet_pur->GetBinContent(h2_HF_jet_pur->FindBin(HF_pt, jet_pt));
                double jet_reconstruction_eff = h2_HF_jet_eff->GetBinContent(h2_HF_jet_eff->FindBin(HF_pt, jet_pt));

                // double jet_reconstruction_pur = h3_HF_jet_pur->GetBinContent(h3_HF_jet_pur->FindBin(HF_pt, HFmeson.Rapidity(), jet_pt));
                // double jet_reconstruction_eff = h3_HF_jet_eff->GetBinContent(h3_HF_jet_eff->FindBin(HF_pt, HFmeson.Rapidity(), jet_pt));

                if (jet_reconstruction_eff == 0)
                        continue;

                // if (isData){
                //         event_whf_weight  = jet_reconstruction_pur / (jet_reconstruction_eff * trkeff_ratio_K * trkeff_ratio_mum * trkeff_ratio_mup * pideff_mum * pideff_mup * trigeff_ratio);
                //         event_wohf_weight = jet_reconstruction_pur / (jet_reconstruction_eff);
                //         jet_weight        = 1. / (trkeff_ratio_K * trkeff_ratio_mum * trkeff_ratio_mup * pideff_mum * pideff_mup * trigeff_ratio);
                // } else {
                //         event_whf_weight  = jet_reconstruction_pur / jet_reconstruction_eff;
                //         event_wohf_weight = jet_reconstruction_pur / jet_reconstruction_eff;
                //         jet_weight   = 1.;
                // }
                
                if (isData){
                        event_whf_weight  = 1. / (1. * trkeff_ratio_K * trkeff_ratio_mum * trkeff_ratio_mup * pideff_mum * pideff_mup * trigeff_ratio);
                        event_wohf_weight = 1. / (1.);
                        jet_weight        = 1. / (trkeff_ratio_K * trkeff_ratio_mum * trkeff_ratio_mup * pideff_mum * pideff_mup * trigeff_ratio);
                } else {
                        event_whf_weight  = 1.;
                        event_wohf_weight = 1.;
                        jet_weight   = 1.;
                }
                
                if (std::isinf(event_whf_weight) || std::isnan(event_whf_weight))
                        event_whf_weight = jet_reconstruction_pur / jet_reconstruction_eff;

                // if (std::isinf(event_wohf_weight) || std::isnan(event_wohf_weight))
                //         event_wohf_weight = jet_reconstruction_pur / jet_reconstruction_eff;

                if (std::isinf(jet_weight) || std::isnan(jet_weight))
                        jet_weight = 1.0;

                if (PID_cut && isData) {
                        event_whf_weight *= (1. / (pideff_K));
                        jet_weight   *= (1. / (pideff_K));
                }

                float dphi_HF_jet = checkphi(checkphi(HFmeson.Phi()) - checkphi(HFjet.Phi()));
                float dy_HF_jet = HFjet.Eta() - HFmeson.Rapidity();

                if (bkg_cond) {
                        h1_jet_pt_comb->Fill(jet_pt, jet_weight * bkg_weight);
                        h3_HFptetajetpt_comb->Fill(HFmeson.Pt(), jet_rap, jet_pt, jet_weight * bkg_weight);
                        
                        if (!pair_rl->empty()) {
                                ULong_t vector_size = pair_rl->size();

                                float *rl_info         = pair_rl->data();
                                float *weight_info     = pair_weight->data();
                                float *chargeprod_info = pair_chargeprod->data();
                                float *has_hf_info     = pair_has_hf->data();
                                
                                for(int vector_index = 0 ; vector_index < vector_size ; vector_index++) {
                                        h3_rl_jetpt_weight_comb->Fill(rl_info[vector_index],jet_pt, weight_info[vector_index], event_whf_weight * bkg_weight);
                                        h3_rl_jetpt_weight_comb_nobkgweight->Fill(rl_info[vector_index],jet_pt, weight_info[vector_index], event_whf_weight);

                                        if (chargeprod_info[vector_index] > 0) {
                                                h3_rl_jetpt_weight_comb_eqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight * bkg_weight);
                                                h3_rl_jetpt_weight_comb_nobkgweight_eqch->Fill(rl_info[vector_index],jet_pt, weight_info[vector_index], event_whf_weight);
                                        } else if (chargeprod_info[vector_index] < 0) {
                                                h3_rl_jetpt_weight_comb_neqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight * bkg_weight);
                                                h3_rl_jetpt_weight_comb_nobkgweight_neqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight);
                                        }

                                        if (has_hf_info[vector_index] == 1) {
                                                h3_rl_jetpt_weight_comb_whf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight * bkg_weight);
                                                h3_rl_jetpt_weight_comb_nobkgweight_whf->Fill(rl_info[vector_index],jet_pt, weight_info[vector_index], event_whf_weight);
                                        } else {
                                                h3_rl_jetpt_weight_comb_wohf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_wohf_weight * bkg_weight);
                                                h3_rl_jetpt_weight_comb_nobkgweight_wohf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_wohf_weight);
                                        }
                                }
                        }
                }

                if (signal_cond)
                {
                        // QA HISTS -- note there is no event weight applied here... //
                        h2_jetpt_HFpt->Fill(HFmeson.Pt(), HFjet.Pt());
                        h2_jetpteta->Fill(jet_pt, jet_eta);

                        h1_Jpsi_mass->Fill(Jpsi.M());
                        h1_Jpsi_pt->Fill(Jpsi.Pt());
                        h1_Jpsi_rap->Fill(Jpsi.Rapidity());
                        h1_Jpsi_phi->Fill(Jpsi.Phi());
                        h1_Jpsi_ipchi2->Fill(jpsi_ipchi2);

                        h1_HF_rap->Fill(HFmeson.Rapidity());
                        h1_HF_pt->Fill(HFmeson.Pt());
                        h1_HF_phi->Fill(HFmeson.Phi());
                        h1_jet_eta->Fill(jet_eta);
                        h1_jet_rap->Fill(jet_rap);
                        h1_jet_phi->Fill(HFjet.Phi());

                        // HISTS FOR ANALYSIS //
                        h1_jet_pt_uncorrected->Fill(jet_pt);
                        h1_jet_pt->Fill(jet_pt, jet_weight);
                        h3_HFptetajetpt_uncorrected->Fill(HFmeson.Pt(), jet_rap, jet_pt);
                        h3_HFptetajetpt->Fill(HFmeson.Pt(), jet_rap, jet_pt, jet_weight);

                        if (!pair_rl->empty()) {
                                ULong_t vector_size = pair_rl->size();

                                float *rl_info         = pair_rl->data();
                                float *weight_info     = pair_weight->data();
                                float *chargeprod_info = pair_chargeprod->data();
                                float *has_hf_info     = pair_has_hf->data();
                                
                                for(int vector_index = 0 ; vector_index < vector_size ; vector_index++) {
                                        h3_rl_jetpt_weight->Fill(rl_info[vector_index],jet_pt, weight_info[vector_index], event_whf_weight);
                                        h3_rl_jetpt_weight_nobgsub->Fill(rl_info[vector_index],jet_pt, weight_info[vector_index], event_whf_weight);
                                        h3_rl_jetpt_weight_uncorrected->Fill(rl_info[vector_index],jet_pt, weight_info[vector_index]);

                                        h3_rl_jetpt_HFpt->Fill(rl_info[vector_index],jet_pt, HFmeson.Pt(), event_whf_weight);

                                        h_rl_jetptHFpt_weight->Fill(rl_info[vector_index], map_jetpt_HFpt(jet_pt, HFmeson.Pt()), weight_info[vector_index], event_whf_weight);

                                        if (chargeprod_info[vector_index] > 0) {
                                                h3_rl_jetpt_weight_eqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight);
                                                h3_rl_jetpt_weight_nobgsub_eqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight);
                                                h3_rl_jetpt_weight_uncorrected_eqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index]);
                                        } else if (chargeprod_info[vector_index] < 0) {
                                                h3_rl_jetpt_weight_neqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight);
                                                h3_rl_jetpt_weight_nobgsub_neqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight);
                                                h3_rl_jetpt_weight_uncorrected_neqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index]);
                                        }

                                        if (has_hf_info[vector_index] == 1) {
                                                h3_rl_jetpt_weight_whf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight);
                                                h3_rl_jetpt_weight_nobgsub_whf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_whf_weight);
                                                h3_rl_jetpt_weight_uncorrected_whf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index]);
                                        } else {
                                                h3_rl_jetpt_weight_wohf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_wohf_weight);
                                                h3_rl_jetpt_weight_nobgsub_wohf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index], event_wohf_weight);
                                                h3_rl_jetpt_weight_uncorrected_wohf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index]);
                                        }
                                }
                        }
                                
                        if (HF_pt < 5.) { h1_z_ptHFcut_l5->Fill(z); }        
                        else { h1_z_ptHFcut_g5->Fill(z); }

                        h1_nSPDHits->Fill(nSPDHits);

                } // end signal cond 
                
                if (PID_cut && PID_cond) {
                        h1_HF_mass->Fill(bmass_dtf);
                        h2_mB_mJpsi->Fill(bmass_dtf, Jpsi.M()); 

                        if (!pair_rl->empty()) {
                                ULong_t vector_size = pair_rl->size();

                                float *rl_info         = pair_rl->data();
                                float *weight_info     = pair_weight->data();
                                float *chargeprod_info = pair_chargeprod->data();
                                float *has_hf_info     = pair_has_hf->data();
                                
                                for(int vector_index = 0 ; vector_index < vector_size ; vector_index++) {
                                        h3_rl_jetpt_weight_uncorrected_nomasscond->Fill(rl_info[vector_index],jet_pt, weight_info[vector_index]);

                                        if (chargeprod_info[vector_index] > 0) {
                                                h3_rl_jetpt_weight_uncorrected_nomasscond_eqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index]);
                                        } else if (chargeprod_info[vector_index] < 0) {
                                                h3_rl_jetpt_weight_uncorrected_nomasscond_neqch->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index]);
                                        }

                                        if (has_hf_info[vector_index] == 1) {
                                                h3_rl_jetpt_weight_uncorrected_nomasscond_whf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index]);
                                        } else {
                                                h3_rl_jetpt_weight_uncorrected_nomasscond_wohf->Fill(rl_info[vector_index], jet_pt, weight_info[vector_index]);
                                        }
                                }
                        }

                        for (int i = 0; i < ptHFbinsize; i++) {
                                if (HFmeson.Pt() > ptHF_binedges[i] && HFmeson.Pt() < ptHF_binedges[i + 1]) {
                                        h1_mass_HFpt[i]->Fill(bmass_dtf);
                                        h1_mass_HFpt_sweight[i]->Fill(bmass_dtf, 1);
                                        break;
                                }
                        }
                }
        } // end event loop

        // Background subtraction
        cout << "Before sub: " << endl;
        cout << "Num Jet pt = " << h1_jet_pt->Integral() << endl;
        if (isData) {
                h1_jet_pt->Add(h1_jet_pt_comb, -1);
                                        
                h3_rl_jetpt_weight->Add(h3_rl_jetpt_weight_comb, -1);
                // MakeHistPositive(h3_ptzjt);    

                h3_rl_jetpt_weight_eqch->Add(h3_rl_jetpt_weight_comb_eqch, -1);
                // MakeHistPositive(h3_ptzr);

                h3_rl_jetpt_weight_neqch->Add(h3_rl_jetpt_weight_comb_neqch, -1);
                // MakeHistPositive(h3_ptjtr);

                h3_rl_jetpt_weight_whf->Add(h3_rl_jetpt_weight_comb_whf, -1);

                h3_rl_jetpt_weight_wohf->Add(h3_rl_jetpt_weight_comb_wohf, -1);
        }

        cout << "After sub: " << endl;
        cout << "Num Jet pt = " << h1_jet_pt->Integral() << endl;
        
        f.Write();
        f.Close();
}
