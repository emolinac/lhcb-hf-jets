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

void macro_determine_weight_centroids()
{
        TFile* f = new TFile((output_folder + "ntuple_bjets_mc.root").c_str());
        TTree* ntuple = (TTree*) f->Get("BTree");
        
        TH1F* h = new TH1F("h","", 10000, 0.00001, 0.27);

        std::cout<<"const double weight_centroids_multidim[][][] = {";

        for (int i = 0 ; i < ptbinsize ; i ++) {
                std::cout<<"{ ";
                
                for (int j = 0 ; j < nbin_rl_nominal_unfolding ; j ++) {
                        std::cout<<" { ";

                        for (int k = 0 ; k < nbin_weight_whf ; k++) {
                                ntuple->Project("h","pair_weight",Form("pair_has_hf==1&&WTA_true_dist<0.005&&jet_pt>%f&&jet_pt<%f&&pair_rl>%f&&pair_rl<%f&&pair_weight>%f&&pair_weight<%f",
                                        pt_binedges[i], pt_binedges[i+1],
                                        unfolding_rl_nominal_binning[j], unfolding_rl_nominal_binning[j+1],
                                        weight_binning_whf[k], weight_binning_whf[k+1]));

                                std::cout<<h->GetMean()<<Form("%s",(k==nbin_weight_whf-1)? "" : ", ");

                                h->Reset();
                        }

                        std::cout<<" }, "<<std::endl;
                }

                std::cout<<Form("%s",(i==ptbinsize-1)? "} }; " : "}, ")<<std::endl;
        }
        
        // for (int i = 0 ; i < nbin_weight_whf ; i++) {
        //         ntuple->Project("h","pair_weight",Form("pair_rl<0.2236&&pair_rl>0.1495&&WTA_true_dist<0.005&&jet_pt<100&&jet_pt>50&&pair_weight>%f&&pair_weight<%f",weight_binning_whf[i],weight_binning_whf[i+1]));

        //         std::cout<<h->GetMean()<<Form("%s",(i==nbin_weight_whf-1)? " " : ", ");

        //         h->Reset();
        // }

        // std::cout<<"};"<<std::endl;
        // TH1F* h_cumulative = (TH1F*) h->GetCumulative();

        // h_cumulative->Draw();
}