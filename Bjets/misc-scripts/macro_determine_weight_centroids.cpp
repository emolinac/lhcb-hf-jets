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

        std::cout<<"const double weight_centroids[] = {";
        
        for (int i = 0 ; i < nbin_weight_whf ; i++) {
                ntuple->Project("h","pair_weight",Form("WTA_true_dist<0.005&&jet_pt<100&&jet_pt>20&&pair_weight>%f&&pair_weight<%f",weight_binning_whf[i],weight_binning_whf[i+1]));

                std::cout<<h->GetMean()<<Form("%s",(i==nbin_weight_whf-1)? " " : ", ");

                h->Reset();
        }

        std::cout<<"};"<<std::endl;
        // TH1F* h_cumulative = (TH1F*) h->GetCumulative();

        // h_cumulative->Draw();
}