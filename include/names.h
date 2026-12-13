#ifndef NAMES_H
#define NAMES_H

#include<map>

// Names of the files

// BJETS
std::string namef_ntuple_data           = "ntuple_bjets_data.root";
std::string namef_ntuple_data_jetid     = "ntuple_bjets_data_jetid.root";
std::string namef_ntuple_mcreco         = "ntuple_bjets_mcreco.root";
std::string namef_ntuple_mcreco_magup   = "ntuple_bjets_mcreco_magup.root";
std::string namef_ntuple_mcreco_magdown = "ntuple_bjets_mcreco_magdown.root";
std::string namef_ntuple_mcreco_jetid   = "ntuple_bjets_mcreco_jetid.root";
std::string namef_ntuple_mcreco_jesjer  = "ntuple_bjets_mcreco_jesjer.root";
std::string namef_ntuple_mc             = "ntuple_bjets_mc.root";
std::string namef_ntuple_mc_magup       = "ntuple_bjets_mc_magup.root";
std::string namef_ntuple_mc_magdown     = "ntuple_bjets_mc_magdown.root";
std::string namef_ntuple_bjets_misid    = "ntuple_bjets_misid.root";

std::string namef_data2mcreco_ratio                = "data2mcreco_rl_jetpt_weight.root";
std::string name_histo_data2mcreco_rl_jetpt_weight = "data2mcreco_rl_jetpt_weight_ratio";
std::string name_histo_data2mcreco_HFpt_eta_jetpt  = "data2mcreco_HFpt_eta_jetpt_ratio";
std::string name_histo_data2mcreco_HFpt_jetpt      = "data2mcreco_HFpt_jetpt_ratio";
std::string name_histo_data2mcreco_jetpt           = "data2mcreco_jetpt_ratio";

std::string namef_corrections_closure_test = "bjets_corrections_magup.root";
std::string namef_corrections_shape_closure_test = "bjets_corrections_magup_shape.root";

std::string namef_3duncorrecteddistributions_closure_test       = "bjets_3duncorrecteddistributions_mcreco_closure_test.root";
std::string namef_3duncorrecteddistributions_shape_closure_test = "bjets_3duncorrecteddistributions_mcreco_shape_closure_test.root";

std::map<std::string, std::string> namef_data_variations = {
        {"nominal"      , namef_ntuple_data},
        {"jetid"        , namef_ntuple_data_jetid},
        {"jesjer"       , namef_ntuple_data},
        {"prior"        , namef_ntuple_data},
        {"recseleff"    , namef_ntuple_data},
        {"fitsignal"    , namef_ntuple_data},
        {"trackeff-hi"  , namef_ntuple_data},
        {"trackeff-lo"  , namef_ntuple_data},
        {"trigeff-hi"   , namef_ntuple_data},
        {"trigeff-lo"   , namef_ntuple_data},
        {"pideff-hi"    , namef_ntuple_data},
        {"pideff-lo"    , namef_ntuple_data},
        {"massfit-far"  , namef_ntuple_data},
        {"massfit-near" , namef_ntuple_data},
        {"massfit-upper", namef_ntuple_data},
        {"massfit-lower", namef_ntuple_data},
        {"regpar-upper" , namef_ntuple_data},
        {"regpar-lower" , namef_ntuple_data},
        {"trackeff_cc"  , namef_ntuple_data},
};

std::map<std::string, std::string> namef_mcreco_variations = {
        {"nominal"      , namef_ntuple_mcreco},
        {"jetid"        , namef_ntuple_mcreco_jetid},
        {"jesjer"       , namef_ntuple_mcreco_jesjer},
        {"prior"        , namef_ntuple_mcreco},
        {"recseleff"    , namef_ntuple_mcreco},
        {"fitsignal"    , namef_ntuple_mcreco},
        {"trackeff-hi"  , namef_ntuple_mcreco},
        {"trackeff-lo"  , namef_ntuple_mcreco},
        {"trigeff-hi"   , namef_ntuple_mcreco},
        {"trigeff-lo"   , namef_ntuple_mcreco},
        {"pideff-hi"    , namef_ntuple_mcreco},
        {"pideff-lo"    , namef_ntuple_mcreco},
        {"massfit-far"  , namef_ntuple_mcreco},
        {"massfit-near" , namef_ntuple_mcreco},
        {"massfit-upper", namef_ntuple_mcreco},
        {"massfit-lower", namef_ntuple_mcreco},
        {"regpar-upper" , namef_ntuple_mcreco},
        {"regpar-lower" , namef_ntuple_mcreco},
        {"trackeff_cc"  , namef_ntuple_mcreco},
};

std::map<std::string, std::string> namef_corrections = {
        {"nominal"      , "bjets_corrections.root"},
        {"jetid"        , "bjets_corrections_jetid.root"},
        {"jesjer"       , "bjets_corrections_jesjer.root"},
        {"prior"        , "bjets_corrections_prior.root"},
        {"recseleff"    , "bjets_corrections_recseleff.root"},
        {"fitsignal"    , "bjets_corrections_fitsignal.root"},
        {"trackeff-hi"  , "bjets_corrections.root"},
        {"trackeff-lo"  , "bjets_corrections.root"},
        {"trigeff-hi"   , "bjets_corrections.root"},
        {"trigeff-lo"   , "bjets_corrections.root"},
        {"pideff-hi"    , "bjets_corrections.root"},
        {"pideff-lo"    , "bjets_corrections.root"},
        {"massfit-far"  , "bjets_corrections.root"},
        {"massfit-near" , "bjets_corrections.root"},
        {"massfit-upper", "bjets_corrections.root"},
        {"massfit-lower", "bjets_corrections.root"},
        {"regpar-upper" , "bjets_corrections.root"},
        {"regpar-lower" , "bjets_corrections.root"},
        {"trackeff_cc"  , "bjets_corrections.root"},
};

std::map<std::string, std::string> namef_massfits_results_data = {
        {"nominal"      , "results_mass_fit_data.root"},
        {"jetid"        , "results_mass_fit_data.root"},
        {"jesjer"       , "results_mass_fit_data.root"},
        {"prior"        , "results_mass_fit_data.root"},
        {"recseleff"    , "results_mass_fit_data_recseleff.root"},
        {"fitsignal"    , "results_mass_fit_data_fitsignal.root"},
        {"trackeff-hi"  , "results_mass_fit_data.root"},
        {"trackeff-lo"  , "results_mass_fit_data.root"},
        {"trigeff-hi"   , "results_mass_fit_data.root"},
        {"trigeff-lo"   , "results_mass_fit_data.root"},
        {"pideff-hi"    , "results_mass_fit_data.root"},
        {"pideff-lo"    , "results_mass_fit_data.root"},
        {"massfit-far"  , "results_mass_fit_data.root"},
        {"massfit-near" , "results_mass_fit_data.root"},
        {"massfit-upper", "results_mass_fit_data.root"},
        {"massfit-lower", "results_mass_fit_data.root"},
        {"regpar-upper" , "results_mass_fit_data.root"},
        {"regpar-lower" , "results_mass_fit_data.root"},
        {"trackeff-cc"  , "results_mass_fit_data.root"},
};

std::map<std::string, std::string> namef_massfits_results_mcreco = {
        {"nominal"      , "results_mass_fit_mcreco.root"},
        {"jetid"        , "results_mass_fit_mcreco.root"},
        {"jesjer"       , "results_mass_fit_mcreco.root"},
        {"prior"        , "results_mass_fit_mcreco.root"},
        {"recseleff"    , "results_mass_fit_mcreco_recseleff.root"},
        {"fitsignal"    , "results_mass_fit_mcreco_fitsignal.root"},
        {"trackeff-hi"  , "results_mass_fit_mcreco.root"},
        {"trackeff-lo"  , "results_mass_fit_mcreco.root"},
        {"trigeff-hi"   , "results_mass_fit_mcreco.root"},
        {"trigeff-lo"   , "results_mass_fit_mcreco.root"},
        {"pideff-hi"    , "results_mass_fit_mcreco.root"},
        {"pideff-lo"    , "results_mass_fit_mcreco.root"},
        {"massfit-far"  , "results_mass_fit_mcreco.root"},
        {"massfit-near" , "results_mass_fit_mcreco.root"},
        {"massfit-upper", "results_mass_fit_mcreco.root"},
        {"massfit-lower", "results_mass_fit_mcreco.root"},
        {"regpar-upper" , "results_mass_fit_mcreco.root"},
        {"regpar-lower" , "results_mass_fit_mcreco.root"},
        {"trackeff-cc"  , "results_mass_fit_mcreco.root"},
};

std::map<std::string, std::string> namef_3duncorrecteddistributions_data = {
        {"nominal"      , "bjets_3duncorrecteddistributions_data.root"},
        {"jetid"        , "bjets_3duncorrecteddistributions_data_jetid.root"},
        {"jesjer"       , "bjets_3duncorrecteddistributions_data_jesjer.root"},
        {"prior"        , "bjets_3duncorrecteddistributions_data_prior.root"},
        {"recseleff"    , "bjets_3duncorrecteddistributions_data_recseleff.root"},
        {"fitsignal"    , "bjets_3duncorrecteddistributions_data_fitsignal.root"},
        {"trackeff-hi"  , "bjets_3duncorrecteddistributions_data_trackeff_hi.root"},
        {"trackeff-lo"  , "bjets_3duncorrecteddistributions_data_trackeff_lo.root"},
        {"trigeff-hi"   , "bjets_3duncorrecteddistributions_data_trigeff_hi.root"},
        {"trigeff-lo"   , "bjets_3duncorrecteddistributions_data_trigeff_lo.root"},
        {"pideff-hi"    , "bjets_3duncorrecteddistributions_data_pideff_hi.root"},
        {"pideff-lo"    , "bjets_3duncorrecteddistributions_data_pideff_lo.root"},
        {"massfit-far"  , "bjets_3duncorrecteddistributions_data_massfit_far.root"},
        {"massfit-near" , "bjets_3duncorrecteddistributions_data_massfit_near.root"},
        {"massfit-upper", "bjets_3duncorrecteddistributions_data_massfit_upper.root"},
        {"massfit-lower", "bjets_3duncorrecteddistributions_data_massfit_lower.root"},
        {"regpar-upper" , "bjets_3duncorrecteddistributions_data.root"},
        {"regpar-lower" , "bjets_3duncorrecteddistributions_data.root"},
        {"trackeff-cc"  , "bjets_3duncorrecteddistributions_data_trackeff_cc.root"},
};

std::map<std::string, std::string> namef_3duncorrecteddistributions_mcreco = {
        {"nominal"      , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"jetid"        , "bjets_3duncorrecteddistributions_mcreco_jetid.root"},
        {"jesjer"       , "bjets_3duncorrecteddistributions_mcreco_jesjer.root"},
        {"prior"        , "bjets_3duncorrecteddistributions_mcreco_prior.root"},
        {"recseleff"    , "bjets_3duncorrecteddistributions_mcreco_recseleff.root"},
        {"fitsignal"    , "bjets_3duncorrecteddistributions_mcreco_fitsignal.root"},
        {"trackeff-hi"  , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"trackeff-lo"  , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"trigeff-hi"   , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"trigeff-lo"   , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"pideff-hi"    , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"pideff-lo"    , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"massfit-far"  , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"massfit-near" , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"massfit-upper", "bjets_3duncorrecteddistributions_mcreco.root"},
        {"massfit-lower", "bjets_3duncorrecteddistributions_mcreco.root"},
        {"regpar-upper" , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"regpar-lower" , "bjets_3duncorrecteddistributions_mcreco.root"},
        {"trackeff-cc"  , "bjets_3duncorrecteddistributions_mcreco.root"},
};

std::map<std::string, std::string> namef_correctedobservable_data = {
        {"nominal"      , "bjets_correctedobservable_data.root"},
        {"jetid"        , "bjets_correctedobservable_data_jetid.root"},
        {"jesjer"       , "bjets_correctedobservable_data_jesjer.root"},
        {"prior"        , "bjets_correctedobservable_data_prior.root"},
        {"recseleff"    , "bjets_correctedobservable_data_recseleff.root"},
        {"fitsignal"    , "bjets_correctedobservable_data_fitsignal.root"},
        {"trackeff-hi"  , "bjets_correctedobservable_data_trackeff_hi.root"},
        {"trackeff-lo"  , "bjets_correctedobservable_data_trackeff_lo.root"},
        {"trigeff-hi"   , "bjets_correctedobservable_data_trigeff_hi.root"},
        {"trigeff-lo"   , "bjets_correctedobservable_data_trigeff_lo.root"},
        {"pideff-hi"    , "bjets_correctedobservable_data_pideff_hi.root"},
        {"pideff-lo"    , "bjets_correctedobservable_data_pideff_lo.root"},
        {"massfit-far"  , "bjets_correctedobservable_data_massfit_far.root"},
        {"massfit-near" , "bjets_correctedobservable_data_massfit_near.root"},
        {"massfit-upper", "bjets_correctedobservable_data_massfit_upper.root"},
        {"massfit-lower", "bjets_correctedobservable_data_massfit_lower.root"},
        {"regpar-upper" , "bjets_correctedobservable_data_regpar_upper.root"},
        {"regpar-lower" , "bjets_correctedobservable_data_regpar_lower.root"},
        {"trackeff-cc"  , "bjets_correctedobservable_data_trackeff_cc.root"},
        {"ct-shape"     , "bjets_shapeclosuretest_eec.root"},
        {"ct-stat"      , "bjets_closuretest_eec.root"},
};

// About systematics
std::string available_systematics[] = {
        "jetid"        ,
        "jesjer"       ,
        "prior"        ,
        "recseleff"    ,
        "fitsignal"    ,
        "trackeff-hi"  ,
        "trackeff-lo"  ,
        "trigeff-hi"   ,
        "trigeff-lo"   ,
        "pideff-hi"    ,
        "pideff-lo"    ,
        "massfit-far"  ,
        "massfit-near" ,
        "massfit-upper",
        "massfit-lower",
        "regpar-upper" ,
        "regpar-lower" ,
        "ct-shape"     ,
        "ct-stat"      ,
};

std::map<std::string, double> available_systematics_scale = {
        {"jetid"        , 1.},
        {"jesjer"       , 1.},
        {"prior"        , 4.},
        {"recseleff"    , 1.},
        {"fitsignal"    , 1.},
        {"trackeff-hi"  , 2.},
        {"trackeff-lo"  , 2.},
        {"trigeff-hi"   , 2.},
        {"trigeff-lo"   , 2.},
        {"pideff-hi"    , 2.},
        {"pideff-lo"    , 2.},
        {"massfit-far"  , 4.},
        {"massfit-near" , 4.},
        {"massfit-upper", 4.},
        {"massfit-lower", 4.},
        {"regpar-upper" , 8.},
        {"regpar-lower" , 8.},
        {"ct-shape"     , 4.},
        {"ct-stat"      , 4.},
};

std::map<std::string, double> systematics_breakdown_scale = {
        {"jetid"        , 1.},
        {"jesjer"       , 1.},
        {"prior"        , 1.},
        {"recseleff"    , 1.},
        {"fitsignal"    , 1.},
        {"trackeff-hi"  , 2.},
        {"trackeff-lo"  , 2.},
        {"trigeff-hi"   , 2.},
        {"trigeff-lo"   , 2.},
        {"pideff-hi"    , 2.},
        {"pideff-lo"    , 2.},
        {"massfit-far"  , 4.},
        {"massfit-near" , 4.},
        {"massfit-upper", 4.},
        {"massfit-lower", 4.},
        {"regpar-upper" , 2.},
        {"regpar-lower" , 2.},
        {"ct-shape"     , 1.},
        {"ct-stat"      , 1.},
};

std::map<std::string, std::string> available_systematics_group = {
        {"jetid"        , "jetid"},
        {"jesjer"       , "jesjer"},
        {"prior"        , "prior"},
        {"recseleff"    , "recseleff"},
        {"fitsignal"    , "fitsignal"},
        {"trackeff-hi"  , "trackeff"},
        {"trackeff-lo"  , "trackeff"},
        {"trigeff-hi"   , "trigeff"},
        {"trigeff-lo"   , "trigeff"},
        {"pideff-hi"    , "pideff"},
        {"pideff-lo"    , "pideff"},
        {"massfit-far"  , "massfit"},
        {"massfit-near" , "massfit"},
        {"massfit-upper", "massfit"},
        {"massfit-lower", "massfit"},
        {"regpar-upper" , "regpar"},
        {"regpar-lower" , "regpar"},
        {"ct-shape"     , "ct-shape"},
        {"ct-stat"      , "ct-stat"},
};

std::map<std::string, std::string> final_systematics_legends = {
        {"jetid"    , "Jet ID"},
        {"jesjer"   , "JES-JER"},
        {"prior"    , "Prior"},
        {"recseleff", "B^{#pm} selection"},
        {"fitsignal", "Mass fit signal"},
        {"trackeff" , "Tracking eff."},
        {"trigeff"  , "Trigger eff."},
        {"pideff"   , "PID eff."},
        {"massfit"  , "Mass fit window"},
        {"regpar"   , "Reg. parameter"},
        {"ct-shape" , "Shape non-closure"},
        {"ct-stat"  , "Stat. non-closure"},
};

std::string final_systematics_names[] = {
        "jetid"    ,
        "jesjer"   ,
        "prior"    ,
        "recseleff",
        "fitsignal",
        "trackeff" ,
        "trigeff"  ,
        "pideff"   ,
        "massfit"  ,
        "regpar"   ,
        "ct-shape" ,
        "ct-stat"  ,
};

#endif