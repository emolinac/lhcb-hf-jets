#ifndef ANALYSIS_BINNING_H
#define ANALYSIS_BINNING_H

#include "TMath.h"

const double rl_absmin     = 0.001; // Lowest value achievable for MC. Used as limit for the underflow in the unfolding
const double rl_absmax     = 1.;
const double rl_min        = 0.008;
const double rl_max        = 0.5;
const double rl_logmin     = 0.02;
const double rl_logmax     = 0.5;

const double jet_pt_min_nom = 20; 
const double jet_pt_max     = 100;
const double jet_e_min      = 100; 
const double jet_e_max      = 4000;

const double eta_min        = 2.;
const double eta_max        = 4.5;

// Note: be careful with the binning of the weightes!
// Data:
// const double weight_absmax  = 0.26;
// const double weight_absmin  = 5E-6;
// MCreco:
// const double weight_absmax  = 0.26;
// const double weight_absmin  = 6E-6;
// MC:
const double weight_absmax  = 0.265;
const double weight_absmin  = 6E-6;

const double weight_max     = 0.1;
const double weight_min     = 0.0001;
// const double weight_absmax  = 0.35;
// const double weight_absmin  = 2E-6;

const double ptprod_absmax  = 2000.;
const double ptprod_absmin  = 0.05;
const double ptprod_resolution = 1.;

const double tau_max        = 60;
const double tau_min        = 0.5;

const double rl_min_at     = rl_min;
const double rl_max_at     = TMath::Pi();

// Binning
const int nbin_jet_pt = 3;
const int nbin_jet_e  = 3;
const int nbin_z_pt   = 3;
const int nbin_h_pt   = 20;

const int nbin_jet_pt_corrections = 3;
const int nbin_jet_pt_unfolding  = nbin_jet_pt+2;

const double z_pt_binning[]   = {15,20,30,75};

// const int nbin_weight = 20;
// const double weight_binning[] = {weight_absmin, 1.02425e-05, 1.74848e-05, 2.9848e-05, 5.0953e-05, 8.69811e-05, 0.000148484, 0.000253475, 0.000432702, 0.000738659, 0.00126095, 0.00215255, 0.00367458, 0.00627282, 0.0107082, 0.0182798, 0.0312052, 0.0532699, 0.0909361, 0.155236, weight_absmax};

const int nbin_weight = 18;
const double weight_binning[] = {weight_absmin, 1.02425e-05, 1.74848e-05, 2.9848e-05, 5.0953e-05, 8.69811e-05, 0.000148484, 0.000253475, 0.000432702, 0.000738659, 0.00126095, 0.00215255, 0.00367458, 0.00627282, 0.0107082, 0.0182798, 0.0312052, 0.0532699, weight_absmax};

// Flavor-dependent binning
const int nbin_weight_wohf = 13;
const double weight_binning_wohf[] = {0.00001, 8.29925e-05, 0.000137755, 0.000228653, 0.000379529, 0.000629961, 0.00104564, 0.0017356, 0.00288084, 0.00478176, 0.00793701, 0.0131742, 0.0218672, 0.1};

const int nbin_weight_whf = 9;
const double weight_binning_whf[] = {0.0001, 0.000220116, 0.000484509, 0.00106648, 0.00234749, 0.0051672, 0.0113738, 0.0250356, 0.0551073, 0.267};

//
const int nbin_ptprod = 5;
const double ptprod_binning[] = {ptprod_absmin, 1.01998, 2.27994, 4.81988, 13.7597, ptprod_absmax};

const double h_pt_binning[] = {0.25, 0.32583, 0.424662, 0.553471, 0.72135, 0.940151, 1.22532, 1.59698, 2.08138, 2.71271, 3.53553, 4.60794, 6.00562, 7.82726, 10.2014, 13.2957, 17.3286, 22.5848, 29.4352, 38.3635, 50};

const double jet_pt_binning[]           = {20,30,50,100};
const double unfolding_jet_pt_binning[] = {12.5,15,20,30,50,100};

// Angular distance binning
const int nbin_rl_nominal           = 8; 
const int nbin_chargedeec_nominal   = 8;
const int nbin_rl_nominal_unfolding = nbin_rl_nominal + 2;

const double rl_chargedeec_binning[]           = {rl_logmin, 0.052, 0.084, 0.116, 0.148, 0.18, 0.212, 0.244, 0.276, 0.308, 0.34, 0.372, 0.404, 0.436, 0.468, rl_logmax};
const double unfolding_rl_chargedeec_binning[] = {rl_absmin,rl_logmin, 0.052, 0.084, 0.116, 0.148, 0.18, 0.212, 0.244, 0.276, 0.308, 0.34, 0.372, 0.404, 0.436, 0.468, rl_logmax, rl_absmax};

// const double rl_nominal_binning[]           = {rl_logmin, 0.0247871, 0.0307201, 0.0380731, 0.0471861, 0.0584804, 0.072478, 0.089826, 0.111326, 0.137973, 0.170998, 0.211927, 0.262653, 0.32552, 0.403435, rl_logmax};
// const double unfolding_rl_nominal_binning[] = {rl_absmin,rl_logmin, 0.0247871, 0.0307201, 0.0380731, 0.0471861, 0.0584804, 0.072478, 0.089826, 0.111326, 0.137973, 0.170998, 0.211927, 0.262653, 0.32552, 0.403435, rl_logmax, rl_absmax};

// const double rl_nominal_binning[]           = {rl_logmin, 0.0261532, 0.0341995, 0.0447214, 0.0584804, 0.0764724, 0.1, 0.130766, 0.170998, 0.223607, 0.292402, 0.382362, rl_logmax};
// const double unfolding_rl_nominal_binning[] = {rl_absmin,rl_logmin, 0.0261532, 0.0341995, 0.0447214, 0.0584804, 0.0764724, 0.1, 0.130766, 0.170998, 0.223607, 0.292402, 0.382362, rl_logmax, rl_absmax};

const double rl_nominal_binning[]           = {rl_logmin, 0.029907, 0.0447214, 0.066874, 0.1, 0.149535, 0.223607, 0.33437, rl_logmax};
const double unfolding_rl_nominal_binning[] = {rl_absmin, rl_logmin, 0.029907, 0.0447214, 0.066874, 0.1, 0.149535, 0.223607, 0.33437, rl_logmax, rl_absmax};

const int nbin_tau_logbin          = nbin_rl_nominal;
const double tau_nominal_binning[] = {tau_min, 0.68799, 0.94666, 1.30259, 1.79233, 2.46621, 3.39346, 4.66933, 6.4249, 8.84054, 12.1644, 16.738, 23.0311, 31.6904, 43.6053, tau_max};

// Alternative binnings
const int nbin_rl_altlogbin           = 20; 
const int nbin_rl_altlogbin_unfolding = nbin_rl_nominal + 2;

const double rl_altlogbinning[]           = {rl_logmin, 0.0234924, 0.0275946, 0.0324131, 0.0380731, 0.0447214, 0.0525306, 0.0617034, 0.072478, 0.085134, 0.1, 0.117462, 0.137973, 0.162066, 0.190365, 0.223607, 0.262653, 0.308517, 0.36239, 0.42567, rl_logmax};
const double unfolding_rl_altlogbinning[] = {rl_absmin,rl_logmin, 0.0234924, 0.0275946, 0.0324131, 0.0380731, 0.0447214, 0.0525306, 0.0617034, 0.072478, 0.085134, 0.1, 0.117462, 0.137973, 0.162066, 0.190365, 0.223607, 0.262653, 0.308517, 0.36239, 0.42567, rl_logmax, rl_absmax};

const double sl_p_binning[]   = {4., 10., 16., 22., 28., 40., 52., 76., 100., 150., 250., 500., 1000.};
const double ic_p_binning[]   = {4, 5, 7.5, 10, 12.5, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 250, 300, 500, 1000};
const double sl_eta_binning[] = {2.,2.25,2.5,2.75,3.,3.25,3.5,3.75,4.,4.25,4.5};
const int sl_eta_nbins = 10;
const int sl_p_nbins   = 12;
const int ic_p_nbins   = 18;
#endif