#ifndef ANALYSIS_CONSTANTS_H
#define ANALYSIS_CONSTANTS_H

// Masses [GeV]
const double rho_mass      = 0.77526;  // PDG 2023
const double omega_mass    = 0.78266; // PDG 2023
const double eta_mass      = 0.547862; // PDG 2023
const double etaprime_mass = 0.95778;  // PDG 2023
const double kaonp_mass    = 0.493677; // PDG 2023
const double kaonm_mass    = 0.493677; // PDG 2023
const double kaon_mass     = 0.497611; // PDG 2023
const double pi_mass       = 0.134977;
const double phi_mass      = 1.019455;
const double mass_res      = 0.008; // Mass resolution parameter (see src-resolution)

// Analysis
const int nominal_niter = 4;
const int niter_ct = 1; // if we are separating by polarities then 1 is correct!
const int reg_par_window = 3;

const double jet_pt_zjet_data_avge[]   = {24.6, 38.2, 66.1};
const double jet_pt_bjet_data_avge[]   = {23.4, 35.8, 61.0};

// Visual
const double std_marker_size  = 1.0;
const int    std_marker_style = 8;
const int    std_line_width   = 3;

const int std_marker_style_jet_pt[]  = {42,46,40,45,24,25,27,24,25,27,42,46,40,45,49};
const int corr_marker_style_jet_pt[] = {43,47,41,45,20,21,33,20,21,33,43,47,41,45,49};

const int std_marker_color_jet_pt[]  = {868,797,618,41,46,38,418,861,617,1,8,9};
const int corr_marker_color_jet_pt[] = {868,797,618,41,46,38,418,861,617,1,8,9};

const double text_size_correction_plots = 0.015;

// const double weight_centroids[] = {9.61891e-06, 1.49505e-05, 2.48406e-05, 4.20973e-05, 7.12503e-05, 0.000120488, 0.000203831, 0.000344801, 0.000583278, 0.000985777, 0.00166781, 0.00282574, 0.00481909, 0.00833249, 0.0142497, 0.0240529, 0.0405112, 0.0676239, 0.112693, 0.192377 };

// const double weight_centroids[] = {9.61891e-06, 1.49505e-05, 2.48406e-05, 4.20973e-05, 7.12503e-05, 0.000120488, 0.000203831, 0.000344801, 0.000583278, 0.000985777, 0.00166781, 0.00282574, 0.00481909, 0.00833249, 0.0142497, 0.0240529, 0.0405112, 0.0867035 };

const double weight_centroids[] = {9.61891e-06, 1.52552e-05, 2.51504e-05, 4.21225e-05, 7.12946e-05, 0.000120746, 0.000204077, 0.0003449, 0.0005829, 0.000984273, 0.00166362, 0.00281281, 0.00479751, 0.00839469, 0.0143465, 0.0241344, 0.0405838, 0.0830527 };

const double weight_centroids_whf[] = {0.000167706, 0.000356595, 0.000760049, 0.0016185, 0.00346704, 0.00800962, 0.0176336, 0.0369991, 0.0851005 };

const double weight_centroids_wohf[] = {6.11549e-05, 0.000113287, 0.000186688, 0.000306752, 0.000503743, 0.000829364, 0.00136452, 0.00224403, 0.00370175, 0.00620783, 0.0104933, 0.0172891, 0.0432244 };
#endif