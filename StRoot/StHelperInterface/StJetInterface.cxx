// ------------------------------------------------------------------------
//
// STAR Jet clustering helper class 
// Made by R. Hamilton Aug. 19, 2026 by studing other codes including:
//   * StKFParticleInterface by Yuri Fisyak, Maksym Zyzak, (others?)
//   * This code uses FastJet extensively: https://www.fastjet.fr
// No GenAI tools were used in the making of this file!
//
// Changelog: 
//   - Aug. 20, 2026 : Created StJetInterface class for jet reco handling
//   - Aug. 21, 2026 : Added rho*A subtraction
//   - Aug. 28, 2026 : Added hadronic correction
//   - Dec.  6, 2026 : Implemented EMCal QA bad run/tower lists, improved BEMC handling
// 
// ------------------------------------------------------------------------

// Compiler flags to avoid recompiling/redefining the classes
#ifndef STAR_StJetInterface
#define STAR_StJetInterface

// Header/base class
#include "StJetInterface.h"

// Root classes
#include "TClass.h"
#include "TDirectory.h"
#include "TNtuple.h"
#include "TFile.h"
#include "TChain.h"
#include "TNtuple.h"
#include "TTree.h"
#include "TSystem.h"
#include "TH1D.h"
#include "TH2D.h"

// FastJet classes
#include "fastjet/JetDefinition.hh"
#include "fastjet/PseudoJet.hh"
// Area and Clustering
#include "fastjet/ClusterSequence.hh"
#include "fastjet/ClusterSequenceArea.hh"
#include "fastjet/ClusterSequence1GhostPassiveArea.hh"
#include "fastjet/ClusterSequenceActiveArea.hh"
#include "fastjet/ClusterSequenceActiveAreaExplicitGhosts.hh"
#include "fastjet/ClusterSequencePassiveArea.hh"
#include "fastjet/GhostedAreaSpec.hh"
#include "fastjet/AreaDefinition.hh"
// Background estimation
#include "fastjet/Selector.hh"
#include "fastjet/tools/BackgroundEstimatorBase.hh"
#include "fastjet/tools/JetMedianBackgroundEstimator.hh"
#include "fastjet/tools/Subtractor.hh"

// PicoDST classes 
#include "StPicoDstMaker/StPicoDstMaker.h"
#include "StPicoEvent/StPicoDst.h"
#include "StPicoEvent/StPicoEvent.h"
#include "StPicoEvent/StPicoTrack.h"
#include "StPicoEvent/StPicoBTofPidTraits.h"
#include "StPicoEvent/StPicoBEmcPidTraits.h"
#include "StPicoEvent/StPicoBTowHit.h"

// MuDST classes
#include "StMuDSTMaker/COMMON/StMuDst.h"
#include "StMuDSTMaker/COMMON/StMuTrack.h"

// Misc STAR classes
#include "StDetectorDbMaker/St_bemcMapC.h"
#include "StEmcUtil/projection/StEmcPosition.h"
#include "StRefMultCorr/StRefMultCorr.h"
#include "StRefMultCorr/CentralityMaker.h"

// One can include local classes from other packages, so long as they are in the StRoot directory
// Any code or external packages not implemented in StRoot (https://github.com/star-bnl/star-sw/tree/main/StRoot)
// should be stored in the local StRoot directory, like this class which lives in [analysis_dir]/StRoot/StJetInterface

// Define a user class for info associated with pseudojets
class LocalInfo: public fastjet::PseudoJet::UserInfoBase {
protected:
  int _pdg_id;
  bool _is_charged;
public:
  // Constructor
  LocalInfo(bool charge) {_pdg_id = 0; _is_charged = charge;}           // Default -- Don't have PID
  LocalInfo(int id, bool charge) {_pdg_id = id; _is_charged = charge;}  // Assign charge and PID
  // Getters
  int pdg_id() const {return _pdg_id;}
  bool isCharged() const {return _is_charged;}
  // Setters
  void SetPDG(int id)            { _pdg_id = id; }
  void SetCharge(bool charge)    { _is_charged = charge; }
};



// Declare ROOT class impelentation
// This labels all contents of this file as body for the class.
//
// Must correspond to ClassDef in header class
ClassImp(StJetInterface);

// Global pointer to current StJetInterface
StJetInterface* gStJetInterface;

// Static declarations of jet algo/definition to 
// avoid redefinition on every event
fastjet::JetAlgorithm            gJetAlgorithm;
fastjet::RecombinationScheme     gJetRecombinationScheme;
fastjet::JetDefinition           gJetDefinition;
fastjet::AreaType                gJetAreaType;

// For background/Rho estimation
fastjet::JetDefinition           gBgJetDefinition;

//----------------------------------------------------------------------------------------------------- Constructor
StJetInterface::StJetInterface() :
// *--- Default initializations for class variables, defined in the header file StJetInterface.h
//      These variables can be changed only by interacting with class setters, defined in the header file.
//      Defining these variables here declares them available as external objects to other methods in this file
//      that live outside the class body
        fMaxRapidity(1.0),                            // Maximum (pseudo)rapidity range to accept tracks
	fJetRadius(0.4),                              // Radius of jets in eta-phi space
        fJetMinPt(5.0),                               // Minimum pT of jet to cluster
	fGhostArea(0.01),                             // Area of ghosts in area grid
	fHadCorrCoeff(1.00),                          // Fraction of charged track energy to subtract from EMCal towers
	fEMCalConstituentMass2(0.00),                 // Value of mass in GeV (squared for efficiency) to use for 4-vector of EMCal tower
        fEMCalMinEnergyThreshold(0.2),                // Threshold to consider EMCal towers for clustering into jets (in GeV)
	fCollectJetHistograms(true),                  // Switch for collecting Jet data histograms
	fClusterEMCalTowers(true),                    // Switch for full jet / charged jet clustering
	fHadCorrExactTowMatch(true),                  // Switch for including "exact" BTow matches in hadronic correction
	fHadCorrCloseTowMatch(true),                  // Switch for including "close" BTow matches in hadronic correction
	fOutputFile(nullptr) {                        // TFile pointer to output file
  // Set global pointer to &this on construction
  gStJetInterface = this;
  
  std::cout << "StJetInterface:INFO  - Initializing Jet helper for interfacing FastJet." << endl;

  // Write zeros to the location of this object in memory,
  // so that it is not initialized with random data that could cause 
  // issues if random data were accessed on accident. 
  // In principle this is in std namespace but current rcf has GNU implementation instead
  memset(memory_zero_begin, 0, memory_zero_end - memory_zero_begin + 1);
  
  // *--------- FastJet initializers

  // Add any initializers that should be run on object creation (i.e. as a constructor)
  fOutputFile = gFile;

  // Initialize jet algorithm, definition, area definition
  gJetAlgorithm = fastjet::antikt_algorithm;
  gJetRecombinationScheme = fastjet::E_scheme;
  gJetDefinition = fastjet::JetDefinition(gJetAlgorithm, fJetRadius, gJetRecombinationScheme);
 
  gJetAreaType = fastjet::active_area_explicit_ghosts;

  // Initialize background estimator 
  gBgJetDefinition = fastjet::JetDefinition(fastjet::kt_algorithm, 0.4, fastjet::E_scheme);
  
  // *--------- Misc Initializers
  
  fEmcPosition = new StEmcPosition();
  
  // Add together all the unused physical constants in 
  //    StRoot/StarClassLibrary/PhysicalConstants.h
  // so that Helen doesn't laugh at me for having warnings in my compilation
  double appeaseHelen = halfpi + pi2 + hbarc_squared + electron_charge + Bohr_radius + alpha_rcl2 + twopi_mc2_rcl2;
  appeaseHelen = appeaseHelen / 2; // So that appeaseHelen is not itself unused
  
  
  // *--------- Info print and end of constructor

  std::cout << "StJetInterface:INFO  - Starting FastJet with JetDefinition :: ";
  PrintJetDefinition();
}// End StJetInterface::Constructor



//----------------------------------------------------------------------------------------------------- Deconstructor



// SafeDelete() all pointers initialized with "new" keyword
// because the memory is not erased outside of the relevant scope
//
// SafeDelete() checks that the given pointer is not NULL before deleting it.
StJetInterface::~StJetInterface() {
  SafeDelete(fOutputFile);

}// End of StJetInterface::~StJetInterface



//----------------------------------------------------------------------------------------------------- Plot Setup

// Create and store histograms for Primary Vertex reconstruction/quality
void StJetInterface::BookJetHistograms() {
  std::cout << "StJetInterface:INFO  - Booking Jet plots in subdirectory \033[31mJetInfoPlots\033[39m of output TFile. " << endl;
  
  // Set up TDirectory within the output file
  TDirectory *dirs[2] = {0};
  dirs[0] = TDirectory::CurrentDirectory(); 
  assert(dirs[0]);
  dirs[0]->cd();
  
  // Make subdirectory "JetInfoPlots" within the parent directory
  if ( !dirs[0]->GetDirectory("JetInfoPlots") ) dirs[0]->mkdir("JetInfoPlots");
  dirs[1] = dirs[0]->GetDirectory("JetInfoPlots"); 
  assert(dirs[1]);
  dirs[1]->cd();
  
  // Set up Jet plots in this directory
  fWriteList = new TObjArray();

  // Strings used to reflect key jet settings
  char sChargedFull[2][15] = {"Charged","Full"};

  // 1D Hist
  char buffer_name[100];
  char buffer_title[150];
  
  // *----------- Histograms for UE/Background information


  // Distribution of rho (underlying event median pt / solid angle Area)
  std::snprintf(buffer_name, 100, "hBackgroundRho");
  std::snprintf(buffer_title,150, ";BG Estimate #rho [GeV/cA];Event count");
  fBgInfoHistograms[0]      = new TH1D(buffer_name,buffer_title, 100, 0, 100);
  fWriteList->AddLast(fBgInfoHistograms[0]);

  // Distribution of sigma (underlying event stdev pt / solid angle Area)
  std::snprintf(buffer_name, 100, "hBackgroundSigma");
  std::snprintf(buffer_title,150, ";BG Estimate #sigma [GeV/cA];Event count");
  fBgInfoHistograms[1]      = new TH1D(buffer_name,buffer_title, 50, 0, 25);
  fWriteList->AddLast(fBgInfoHistograms[1]);

  // *----------- Histograms for jet parameters


  // Distribution of jet constituent counts - all constituents
  std::snprintf(buffer_name, 100, "h%sJetAllConstituents",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";Total Constituent Multiplicity;%s jet count",sChargedFull[fClusterEMCalTowers]);
  fJetNConstituentsHist[0]  = new TH1D(buffer_name,buffer_title, 200, 0, 200);
  fWriteList->AddLast(fJetNConstituentsHist[0]);
  
  // Distribution of jet constituent counts - charged constituents
  std::snprintf(buffer_name, 100, "h%sJetConstituents",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";Charged Constituent Multiplicity;%s jet count",sChargedFull[fClusterEMCalTowers]);
  fJetNConstituentsHist[1]  = new TH1D(buffer_name,buffer_title, 100, 0, 100);
  fWriteList->AddLast(fJetNConstituentsHist[1]);
  
  // Raw jet pT distribution
  std::snprintf(buffer_name, 100, "h%sJetPtRaw",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";Raw #it{p}_{T} [GeV/c];%s jet count",sChargedFull[fClusterEMCalTowers]);
  fJetPtHist[0]             = new TH1D(buffer_name,buffer_title, 150, 0, 150); 
  fWriteList->AddLast(fJetPtHist[0]);
  
  // Rho*A corrected jet pT
  std::snprintf(buffer_name, 100, "h%sJetPtRhoA",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#rhoA Corrected jet #it{p}_{T} [GeV/c];%s jet count",sChargedFull[fClusterEMCalTowers]);
  fJetPtHist[1]             = new TH1D(buffer_name,buffer_title, 130, -30, 100); 
  fWriteList->AddLast(fJetPtHist[1]);
  
  // Jet area from ghost clustering
  std::snprintf(buffer_name, 100, "h%sJetArea",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";Jet Area [rad^{2}];%s jet count",sChargedFull[fClusterEMCalTowers]);
  fJetArea                  = new TH1D(buffer_name,buffer_title, 100, 0, TMath::Pi());
  fWriteList->AddLast(fJetArea);
  
  // 2D hist of jet pT vs. Area for determining min area cut
  std::snprintf(buffer_name, 100, "h%sJetPtArea",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#rhoA Corrected jet #it{p}_{T} [GeV/c];Jet Area [rad^{2}];%s jet count",sChargedFull[fClusterEMCalTowers]);
  fJetPtArea                = new TH2D(buffer_name,buffer_title, 100, 0, 100, 100, 0, TMath::Pi());
  fWriteList->AddLast(fJetPtArea);
  
  // *----------- Eta/phi maps for jets


  // 2D hist for jet axis count vs. eta/phi position
  std::snprintf(buffer_name, 100, "h%sJetEtaPhiCounts",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];%s jet count",sChargedFull[fClusterEMCalTowers]);
  fJetPhiRapHist[0]         = new TH2D(buffer_name,buffer_title, 120, -TMath::Pi(), TMath::Pi(), 120, -1.1, 1.1);
  fWriteList->AddLast(fJetPhiRapHist[0]);
  
  // 2D hist for jet transverse momentum vs. eta/phi position
  std::snprintf(buffer_name, 100, "h%sJetEtaPhiPt",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];%s jet #it{p}_{T}",sChargedFull[fClusterEMCalTowers]);
  fJetPhiRapHist[1]         = new TH2D(buffer_name,buffer_title, 120, -TMath::Pi(), TMath::Pi(), 120, -1.1, 1.1);
  fWriteList->AddLast(fJetPhiRapHist[1]);
  
  // *----------- Eta/phi maps for jet constituents


  // 2D hist for jet constituent eta/phi position (All constituents)
  std::snprintf(buffer_name, 100, "h%sJetConstitAllEtaPhiCounts",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];%s jet constituent count (All constituents)",sChargedFull[fClusterEMCalTowers]);
  fJetConstitPhiRapHist[0]  = new TH2D(buffer_name,buffer_title, 120, -TMath::Pi(), TMath::Pi(), 44, -1.1, 1.1);
  fWriteList->AddLast(fJetConstitPhiRapHist[0]);
  
  // 2D hist for jet constituent eta/phi position (All constituents)
  std::snprintf(buffer_name, 100, "h%sJetConstitAllEtaPhiPt",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];%s jet constituent #it{p}_{T} (All constituents)",sChargedFull[fClusterEMCalTowers]);
  fJetConstitPhiRapHist[3]  = new TH2D(buffer_name,buffer_title, 120, -TMath::Pi(), TMath::Pi(), 44, -1.1, 1.1);
  fWriteList->AddLast(fJetConstitPhiRapHist[3]);
  
  // 2D hist for jet constituent eta/phi position (charged constituents)
  std::snprintf(buffer_name, 100, "h%sJetConstitChargedEtaPhiCounts",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];%s jet constituent count (Tracks only)",sChargedFull[fClusterEMCalTowers]);
  fJetConstitPhiRapHist[1]  = new TH2D(buffer_name,buffer_title, 120, -TMath::Pi(), TMath::Pi(), 120, -1.1, 1.1);
  fWriteList->AddLast(fJetConstitPhiRapHist[1]);
  
  // 2D hist for jet constituent eta/phi position (charged constituents)
  std::snprintf(buffer_name, 100, "h%sJetConstitChargedEtaPhiPt",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];%s jet constituent #it{p}_{T} (Tracks only)",sChargedFull[fClusterEMCalTowers]);
  fJetConstitPhiRapHist[4]  = new TH2D(buffer_name,buffer_title, 120, -TMath::Pi(), TMath::Pi(), 120, -1.1, 1.1);
  fWriteList->AddLast(fJetConstitPhiRapHist[4]);
  
  // 2D hist for jet constituent eta/phi position (EMCal towers)
  // Note that these are smeared relative to the true EMCal position since 
  // the tower azimuth/pseudorapidity are computed relative to the collision vertex
  std::snprintf(buffer_name, 100, "h%sJetConstitNeutralEtaPhiCounts",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];%s jet constituent count (EMCal towers only)",sChargedFull[fClusterEMCalTowers]);
  fJetConstitPhiRapHist[2]  = new TH2D(buffer_name,buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fJetConstitPhiRapHist[2]);
  
  // 2D hist for jet constituent eta/phi position (EMCal towers)
  // Note that these are smeared relative to the true EMCal position since 
  // the tower azimuth/pseudorapidity are computed relative to the collision vertex
  std::snprintf(buffer_name, 100, "h%sJetConstitNeutralEtaPhiEt",sChargedFull[fClusterEMCalTowers]);
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];%s jet constituent E_{T} (EMCal towers only)",sChargedFull[fClusterEMCalTowers]);
  fJetConstitPhiRapHist[5]  = new TH2D(buffer_name,buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fJetConstitPhiRapHist[5]);
  
  // *----------- Histograms for QA / helpful checks

  // Histograms for track eta/phi counts that are passed into jet clustering
  std::snprintf(buffer_name, 100, "hInputTrackHistCounts");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Jet Clustering Input Track Counts");
  fInputTrackHist[0]        = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 120, -1.0, 1.0);
  fWriteList->AddLast(fInputTrackHist[0]);

  // Histograms for track eta/phi pT that are passed into jet clustering
  std::snprintf(buffer_name, 100, "hInputTrackPt");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Jet Clustering Input Track #it{p}_{T}");
  fInputTrackHist[1]        = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 120, -1.0, 1.0);
  fWriteList->AddLast(fInputTrackHist[1]);

  // Total energy in each EMCal tower before hadronic correction
  std::snprintf(buffer_name, 100, "hEMCalRawEnergy");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Total Raw EMCal energy");
  fEMCalRawEnergy           = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fEMCalRawEnergy);
  
  // Total energy in each EMCal tower after hadronic correction
  std::snprintf(buffer_name, 100, "hEMCalHadCorrEnergy");
  std::snprintf(buffer_title,150, ";#phi [rad];#eta [rad];Total Hadronic Corrected EMCal energy");
  fEMCalHadCorrEnergy       = new TH2D(buffer_name, buffer_title, 120, -TMath::Pi(), TMath::Pi(), 40, -1.0, 1.0);
  fWriteList->AddLast(fEMCalHadCorrEnergy);
  // End of Jet plot construction
  


  // Return to parent directory
  dirs[0]->cd();
  return;
}// End of StJetInterface::BookJetHistograms



// Write jet plots to output TDirectory
void StJetInterface::WriteJetHistograms() {
  TDirectory* holddir = TDirectory::CurrentDirectory();
  
  // Check that the directory exists
  //if ( !holddir->GetDirectory("JetInfoPlots") ) holddir->mkdir("JetInfoPlots");
  TDirectory* outdir = holddir->GetDirectory("JetInfoPlots"); 
  assert(outdir);
  outdir->cd();

  // Write TObjects to JetInfoPlots directory
  TObjArrayIter it(fWriteList);
  while (TNamed* data_obj = (TNamed*)it.Next()) {
    data_obj->Write(data_obj->GetName(), TObject::kOverwrite);
  }
  
  // return to base directory
  holddir->cd();
  std::cout << "Test debug, in StJetInterface::WriteJetHistograms." << std::endl;
  return;
}


//----------------------------------------------------------------------------------------------------- Setters, Getters and FastJet Interfacing



// Define the algorithm for jet clustering
// For more details on the options, see
//   https://fastjet.fr/repo/fastjet-doc-3.5.1.pdf
//   https://fastjet.fr/repo/doxygen-3.5.1/namespacefastjet.html#a46fcc48dcb00a10557d773e328153bcb
// -R
void StJetInterface::SetJetAlgorithm(TString algo) {
  algo.ToLower(); 
  if (algo.Contains("anti") && algo.Contains("kt"))     
    gJetAlgorithm = fastjet::antikt_algorithm;
  else if (algo.Contains("gen") && algo.Contains("kt"))
    gJetAlgorithm = fastjet::genkt_algorithm;
  else if (algo.Contains("ee") && algo.Contains("gen")) 
    gJetAlgorithm = fastjet::ee_genkt_algorithm;
  else if (algo.Contains("ee") && algo.Contains("kt")) 
    gJetAlgorithm = fastjet::ee_kt_algorithm;
  else if (algo.Contains("kt"))
    gJetAlgorithm = fastjet::kt_algorithm;
  else if (algo.Contains("cambridge") || algo.Contains("aachen") || algo.Contains("ca"))
    gJetAlgorithm = fastjet::cambridge_algorithm;
  else if (algo.Contains("plugin"))    
    gJetAlgorithm = fastjet::plugin_algorithm;
  else {
    std::cout << "\033[31mWarning\033[39m:: Unrecognized jet algorithm " << algo << "! Check inputs." << std::endl;
    return;
  } 
  
  // Re-initialize jet algorithm, definition
  gJetDefinition = fastjet::JetDefinition(gJetAlgorithm, fJetRadius, gJetRecombinationScheme);
  std::cout << "StJetInterface:INFO  - Modified jet algorithm, current JetDefinition :: ";
  PrintJetDefinition();
  
  return;
}// End of StJetInterface::SetJetAlgorithm



// Set the jet radius, in eta-phi space
void StJetInterface::SetJetRadius(double radius) {
  fJetRadius = radius;
  
  // Re-initialize jet algorithm, definition
  gJetDefinition = fastjet::JetDefinition(gJetAlgorithm, fJetRadius, gJetRecombinationScheme);
  std::cout << "StJetInterface:INFO  - Modified jet radius, current JetDefinition :: ";
  PrintJetDefinition();

  return;
}// End of StJetInterface::SetJetRadius



// Set the recombination scheme, the variable 
// through which particles are merged in clustering
void StJetInterface::SetRecombinationScheme(TString scheme) {
  scheme.ToLower();
  if (scheme.Contains("external"))
    gJetRecombinationScheme = fastjet::external_scheme; 
  else if (scheme.Contains("bipt2"))
    gJetRecombinationScheme = fastjet::BIpt2_scheme; 
  else if (scheme.Contains("bipt"))
    gJetRecombinationScheme = fastjet::BIpt_scheme; 
  else if (scheme.Contains("pt2"))
    gJetRecombinationScheme = fastjet::pt2_scheme; 
  else if (scheme.Contains("pt"))
    gJetRecombinationScheme = fastjet::pt_scheme; 
  else if (scheme.Contains("et2"))
    gJetRecombinationScheme = fastjet::Et2_scheme; 
  else if (scheme.Contains("et"))
    gJetRecombinationScheme = fastjet::Et_scheme; 
  else if (scheme.Contains("e"))
    gJetRecombinationScheme = fastjet::E_scheme; 
  else {
    std::cout << "\033[31mWarning\033[39m:: Unrecognized recombination scheme " << scheme << "! Check inputs." << std::endl;
    return;
  }// End of setting recombination scheme

  // Re-initialize jet algorithm, definition
  gJetDefinition = fastjet::JetDefinition(gJetAlgorithm, fJetRadius, gJetRecombinationScheme);
  std::cout << "StJetInterface:INFO  - Modified jet radius, current JetDefinition :: ";
  PrintJetDefinition();
  
  return;
}// End of StJetInterface::SetRecombinationScheme



// Set the jet area type
// Helpful documentation :: 
//     https://fastjet.fr/repo/fastjet-doc-3.5.1.pdf
//     https://fastjet.fr/repo/doxygen-3.5.1/namespacefastjet.html#a89eb2ee22a1eaa58768a38be0bf77b45
// -R
void StJetInterface::SetJetAreaType(TString area) {
  area.ToLower();
  if (area.Contains("active") && area.Contains("explicit")) 
    gJetAreaType = fastjet::active_area_explicit_ghosts;
  else if (area.Contains("active")) 
    gJetAreaType = fastjet::active_area; 
  else if (area.Contains("passive") && area.Contains("one")) 
    gJetAreaType = fastjet::one_ghost_passive_area; 
  else if (area.Contains("passive")) 
    gJetAreaType = fastjet::passive_area;
  else {
    std::cout << "\033[31mWarning\033[39m:: Unrecognized jet area type " << area << "! Check inputs." << std::endl;
    return;
  }// End of setting area type

  // Re-initialize jet area
  std::cout << "StJetInterface:INFO  - Modified jet area type, current JetDefinition :: ";
  PrintJetDefinition(); 

  return;
}// End of StJetInterface::SetJetAreaType



// Set the rapidity maximum acceptance of the detector
// This requires a modification of the AreaDefinition
//    https://fastjet.fr/repo/doxygen-3.5.1/classfastjet_1_1GhostedAreaSpec.html#adbb378c9a5916085df61c23b65ab68df
void StJetInterface::SetMaxRapidity(double max_rap) {
  fMaxRapidity = max_rap;
  
  std::cout << "StJetInterface:INFO  - Modified max rapidity, current JetDefinition :: ";
  PrintJetDefinition(); 
  
  return;
}// End of StJetInterface::SetMaxRapidity



// Set the requested eta-phi area occupied by ghosts
// This requires a modification of the AreaDefinition
//    https://fastjet.fr/repo/doxygen-3.5.1/classfastjet_1_1GhostedAreaSpec.html#adbb378c9a5916085df61c23b65ab68df
void StJetInterface::SetGhostArea(double ghost_area) {
  fGhostArea = ghost_area;
  
  std::cout << "StJetInterface:INFO  - Modified ghost area, current JetDefinition :: ";
  PrintJetDefinition(); 
  
  return;
}// End of StJetInterface::SetGhostArea


// Print the current jet definition in legible terms
void StJetInterface::PrintJetDefinition() {
  std::cout << "{ ";
  switch (gJetDefinition.jet_algorithm()) {
    case (fastjet::antikt_algorithm):                  std::cout << "anti-kt";               break;
    case (fastjet::kt_algorithm):                      std::cout << "kt";                    break;
    case (fastjet::genkt_algorithm):                   std::cout << "gen-kt";                break;
    case (fastjet::cambridge_algorithm):               std::cout << "Camb/Aach";             break;
    case (fastjet::ee_kt_algorithm):                   std::cout << "e+e- kt";               break;
    case (fastjet::ee_genkt_algorithm):                std::cout << "e+e- gen-kt";           break;
    case (fastjet::plugin_algorithm):                  std::cout << "plugin";                break;
    case (fastjet::cambridge_for_passive_algorithm):   std::cout << "Camb/Aach (passive)";   break;
    case (fastjet::genkt_for_passive_algorithm ):      std::cout << "gen-kt (passive)";      break;
    default:                                           std::cout << "undefined";             break;
  }// End of jet algorithm
  
  std::cout << ", R = " << fJetRadius << ", ";

  switch (gJetDefinition.recombination_scheme()) {
    case (fastjet::E_scheme):              std::cout << "E-scheme";         break;
    case (fastjet::pt_scheme):             std::cout << "pt-scheme";        break;
    case (fastjet::pt2_scheme):            std::cout << "pt2-scheme";       break;
    case (fastjet::Et_scheme):             std::cout << "Et-scheme";        break;
    case (fastjet::Et2_scheme):            std::cout << "Et2-scheme";       break;
    case (fastjet::BIpt_scheme):           std::cout << "BIpt-scheme";      break;
    case (fastjet::BIpt2_scheme):          std::cout << "BIpt2-scheme";     break;
    case (fastjet::external_scheme):       std::cout << "external-scheme";  break;
    default:                               std::cout << "unknown scheme";   break;
  }// End of recombination scheme
  
  std::cout << "; Area [ ";
  
  switch (gJetAreaType) {
    case (fastjet::active_area):                       std::cout << "Active(grid), ";        break;
    case (fastjet::passive_area):                      std::cout << "Passive(random), ";     break;
    case (fastjet::active_area_explicit_ghosts):       std::cout << "explicit active, ";     break;
    case (fastjet::one_ghost_passive_area):            std::cout << "one-ghost passive, ";   break;
    default:                                           std::cout << "undefined";             break;
  }
  
  std::cout << "ghosts to y = " << fMaxRapidity;
  std::cout << ", ghost area = " << fGhostArea;
  
  std::cout << " ] }" << std::endl;
  return;
}// End of StJetInterface::PrintJetDefinition



// Set the bad tower list
// For efficiency, the list is converted to a boolean array 
// for rapid access when performing jet clustering
void StJetInterface::SetBadTowerList(TString file, bool is_SoftID = false) {
  std::string line;
  std::cout << "StJetInterface:INFO  - Setting EMCal bad tower list. !!!NOTE Input towers are assumed to be indexed from 0 (i.e. NOT SoftID)!!! \033[31m";
  std::cout << file << "\033[39m." << std::endl;
  
  std::ifstream badtowerfile(file.Data());
  
  while (std::getline(badtowerfile, line)) {
    if (line[0] == '#') continue; // comments
    
    // Handle both comma deliniated and '\n' delineated lists
    std::stringstream linestream(line);
    std::string entry;
    while (std::getline(linestream,entry,',')) {
      // Attempt to get a valid number from the stream
      uint32_t towernumber;
      try {
        towernumber = std::stoi(entry);
      } catch (std::invalid_argument const& error) {
         continue;
      } catch (std::out_of_range const& error) {
         continue;
      } if (towernumber < 0 || towernumber >= 4800) {
        std::cout << "\033[33mWarning\033[39m in <StJetInterface::SetBadTowerList>: Input file contains a tower outside [0,4799]: " << towernumber << std::endl;
        std::cout << " ->This is either due to an error in the file, or towers are not indexed from zero. " << std::endl;
	std::cout << " ->Please check input requested file :: " << file << std::endl;
	continue;
      }// End of error checks
      
      // All errors cleared -- set the bad tower
      fIsBadTower[towernumber - is_SoftID] = true;
    }
  }// End of check for bad run list
  return;
}// End of StJetInterface::SetBadTowerList


//----------------------------------------------------------------------------------------------------- Jet Clustering



// Perform the clustering on a PicoDST event
int StJetInterface::ClusterPicoJets(StPicoDst* picoDst) {
  StPicoEvent* pico_event = picoDst->event();

  // Skip bad PicoDST
  if (!pico_event) return 0;
  
  // If clustering EMCal (full jet), skip events with no BEMC
  if (fClusterEMCalTowers && picoDst->numberOfBTowHits() == 0) return 0;

  // Setup helpful objects for later
  TVector3 pos_PV = pico_event->primaryVertex();
  St_bemcMapC* btowMap = St_bemcMapC::instance();
  
 
  // TODO handle vertex quality, event quality in separate class
  //if (pico_event->ranking() < 0) return 0;
  

  // *------- Record Barrel EM Cal tower hits along with candidate energy to match to particles later
  // Note that when the BEMC fires, all tower energies are recorded. 
  double mapBEMC_index_energy[4800] = { 0 }; // array of tower energies 
  if (fClusterEMCalTowers) for (uint32_t i_tower = 0; i_tower < 4800; ++i_tower) {
    StPicoBTowHit* cTower = picoDst->btowHit(i_tower);
    
    // Skip bad towers, whether noted in DST or by external QA
    if (cTower->isBad() ||
        cTower->energy() < 0 ||
        fIsBadTower[i_tower]) continue;
    

    // Mark raw tower energy for QA plots
    if (fCollectJetHistograms) {
      double phi = btowMap->phi(i_tower);
      double eta = btowMap->eta(i_tower);
      fEMCalRawEnergy->Fill(phi, eta, cTower->energy());
    }
    
    // Skip towers that fail to meet the energy threshold
    if (cTower->energy() < fEMCalMinEnergyThreshold) continue;

    // Mark energy for this tower
    mapBEMC_index_energy[i_tower] = cTower->energy();
  }// End of bTow selection

  
  // *------- Add TPC Tracks to clustering list

  uint32_t nTracks_global = pico_event->numberOfGlobalTracks();
  //uint32_t nTracks_primary = picoDst->numberOfPrimaryTracks();
  
  // Add tracks to stable particle vector
  std::vector<fastjet::PseudoJet> stable_particles;
  for (uint32_t i_track = 0; i_track < nTracks_global; i_track++) {
    StPicoTrack* pTrack = picoDst->track(i_track);
    
    if (!pTrack) continue;

    // Track quality cuts :: 
    // TODO move track cuts to separate interface
    if (!pTrack->isPrimary() ||                                                // Primary tracks
        pTrack->pPt() <= 0.2 ||                                                // Track pT must be at least 0.2 GeV
        pTrack->pPt() >= 30. ||                                                // Track pT must be at most 30 GeV
        std::abs(pTrack->nHitsFit()) <= 15 ||                                  // Must have 15 hits in TPC or other trackers
        std::abs(static_cast<float>(pTrack->nHitsFit())/
	                            pTrack->nHitsMax()) <= 0.52 ||             // Must have 52% of possible hits
        //(pTrack->charge() == 1 && pTrack->sDCA )
	pTrack->gDCA(pos_PV[0], pos_PV[1], pos_PV[2]) < 1.0)                  // DCA to PV less than 1cm
      continue;
    
    fastjet::PseudoJet jTrack(pTrack->pMom()[0], 
                              pTrack->pMom()[1],
                              pTrack->pMom()[2],
			      TMath::Hypot(PION_MASS, pTrack->pPtot()) );
    jTrack.set_user_info(new LocalInfo(true)); // Flag TPC tracks as charged, unknown PID
    
    // Check that the pseudorapidity of the track is in bounds
    if (std::fabs(jTrack.pseudorapidity()) >= fMaxRapidity) continue;
    
    // Add to FastJet vector
    stable_particles.push_back(jTrack);
    if (fCollectJetHistograms) {
      fInputTrackHist[0]->Fill(jTrack.phi_std(), jTrack.pseudorapidity());
      fInputTrackHist[1]->Fill(jTrack.phi_std(), jTrack.pseudorapidity(), jTrack.pt());
    }

    // Continue to next loop if not considering full jets
    if (!fClusterEMCalTowers) continue;
    
    // Check if the particle is matched to a BEMC tower, and remove 
    // its energy to avoid double counting. We only remove tracks
    // which will be considered in the analysis (i.e. pass all cuts)
    if (pTrack->isBemcMatchedTrack()) {
      int matched_tow_index = pTrack->bemcTowerIndex();
      // Include towers if they are exact/close matches as specified in the class
      // See https://www.star.bnl.gov/webdata/dox/html/classStPicoTrack.html#a89b5a7297850a04b8bdd1cc0620790f8
      // -R
      if (!fHadCorrExactTowMatch && matched_tow_index > 0) continue;
      if (!fHadCorrCloseTowMatch && matched_tow_index < 0) continue;
      
      // Subtract the momentum of the hadronic track from the matched tower
      mapBEMC_index_energy[std::abs(matched_tow_index) - 1] -= fHadCorrCoeff * jTrack.E();

    }// End of BEMC matching consideration
  }// End of PicoDst event track loop
  

  // Include hadronic-corrected BEMC towers in the clustering if desired
  if (fClusterEMCalTowers) {
    //StEmcPosition BEMC_interface();
    for (uint32_t i_tower = 0; i_tower < 4800; ++i_tower) {
      
      // Skip negative energy (oversubtracted in hadronic correction)
      // and/or any towers declared as bad by external QA
      if (fIsBadTower[i_tower] || 
          mapBEMC_index_energy[i_tower] <= 0.0) continue;
      
      // Add the tower to the list of stable objects for clustering
      // The mass for EMCal towers is nominally 0 for photons
      // but can be set as a class variable. -R
      double pnorm = mapBEMC_index_energy[i_tower]; // Energy
      if (fEMCalConstituentMass2 != 0.0) 
        pnorm = std::sqrt(TMath::Max(0.0, pnorm*pnorm - fEMCalConstituentMass2));
      
      // Note that StEmcPosition for some reason expects towers indexed from 1 instead of 0.
      StThreeVectorF emcal_pos = fEmcPosition->getPosFromVertex(StThreeVectorF(pos_PV[0],pos_PV[1],pos_PV[2]), i_tower + 1); 
      
      // Convert to FastJet PseudoJet 4-vector and add to cluster list
      double emcal_pos_norm = emcal_pos.mag();
      fastjet::PseudoJet emcal_hit(emcal_pos[0] * pnorm / emcal_pos_norm,
                                   emcal_pos[1] * pnorm / emcal_pos_norm,
                                   emcal_pos[2] * pnorm / emcal_pos_norm,
			           mapBEMC_index_energy[i_tower]);
      // Flag EMCal hit as unknown charged PID
      // Note that the handling of memory is done internally to FastJet
      // via shared pointers, reassigning the ownership to the parent PseudoJet.
      // See Appendix B of the FastJet manual for more details on this. -R
      emcal_hit.set_user_info(new LocalInfo(false)); 
      stable_particles.push_back(emcal_hit);
      
      // Mark energy histograms for QA
      if (fCollectJetHistograms) {
        double phi = btowMap->phi(i_tower);
        double eta = btowMap->eta(i_tower); 
        fEMCalHadCorrEnergy->Fill(phi, eta, mapBEMC_index_energy[i_tower]);
      }
    }// End of map iterator on corrected BEMC towers
  }// End of check for EMCal clustering

  // Perform the clustering
  fastjet::ClusterSequenceArea cluster_area(stable_particles, 
                                            gJetDefinition, 
                                            fastjet::AreaDefinition(gJetAreaType, 
					                            fastjet::GhostedAreaSpec(fMaxRapidity, 1, fGhostArea)));
  std::vector<fastjet::PseudoJet> raw_jets = cluster_area.inclusive_jets(fJetMinPt);
  // End of jet clustering

  // Perform rho background esimtation
  fastjet::ClusterSequenceArea cluster_bg(stable_particles, 
                                          gBgJetDefinition, 
			                  fastjet::AreaDefinition(fastjet::active_area_explicit_ghosts,        
				                                  fastjet::GhostedAreaSpec(fMaxRapidity, 1, fGhostArea)));
  fastjet::Selector bg_selector = (fastjet::SelectorAbsEtaMax(fMaxRapidity) && 
                                   (!fastjet::SelectorNHardest(2)));
  fastjet::JetMedianBackgroundEstimator bg_estimator(bg_selector,
                                                     cluster_bg);
  
  // Tabulate BG results
  double bg_rho = bg_estimator.rho();
  fBgInfoHistograms[0]->Fill(bg_rho);
  double bg_sig = bg_estimator.sigma();
  fBgInfoHistograms[1]->Fill(bg_sig);
  
  // Complete the rho * A background pT contribution subtraction
  fastjet::Subtractor subtractor(&bg_estimator);
  std::vector<fastjet::PseudoJet> subtracted_jets = subtractor(raw_jets);
  
  
  
  // Store observables from the resulting jets
  for (uint32_t i = 0; i < subtracted_jets.size(); ++i) {
    fastjet::PseudoJet jet = subtracted_jets[i];
    if (std::fabs(jet.eta()) >= fMaxRapidity - fJetRadius) continue; 
    
    // Tabulate constituents with room for additional cuts
    int jet_nconstituents = 0;
    int jet_charged_nconstituents = 0;
    for (fastjet::PseudoJet c : jet.constituents()) {
      
      // Not a ghost
      if (c.pt() < 1e-50) continue;
      

      // Tally total constituents (including EMCal towers)
      // and also charged-only consituents
      ++jet_nconstituents;
      if (c.has_user_info() && !c.user_info<LocalInfo>().isCharged()) ++jet_charged_nconstituents;

      // Save histograms on jet constituent info if desired
      if (fCollectJetHistograms) {
        fJetConstitPhiRapHist[0]->Fill(c.phi_std(), c.pseudorapidity());
        fJetConstitPhiRapHist[3]->Fill(c.phi_std(), c.pseudorapidity(), c.pt());
        
        if (c.has_user_info() && !c.user_info<LocalInfo>().isCharged()) {
          // Neutral only (EMCal towers)
	  // Note there is a smearing effect due to the 
	  // computation of eta relative to the collision vertex.
	  fJetConstitPhiRapHist[2]->Fill(c.phi_std(), c.pseudorapidity());
          fJetConstitPhiRapHist[5]->Fill(c.phi_std(), c.pseudorapidity(), c.pt());
        } else {
          // Charged only (TPC tracks)
	  fJetConstitPhiRapHist[1]->Fill(c.phi_std(), c.pseudorapidity());
          fJetConstitPhiRapHist[4]->Fill(c.phi_std(), c.pseudorapidity(), c.pt());
        }
      }// End of constituent histograms
    }// End of constituent loop
    
    // populate histograms
    if (fCollectJetHistograms) {
      fJetPtHist[1]->Fill(jet.pt());
      fJetArea->Fill(jet.area());
      fJetPtArea->Fill(jet.pt(), jet.area());
      
      fJetNConstituentsHist[0]->Fill(jet_nconstituents);
      fJetNConstituentsHist[1]->Fill(jet_charged_nconstituents);
      fJetPhiRapHist[0]->Fill(jet.phi_std(), jet.pseudorapidity());
      fJetPhiRapHist[1]->Fill(jet.phi_std(), jet.pseudorapidity(), jet.pt());
    }// End of hist fill

    // Tabulate any information for raw jets if desired
    if (i >= raw_jets.size()) continue;
    fJetPtHist[0]->Fill(raw_jets[i].pt());
  }// End of jet loop
  
  
  return 0;
}// End of StJetInterface::ClusterPicoJets



//----------------------------------------------------------------------------------------------------- End of StJetInterface.cxx 

#endif // STAR_StJetInterface
