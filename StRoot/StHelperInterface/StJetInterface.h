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
// 
// ------------------------------------------------------------------------

// Compiler flags to avoid recompiling/redefining the classes
#ifndef STAR_StJetInterface_h
#define STAR_StJetInterface_h

#ifdef HLTCA_STANDALONE
#include "RootTypesDef.h"
#else
#include "TObject.h"
#endif

// Other compiler, debug flags


// Classes that should also be recognized in the
// class implentation, but don't need to be included here
// (Part of the weirdness for ROOT ClassDef/ClassImp?)

// ROOT classes
class TNtuple;
class TFile;
class TChain;
class TTree;
class TH1D;
class TH2D;
class TString;

// STAR classes
class StPicoDst;
class StMuDst;
class StEmcPosition;
class StRefMultCorr;

// Static variables used elsewhere in the class 
const double PION_MASS = 0.13957039;

// temp for jet clustering checks
const bool ghost_grid_area = false; // Compute A for rho * A subtraction
const double ghost_pt = 1e-100;
const int nGhost_rap = 100;
const int nGhost_phi = 314;




// ----------------------------------------------------------- Class definition
class StJetInterface : public TObject {
private:
  
  // *----------- BEGIN class variables with bitwise overwrite
  // The pointer to this array points to the location in memory where 
  // the local class variables of this object will be stored. This
  // will be used in the constructor to overwrite these initial values
  // as zero when the object is initialized, in a bitwise manner rather
  // than by iterating over each object which would be tedious.
  //
  // All variables which don't have sensible default definitions should
  // be instantiated within this overwrite window. 
  Char_t memory_zero_begin[1];
  
  // Add class variables here that should be written as zero under the 
  // default constructor, e.g. pointers to objects that may not be used
  // or where it is dangerous to have random data on initialization. 
  // Input data files
  StMuDst*                         	fMuDst; 					// Pointer to MuDST file to read
  StPicoDst*                        	fPicoDst;                          		// Pointer to PicoDST file to read
  StEmcPosition*                        fEmcPosition;                                   // Class for getting certain BEMC info

  // Bad tower trackers
  Bool_t fIsBadTower[4800];
  
  // TObject pointers
  TObjArray* fWriteList;
  
  // Background hists
  TH1D*                                 fBgInfoHistograms[2];                           // Histograms for BG rho and sigma
  // Jet histograms
  TH1D*                                 fJetNConstituentsHist[2];                       // Histograms for jet constituent count
  TH1D*					fJetPtHist[2];                                  // Histograms for jet pT, before/after subtraction
  TH2D*                                 fJetPhiRapHist[2];                              // Histogram for jet eta/phi position, both counts at pT
  TH2D*                                 fJetConstitPhiRapHist[6];                       // Histogram for jet char/neut constituent eta/phi position, both counts and pT
  TH1D*                                 fJetArea;                                       // Histograms for jet area
  TH2D*                                 fJetPtArea;                                     // Jet pT vs. jet area for determination of area cut
  // QA histograms
  TH2D*                                 fInputTrackHist[2];                             // Histograms for track eta/phi that are passed into jet clustering
  TH2D*                                 fEMCalRawEnergy;                                // Total energy in each EMCal tower before hadronic correction
  TH2D*                                 fEMCalHadCorrEnergy;                            // Total energy in each EMCal tower after hadronic correction

  // *----------- END class variables with bitwise overwrite
  Char_t memory_zero_end[1];
  

  // *----------- BEGIN class variables with default initializers
  // Variables which are initialized in the constructor with a default value should be defined here,
  // so that they are not overwritten by zeros in the memory
  
  // Jet settings that take numerical values
  double   fMaxRapidity;             // Maximum (pseudo)rapidity range to accept tracks
  double   fJetRadius;               // Radius of jets in eta-phi space
  double   fJetMinPt;                // Minimum pT of jet to cluster
  double   fGhostArea;               // Area of ghosts in the active grid
  double   fHadCorrCoeff;            // Fraction of charged track energy to subtract from EMCal towers
  double   fEMCalConstituentMass2;   // Value of mass in GeV (squared for efficiency) to use for 4-vector of EMCal tower
  double   fEMCalMinEnergyThreshold; // Threshold to consider EMCal towers for clustering into jets (in GeV)

  // Class behavior flags
  Bool_t   fCollectJetHistograms;    // Control whether the code writes summary histograms
  Bool_t   fClusterEMCalTowers;      // Include EMCal towers in jet clustering, for full jets
  Bool_t   fHadCorrExactTowMatch;    // Include in hadronic correction BEMC towers with exact matches
  Bool_t   fHadCorrCloseTowMatch;    // Include in hadronic correction BEMC towers with close matches

  // In/Output data files/formatting
  TFile*   fOutputFile;
  
public: 
  // Public class variables
  

  // Public class methods -- functions available outside of StJetInterface.cxx
  
  // Jet definitions and setup
  void    SetJetAlgorithm(TString algo);
  void    SetJetRadius(double radius);
  void    SetRecombinationScheme(TString scheme);
  void    SetJetAreaType(TString area);
  void    SetMaxRapidity(double max_rap);
  void    SetGhostArea(double ghost_area);
  virtual void SetBadTowerList(TString file, bool is_SoftID);
  
  // Performing clustering
  int     ClusterPicoJets(StPicoDst* picoDst);
  
  // Constructor
  StJetInterface();
  // Destructor
  virtual       ~StJetInterface();
  // Plotting, QA, debug, memory, etc. utility
  void           BookJetHistograms();
  void           WriteJetHistograms();
  void           PrintJetDefinition();
  // Setters
  void SetFullJets()                            { fClusterEMCalTowers = true; }
  void SetChargedJets()                         { fClusterEMCalTowers = false; }
  void SetClusterEMCalTowers(bool emc)          { fClusterEMCalTowers = emc; }
  void SetJetMinPt(double minpt)                { fJetMinPt = minpt; };
  void SetBTowConstituentMass(double mass)      { fEMCalConstituentMass2 = mass*mass; }
  void SetHadronicCorrectionCoeff(double c)     { fHadCorrCoeff = c; }
  void SetMECalMinEnergyThreshold(double min)   { fEMCalMinEnergyThreshold = min; } 
  void SetCollectJetHistograms(bool fHist)      { fCollectJetHistograms = fHist; }
  void SetOutputFile(TFile* newfile)            { fOutputFile = newfile; }

  // Getters
  TFile* GetOutputFile() 			{ return fOutputFile; }
  
  // Declare ROOT class definition
  ClassDef(StJetInterface,1)
};

#endif // STAR_StJetInterface
