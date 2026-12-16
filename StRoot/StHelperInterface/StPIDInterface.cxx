// ------------------------------------------------------------------------
//
// Simple STAR PID Interfacer class 
// Made by R. Hamilton 
// No GenAI tools were used in the making of this file!
//
// Changelog: 

// 
// ------------------------------------------------------------------------


// Header/base class
#include "StPIDInterface.h"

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

// STAR PID classes
#include "StPicoEvent/StPicoBTofPidTraits.h"
#include "StPicoEvent/StPicoBEmcPidTraits.h"

// PicoDST classes 
#include "StPicoDstMaker/StPicoDstMaker.h"
#include "StPicoEvent/StPicoDst.h"
#include "StPicoEvent/StPicoEvent.h"
#include "StPicoEvent/StPicoTrack.h"
#include "StPicoEvent/StPicoBTowHit.h"

// MuDST classes
#include "StMuDSTMaker/COMMON/StMuDst.h"
#include "StMuDSTMaker/COMMON/StMuTrack.h"

// StRefMult classes
#include "StRefMultCorr/StRefMultCorr.h"
#include "StRefMultCorr/CentralityMaker.h"

// Misc STAR classes
#include "StDetectorDbMaker/St_bemcMapC.h"
#include "StEmcUtil/projection/StEmcPosition.h"

// Other misc classes
#include <sstream>

// One can include local classes from other packages, so long as they are in the StRoot directory
// Any code or external packages not implemented in StRoot (https://github.com/star-bnl/star-sw/tree/main/StRoot)
// should be stored in the local StRoot directory, like this class which lives in [analysis_dir]/StRoot/StPIDInterface





// Declare ROOT class impelentation
// StPIDInterface);

// Global pointer to current StPIDInterface
StPIDInterface* gStPIDInterface;

//----------------------------------------------------------------------------------------------------- Constructor
StPIDInterface::StPIDInterface() :
// *--- Default initializations for class variables, defined in the header file StPIDInterface.h
//      These variables can be changed only by interacting with class setters, defined in the header file.
//      Defining these variables here declares them available as external objects to other methods in this file
//      that live outside the class body
        fMaxRapidity(1.0),                            // Maximum (pseudo)rapidity range to accept tracks
        fEMCalMinEnergyThreshold(1.0),               // Threshold to consider EMCal towers for clustering into jets (in GeV)
	fHadCorrCoeff(1.00),                          // Fraction of charged track energy to subtract from EMCal towers
	fCollectPIDHistograms(true),                  // Switch for collecting PID data histograms
	fdEdXMode(1),                                 // Control using regular (1) or corrected (2) dEdX
	fOutputFile(nullptr) {                        // TFile pointer to output file
  // Set global pointer to &this on construction
  gStPIDInterface = this;
  
  std::cout << "Initializing StPIDInterface!" << std::endl;

  // Write zeros to the location of this object in memory,
  // so that it is not initialized with random data that could cause 
  // issues if random data were accessed on accident. 
  // In principle this is in std namespace but current rcf has GNU implementation instead
  memset(memory_zero_begin, 0, memory_zero_end - memory_zero_begin + 1);
  
  // *--------- Misc Initializers
  
  fEmcPosition = new StEmcPosition();
  
  
  // Add together all the unused physical constants in 
  //    StRoot/StarClassLibrary/PhysicalConstants.h
  // so that Helen doesn't laugh at me for having warnings in my compilation
  double appeaseHelen = halfpi + pi2 + hbarc_squared + electron_charge + Bohr_radius + alpha_rcl2 + twopi_mc2_rcl2;
  appeaseHelen = appeaseHelen / 2; // So that appeaseHelen is not itself unused
  

  // Add any initializers that should be run on object creation (i.e. as a constructor)
  fOutputFile = NULL;
}// End StPIDInterface::Constructor

//----------------------------------------------------------------------------------------------------- Deconstructor

// SafeDelete() all pointers initialized with "new" keyword
// because the memory is not erased outside of the relevant scope
//
// SafeDelete() checks that the given pointer is not NULL before deleting it.
StPIDInterface::~StPIDInterface() {
  SafeDelete(fOutputFile);

}// End of StPIDInterface::~StPIDInterface




// Create and store histograms for Primary Vertex reconstruction/quality
void StPIDInterface::BookPIDHistograms() {
  std::cout << "StPIDInterface:INFO  - Booking Particle Identification plots in subdirectory \033[31mPIDInfoPlots\033[39m of output TFile. " << endl;
  
  // Set up TDirectory within the output file
  TDirectory *dirs[2] = {0};
  dirs[0] = TDirectory::CurrentDirectory(); 
  assert(dirs[0]);
  dirs[0]->cd();
  
  // Make subdirectory "PIDInfoPlots" within the parent directory
  if ( !dirs[0]->GetDirectory("PIDInfoPlots") ) dirs[0]->mkdir("PIDInfoPlots");
  dirs[1] = dirs[0]->GetDirectory("PIDInfoPlots"); 
  assert(dirs[1]);
  dirs[1]->cd();
  
  // Set up PID plots in this directory
  
  fWriteList = new TObjArray();
  
  // Strings used to reflect key settings
  char dEdX_modes[2][15] = {"Uncorr","Corr"};
  const int nPID_mode = 9;
  char PID_separated[nPID_mode][15] = {
    "All","Electron","Muon","Pion","Kaon","Proton","Deuteron","Tritium","Helium3"
  };

  // buffer for more robust plot initialization
  char buffer_name[100];
  char buffer_title[150];
  
  // *----------- Histograms for UE/Background information
  
  // Construct log-normal binning for dEdX
  int nbin_momentum = 100;
  double momentum_range[2] = {0.1, 10};
  std::vector<double> momentum_binedge = std::vector<double>();
  double logbinrange[2] = {TMath::Log(momentum_range[0]), TMath::Log(momentum_range[1])};
  double delta_log_binedge = (logbinrange[1] - logbinrange[0]) / nbin_momentum;
  for (int i = 0; i <= nbin_momentum; ++i) momentum_binedge.push_back(TMath::Exp(logbinrange[0] + i * delta_log_binedge));

  for (int iPID = 0; iPID < nPID_mode; ++iPID) {
    // TPC energy loss PID
    std::snprintf(buffer_name, 100, "hTPCdEdX%s%s",dEdX_modes[fdEdXMode - 1],PID_separated[iPID]);
    std::snprintf(buffer_title,150, ";Total Momentum #it{p} [GeV];TPC dE/dX (%s) [KeV/cm];Counts",dEdX_modes[fdEdXMode - 1]);
    fHistTPCdEdX[iPID]        = new TH2D(buffer_name,buffer_title, nbin_momentum, momentum_binedge.data(), 200, 0, 50);
    fWriteList->AddLast(fHistTPCdEdX[iPID]);
    
    // TOF 1/beta PID
    std::snprintf(buffer_name, 100, "hTOFBeta%s",PID_separated[iPID]);
    std::snprintf(buffer_title,150, ";Total Momentum #it{p} [GeV];TOF 1/#beta [A.U.];Counts");
    fHistTOFBeta[iPID]        = new TH2D(buffer_name,buffer_title, nbin_momentum, momentum_binedge.data(), 200, 0, 1.2);
    fWriteList->AddLast(fHistTOFBeta[iPID]);
    
    // TOF mass PID
    std::snprintf(buffer_name, 100, "hTOFMass%s",PID_separated[iPID]);
    std::snprintf(buffer_title,150, ";Total Momentum #it{p} [GeV];TOF Mass m^{2} [GeV^{2}];Counts");
    fHistTOFMass[iPID]        = new TH2D(buffer_name,buffer_title, nbin_momentum, momentum_binedge.data(), 200, 0, 5);
    fWriteList->AddLast(fHistTOFMass[iPID]);
  }// End of species-separated plots

  // Recostructed Pi0 invariant mass
  std::snprintf(buffer_name, 100, "hMassNeutralPion");
  std::snprintf(buffer_title,150, ";#pi^{0} -> #gamma#gamma Invariant Mass #it{m}_{#gamma#gamma} [GeV];Pair Counts");
  fHistMassPiNeutral        = new TH1D(buffer_name,buffer_title, 1000, 0, 1);
  fWriteList->AddLast(fHistMassPiNeutral);
  
  
  // Recostructed Rho+ invariant mass
  std::snprintf(buffer_name, 100, "hMassChargedRho");
  std::snprintf(buffer_title,150, ";#rho^{#pm} -> #pi^{#pm}#pi^{0} Invariant Mass #it{m}_{#pi^{#pm}#gamma#gamma} [GeV];Counts");
  fHistMassRhoCharged       = new TH1D(buffer_name,buffer_title, 1000, 0.3, 1.5);
  fWriteList->AddLast(fHistMassRhoCharged);
  
  // Recostructed Pi0, Rho+ 2D histogram
  std::snprintf(buffer_name, 100, "hMassChargedRhoComposite");
  std::snprintf(buffer_title,150, ";#it{m}_{#gamma#gamma} [GeV];#it{m}_{#pi^{#pm}#gamma#gamma} [GeV];Counts");
  fHistMassRhoChargedComposite = new TH2D(buffer_name,buffer_title, 100, 0.05, 0.35, 100, 0.3, 1.0);
  fWriteList->AddLast(fHistMassRhoChargedComposite);
  
  // Recostructed D0 invariant mass
  std::snprintf(buffer_name, 100, "hMassNeutralD");
  std::snprintf(buffer_title,150, ";D^{0} -> #pi^{#pm}#rho^{#mp} Invariant Mass #it{m}_{#pi^{#pm}#pi^{#mp}#gamma#gamma} [GeV];Counts");
  fHistMassDNeutral         = new TH1D(buffer_name,buffer_title, 1000, 0.5, 3.0);
  fWriteList->AddLast(fHistMassDNeutral);

  // End of PID plot construction
  
  // Return to parent directory
  dirs[0]->cd();
}// End of StPIDInterface::BookPIDHistograms



// Write jet plots to output TDirectory
void StPIDInterface::WritePIDHistograms() {
  TDirectory* holddir = TDirectory::CurrentDirectory();
  
  // Check that the directory exists
  TDirectory* outdir = holddir->GetDirectory("PIDInfoPlots"); 
  assert(outdir);
  outdir->cd();

  // Write TObjects to JetInfoPlots directory
  TObjArrayIter it(fWriteList);
  while (TNamed* data_obj = (TNamed*)it.Next()) {
    data_obj->Write(data_obj->GetName(), TObject::kOverwrite);
  }
  
  // return to base directory
  holddir->cd();
  return;
}



// Set the bad tower list
// For efficiency, the list is converted to a boolean array 
// for rapid access when performing jet clustering
void StPIDInterface::SetBadTowerList(TString file, bool is_SoftID = false) {
  std::string line;
  std::cout << "StPIDInterface:INFO  - Setting EMCal bad tower list. !!!NOTE Input towers are assumed to be indexed from 0 (i.e. NOT SoftID)!!! \033[31m";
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
        std::cout << "\033[33mWarning\033[39m in <StPIDInterface::SetBadTowerList>: Input file contains a tower outside [0,4799]: " << towernumber << std::endl;
        std::cout << " ->This is either due to an error in the file, or towers are not indexed from zero. " << std::endl;
	std::cout << " ->Please check input requested file :: " << file << std::endl;
	continue;
      }// End of error checks
      
      // All errors cleared -- set the bad tower
      fIsBadTower[towernumber - is_SoftID] = true;
    }
  }// End of check for bad run list
  return;
}// End of StPIDInterface::SetBadTowerList



//----------------------------------------------------------------------------------------------------- Class Helper Methods
// Note that the methods here should be definitions of the virtual/forward declared methods
// which are included in the class definition StPIDInterface.h. They can be public or
// private methods; Public methods are accessible to other files while private ones 
// can be passed only between methods internal to the class (i.e. other methods in this file)


// Perform the clustering on a PicoDST event
int StPIDInterface::ReconstructDzeroPico(StPicoDst* picoDst) {
  StPicoEvent* pico_event = picoDst->event();

  // Skip bad PicoDST
  if (!pico_event) return 0;
  
  // Attempting with pi0 daughter, must skip events with no BEMC
  if (picoDst->numberOfBTowHits() == 0) return 0;

  // Setup helpful objects for later
  TVector3 pos_PV = pico_event->primaryVertex();
  StThreeVectorF pos_PV_StFormat = StThreeVectorF(pos_PV[0], pos_PV[1], pos_PV[2]);
  // TODO handle vertex quality, event quality in separate class
  if (pico_event->ranking() < 0) return 0;
  
  
  // *------- Record Barrel EM Cal tower hits along with candidate energy to match to particles later
  // Note that when the BEMC fires, all tower energies are recorded. 
  double mapBEMC_index_energy[4800] = { 0 }; // array of tower energies 
  StThreeVectorF tow_pos[4800];
  //St_bemcMapC* btowMap = St_bemcMapC::instance();
  for (uint32_t i_tower = 0; i_tower < 4800; ++i_tower) {
    StPicoBTowHit* cTower = picoDst->btowHit(i_tower);
    
    // Skip bad towers, whether noted in DST or by external QA
    if (cTower->isBad() ||
        cTower->energy() < 0 ||
        fIsBadTower[i_tower]) continue;
    
    // Skip towers that fail to meet the energy threshold
    if (cTower->energy() < fEMCalMinEnergyThreshold) continue;

    // Mark energy for this tower
    mapBEMC_index_energy[i_tower] = cTower->energy();
    
    // Compute tower coordinates relative to the primary vertex, convert to momentum vector (asserting photon)
    // Note that this class uses tower SoftID (indexed from 1)
    // See: https://www.star.bnl.gov/webdata/dox/html/StEmcPosition_8cxx_source.html#l00480
    // -R
    tow_pos[i_tower] = fEmcPosition->getPosFromVertex(pos_PV_StFormat, i_tower + 1);
  }// End of bTow selection

  

  // *------- Use TPC tracks to perform hadronic correction
  // (Also keep track of kaon, pion candidates)
  
  const uint32_t nTracks_global = pico_event->numberOfGlobalTracks();
  bool* bPID_pion = static_cast<bool*>(std::malloc(sizeof(bool) * nTracks_global));
  bool* bPID_kaon = static_cast<bool*>(std::malloc(sizeof(bool) * nTracks_global));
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
        pTrack->gDCA(pos_PV[0], pos_PV[1], pos_PV[2]) <= 1.0)                  // DCA to PV less than 1cm
      continue;
    
    // *---- Hadronic correction for EMCal Towers
    
    double track_E = TMath::Hypot(0.13957039, pTrack->pPtot());
    
    // Check if the particle is matched to a BEMC tower, and remove 
    // its energy to avoid double counting. We only remove tracks
    // which will be considered in the analysis (i.e. pass all cuts)
    if (pTrack->isBemcMatchedTrack()) {
      int matched_tow_index = pTrack->bemcTowerIndex();
      // Both exact (matched index > 0) and close (index < 0) matched towers are included here, 
      // though this can be changed in principle. 
      // See https://www.star.bnl.gov/webdata/dox/html/classStPicoTrack.html#a89b5a7297850a04b8bdd1cc0620790f8
      // -R
      
      // Subtract the momentum of the hadronic track from the matched tower
      mapBEMC_index_energy[std::abs(matched_tow_index) - 1] -= fHadCorrCoeff * track_E;
      

    }// End of BEMC matching consideration
    
    
    // *---- TOF PID
    
    double betaTof = -1;
    double mTof = -1;
    if (pTrack->isTofTrack()) {
      StPicoBTofPidTraits* btofPid = picoDst->btofPidTraits(pTrack->bTofPidTraitsIndex());
      betaTof = btofPid->btofBeta();
      mTof = std::sqrt(pTrack->pPtot() * pTrack->pPtot()*(1./(betaTof * betaTof) - 1.));

      fHistTOFBeta[0]->Fill(pTrack->pPtot(), betaTof);
      fHistTOFMass[0]->Fill(pTrack->pPtot(), mTof);
    }
    // *---- TPC PID
    
    fHistTPCdEdX[0]->Fill(pTrack->pPtot(), pTrack->dEdx());

    // Check for pion, kaon PID hypotheses
    double dEdX_nsigma[8] = {pTrack->dEdxPull(5.109989461E-04, fdEdXMode, 1), //0 - e
			     pTrack->dEdxPull(0.1056583745, fdEdXMode, 1),    //1 - mu
                             pTrack->dEdxPull(0.139570, fdEdXMode, 1),        //2 - pi
                             pTrack->dEdxPull(0.493677, fdEdXMode, 1),        //3 - K
                             pTrack->dEdxPull(0.938272, fdEdXMode, 1),        //4 - p
                             pTrack->dEdxPull(1.876124, fdEdXMode, 1),        //5 - d
                             pTrack->dEdxPull(2.809432, fdEdXMode, 1),        //6 - t
                             pTrack->dEdxPull(2.809413, fdEdXMode, 2)};       //7 - He3
    double req_nsigma[8] = {1, 1, 2, 2, 2, 2, 2, 2};
    
    for (int iPID = 0; iPID < 8; ++iPID) {
      if (std::fabs(dEdX_nsigma[iPID]) < req_nsigma[iPID]) {
        fHistTPCdEdX[iPID + 1]->Fill(pTrack->pPtot(), pTrack->dEdx());
        
        
	if (iPID == 2) {
	  bPID_pion[i_track] = true;
          
          // Use ToF information if it is available
	  // TODO change from mass cut to 1/beta cut with proper sigma
          if (pTrack->isTofTrack() && std::fabs(mTof - 0.139570) > 0.05) {
	    bPID_pion[i_track] = false;
	  } else {
	    fHistTOFBeta[iPID + 1]->Fill(pTrack->pPtot(), betaTof);
	    fHistTOFMass[iPID + 1]->Fill(pTrack->pPtot(), mTof);
          }
	} else if (iPID == 3) {
	  bPID_kaon[i_track] = true;
          
          // Use ToF information if it is available
	  // TODO change from mass cut to 1/beta cut with proper sigma
          if (pTrack->isTofTrack() && std::fabs(mTof - 0.493677) > 0.20) {
	    bPID_kaon[i_track] = false;
	  } else {
	    fHistTOFBeta[iPID + 1]->Fill(pTrack->pPtot(), betaTof);
	    fHistTOFMass[iPID + 1]->Fill(pTrack->pPtot(), mTof);
	  }
	}
      }// End of PID candidates loop
    }// End TPC PID

  }// End of PicoDst event track loop
  
  
  // Use the hadronic corrected energy to set the position vector magnitude
  for (uint32_t i_tower = 0; i_tower < 4800; ++i_tower)
      tow_pos[i_tower].setMagnitude(mapBEMC_index_energy[i_tower]);
  
  
  // *------- Use the hadronic corrected EMCal energy to reconstruct Pi0 and rho+
  
  for (uint32_t i_tower = 0; i_tower < 4800; ++i_tower) {
    
    // Skip bad towers, whether noted in DST or by external QA
    if (picoDst->btowHit(i_tower)->isBad() ||
        mapBEMC_index_energy[i_tower] < fEMCalMinEnergyThreshold ||
        fIsBadTower[i_tower]) continue;

    for (uint32_t j_tower = 0; j_tower < 4800; ++j_tower) {
      
      // Skip self-correlations
      if (i_tower == j_tower) continue;

      // Skip bad towers, whether noted in DST or by external QA
      if (picoDst->btowHit(j_tower)->isBad() ||
          mapBEMC_index_energy[j_tower] < fEMCalMinEnergyThreshold ||
          fIsBadTower[j_tower]) continue;
      
      // Get pi0 invariant mass, assuming full BEMC energy is a single photon.
      // This results in significant smearing, but since we are aiming to 
      // reconstruct D0 through triple coincidence, it will hopefully be ok. 
      // -R

      double m2_local_pizero = 2 * (mapBEMC_index_energy[i_tower] * mapBEMC_index_energy[j_tower] - 
                                    (tow_pos[i_tower][0] * tow_pos[j_tower][0] + 
                                     tow_pos[i_tower][1] * tow_pos[j_tower][1] + 
                                     tow_pos[i_tower][2] * tow_pos[j_tower][2]) ); 
      double m_local_pizero = std::sqrt(m2_local_pizero);

      // Fill the histogram
      fHistMassPiNeutral->Fill(m_local_pizero);

      // Check if the mass is within the range to pass onto rho meson reconstruction
      if (m2_local_pizero < 0.005 || m2_local_pizero > 0.09) continue;

      // Attempt to match to a charged pion to form a rho meson
      StThreeVectorF momentum_pizero = tow_pos[i_tower] + tow_pos[j_tower];
      double energy_pizero = TMath::Hypot(momentum_pizero.magnitude(), m_local_pizero);
      for (uint32_t i_track = 0; i_track < nTracks_global; i_track++) {
	if (!bPID_pion[i_track]) continue;
	StPicoTrack* pTrack = picoDst->track(i_track);
        
        if (!pTrack) continue;

	double energy_pion = TMath::Hypot(pTrack->pPtot(), 0.139570);
	double m2_local_rho = m2_local_pizero + 0.0194798 + 2*(energy_pizero * energy_pion - 
	                                                       (momentum_pizero[0] * pTrack->pMom()[0] + 
							        momentum_pizero[1] * pTrack->pMom()[1] + 
								momentum_pizero[2] * pTrack->pMom()[2])); 
        double m_local_rho = std::sqrt(m2_local_rho);
	
	// Fill histograms
	fHistMassRhoCharged->Fill(m_local_rho);
        fHistMassRhoChargedComposite->Fill(m_local_pizero, m_local_rho);
      } // End of Rho+ reconstruction

    }// End of bTow selection (j)
  }// End of bTow selection (i)
  
  
  // Find pion candidates for rho+, D0 reconstruction
  
  // Free memory and return
  std::free(bPID_pion);
  std::free(bPID_kaon);
  return 1;
}// End of StPIDInterface::



//----------------------------------------------------------------------------------------------------- End of StPIDInterface.cxx 
