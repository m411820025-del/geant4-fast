//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
/// \file B1EventAction.cc
/// \brief Implementation of the B1EventAction class

#include "B1EventAction.hh"
#include "B1Hit.hh"
#include "B1RunAction.hh"
#include "G4Event.hh"
#include "G4SDManager.hh"
#include "g4root.hh"
#include "G4RunManager.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

B1EventAction::B1EventAction()
: G4UserEventAction(),
  fCollID_A(-1) // 初始化为 -1，表示尚未获取
{}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

B1EventAction::~B1EventAction()
{}

void B1EventAction::BeginOfEventAction(const G4Event* event)
{}

void B1EventAction::EndOfEventAction(const G4Event* event) {
  auto hce = event->GetHCofThisEvent();
  if (!hce) return;

  auto sdMan = G4SDManager::GetSDMpointer();
  // 第一次执行时获取 ID
  if (fCollID_A < 0) fCollID_A = sdMan->GetCollectionID("HitsColl_A");

  auto hcA = static_cast<B1HitsCollection*>(hce->GetHC(fCollID_A));

  G4double edepA = 0., timeA = 0., weightA = 0.;

  if (hcA && hcA->entries() > 0) {
      edepA = (*hcA)[0]->GetEdep();
      timeA = (*hcA)[0]->GetTime();
      weightA = (*hcA)[0]->GetWeight();
  }

  auto analysisManager = G4AnalysisManager::Instance();
  // --- 1. 记录体积 A 的能谱 ---
  if (edepA > 0) {
      // 假设我们在 RunAction 中创建了 ID 为 0 的直方图 (H1)
      analysisManager->FillH1(0, edepA, weightA);
      analysisManager->FillH1(1, edepA, 1.0); 
  }
}