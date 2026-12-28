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
/// \file B1SensitiveDetector.cc
/// \brief Implementation of the B1SensitiveDetector class

#include "B1SensitiveDetector.hh"
#include "G4HCofThisEvent.hh"
#include "G4Step.hh"
#include "G4SDManager.hh"

B1SensitiveDetector::B1SensitiveDetector(const G4String& name, const G4String& hitsCollectionName)
    : G4VSensitiveDetector(name) {
    // 注册 HitsCollection 的名字
    collectionName.insert(hitsCollectionName);
}

// 在每个 Event 开始时调用
void B1SensitiveDetector::Initialize(G4HCofThisEvent* hce) {
    // 实例化 HitsCollection
    fHitsCollection = new B1HitsCollection(SensitiveDetectorName, collectionName[0]);

    // 获取 Collection ID 并将其加入当前 Event 的容器中
    if (fHCID < 0) {
        fHCID = G4SDManager::GetSDMpointer()->GetCollectionID(collectionName[0]);
    }
    hce->AddHitsCollection(fHCID, fHitsCollection);
}

// 核心逻辑：粒子在敏感体积内每走一步，就调用一次！
G4bool B1SensitiveDetector::ProcessHits(G4Step* step, G4TouchableHistory*) {
    // 获取这一步的能量沉积
    G4double edep = step->GetTotalEnergyDeposit();
    // 如果没有能量沉积，直接跳过，节省资源
    if (edep <= 0.) return false;

    // 获取当前粒子的权重（它继承自初级粒子的偏倚权重）
    G4double weight = step->GetTrack()->GetWeight();

    // 获取当前 Step 的全局时间（相对于射束发射的时间）
    G4double time = step->GetPreStepPoint()->GetGlobalTime();

    // 集合中没有Hit则新建一个Hit
    if (fHitsCollection->entries() == 0) {
      B1Hit* newHit = new B1Hit();
      newHit->AddEdep(edep);
      newHit->SetTime(time);
      newHit->SetWeight(weight);
      fHitsCollection->insert(newHit);
    }
    // 集合中已经有Hit则把能量累加到一个Hit中
    else  {
      // 始终累加到第 0 个元素中
      (*fHitsCollection)[0]->AddEdep(edep);
      (*fHitsCollection)[0]->SetTime(time);
      (*fHitsCollection)[0]->SetWeight(weight);
    }

    return true;
}

// 在每个 Event 结束时调用（可选，用于调试或打印输出）
void B1SensitiveDetector::EndOfEvent(G4HCofThisEvent*) {
    G4int nofHits = fHitsCollection->entries();
}