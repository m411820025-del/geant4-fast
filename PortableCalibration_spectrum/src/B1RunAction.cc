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
/// \file B1RunAction.cc
/// \brief Implementation of the B1RunAction class

#include "B1RunAction.hh"
#include "G4RunManager.hh"
#include "G4Run.hh"
#include "G4AccumulableManager.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"
#include "g4root.hh"
#include "B1DetectorConstruction.hh"
#include "B1ActionInitialization.hh"

extern B1DetectorConstruction * B1Det;
extern B1ActionInitialization * B1Act;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

B1RunAction::B1RunAction()
: G4UserRunAction()
{
  auto analysisManager = G4AnalysisManager::Instance();
  // 创建能谱直方图：ID=0, 标题, 1000个分箱, 0到1.5MeV
  analysisManager->CreateH1("Edep_Weight", "Energy Spectrum (Weight) in CZT", 1000, 0, 1500*keV);
  analysisManager->CreateH1("Edep_Raw", "Energy Spectrum in CZT", 1000, 0, 1500*keV);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

B1RunAction::~B1RunAction()
{}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void B1RunAction::BeginOfRunAction(const G4Run*)
{ 
  // 每次 Run 开始前重置计数器
  G4AccumulableManager::Instance()->Reset();

  G4AnalysisManager::Instance()->OpenFile("spectrum_"+B1Act->type_c + "_" + B1Act->energy_c + "_" + B1Det->pipeinner_c + "_" + B1Det->pipeouter_c + "_" + B1Det->insulation_c + "_" + B1Det->distance_c + "_" + B1Det->shieldflag_c +".root");
}

void B1RunAction::EndOfRunAction(const G4Run* run) {
    // 合并所有线程的数据
    G4AccumulableManager* accMan = G4AccumulableManager::Instance();
    accMan->Merge();

    auto analysisManager = G4AnalysisManager::Instance();
    analysisManager->Write();
    analysisManager->CloseFile();

    // 仅在主线程输出最终结果
    if (IsMaster()) {
      auto analysisReader = G4AnalysisReader::Instance();
      analysisReader->SetFileName("spectrum_"+B1Act->type_c + "_" + B1Act->energy_c + "_" + B1Det->pipeinner_c + "_" + B1Det->pipeouter_c + "_" + B1Det->insulation_c + "_" + B1Det->distance_c + "_" + B1Det->shieldflag_c +".root");
      
      // 获取直方图对象 (假设 ID 为 0)
      G4int h1Idw = analysisReader->ReadH1("Edep_Weight");
      G4int h1Idr = analysisReader->ReadH1("Edep_Raw");
      if (h1Idw >= 0 && h1Idr >= 0) {
        G4H1* h_weight = analysisReader->GetH1(h1Idw);
        G4H1* h_raw = analysisReader->GetH1(h1Idr);

        G4cout << "### Writing energy spectrum to file: spectrum_data.txt" << G4endl;

        // 创建输出文件流
        std::ofstream outFile("spectrum_data.txt");
        if (!outFile.is_open()) {
            G4cerr << "Error: Could not open spectrum_data.txt" << G4endl;
            return;
        }

        // 写入表头（道数、中心能量、计数值）
        outFile << "# Type  Energy(keV) InnerRadius(cm) OuterRadius(cm) Insulation(cm) Distance(cm) Shield Efficiency" << std::endl;

        // 获取总道数 (Nbins)
        G4int nbins = h_weight->axis().bins();
        
        G4double counts_weight = 0;
        G4double counts = 0;
        // 循环提取每一道的数据
        for (G4int i = 0; i < nbins; ++i) {
            // 取该道的中心能量
            G4double energyCenter = h_weight->axis().bin_center(i);

            // 获取全能峰的总计数值（这里已经自动包含偏倚权重了）
            if(energyCenter < (B1Act->energy / MeV + 0.006) && energyCenter > (B1Act->energy / MeV - 0.006)){
              counts_weight += h_weight->bin_height(i);
              counts += h_raw->bin_height(i);
            }             
        }
        // 输出到文件，设置固定精度
        outFile << B1Act->type_c << " "
                << B1Act->energy_c << " "
                << B1Det->pipeinner_c << " "
                << B1Det->pipeouter_c << " "
                << B1Det->insulation_c << " "
                << B1Det->distance_c << " "
                << B1Det->shieldflag_c << " "
                << std::scientific << std::setprecision(8) << (counts_weight / 2000000000) << " "
                << counts << std::endl;

        outFile.close();
        G4cout << "### File writing completed." << G4endl;
      }
    }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
