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
#include "Settings.hh"
#include "Efficiency.hh"
#include "ScatterBias.hh"
#include "B1DetectorConstruction.hh"
#include "B1ActionInitialization.hh"
#include "G4AdjointGamma.hh"
#include "G4EmParameters.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4MTRunManager.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4SystemOfUnits.hh"
#include "G4VModularPhysicsList.hh"
#include "G4Version.hh"
#include "Randomize.hh"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <thread>

class SpectrumPhysics final : public G4VModularPhysicsList {
 public:
  const calib::Settings& cfg;
  explicit SpectrumPhysics(const calib::Settings& s):cfg(s) {
    SetVerboseLevel(0);
    defaultCutValue=s.opt.cut*mm;
    RegisterPhysics(new G4EmStandardPhysics_option4(0));
    // Expose the four separate gamma cross sections for reverse transport.
    G4EmParameters::Instance()->SetGeneralProcessActive(false);
  }
  void ConstructProcess() override {
    G4VModularPhysicsList::ConstructProcess();
    if (cfg.opt.trials) installScatterBias(cfg);
  }
  void ConstructParticle() override {
    G4VModularPhysicsList::ConstructParticle();
    // Transportation only: extinction is integrated by ReverseTransport.
    G4AdjointGamma::Definition();
  }
};

int main(int argc,char** argv) try {
  if (argc==2 && std::string(argv[1])=="--help") {
    std::cout<<"exampleB1 [--model config/model.txt] [--source config/source.txt] [--czt config/czt.txt]\n"
      "  [--events N] [--batches B] [--threads N] [--mode hybrid|guided|analog] [--out results]\n"
      "  [--seed N] [--reverse P] [--isotropic P] [--wall-share P] [--trials K] [--cut-mm 0.01] [--check]\n"
      "  [--roi LOW HIGH | --measurement FILE] [--band-keV WIDTH]\n"
      "exampleB1 --activity-from results/efficiency.csv --measurement FILE --out results\n";
    return 0;
  }
  const auto options=calib::parse(argc,argv);
  if (!options.from.empty()) { calib::recalculate(options); return 0; }
  const calib::Settings cfg(options);
  const auto& opt=cfg.opt;
  const auto start=std::chrono::steady_clock::now();
  G4Random::setTheSeed(opt.seed);
  G4MTRunManager manager;
  const int threads=opt.threads?opt.threads:std::max(1u,std::thread::hardware_concurrency());
  manager.SetNumberOfThreads(threads);
  manager.SetUserInitialization(new B1DetectorConstruction(cfg.m));
  manager.SetUserInitialization(new SpectrumPhysics(cfg));
  manager.SetUserInitialization(new B1ActionInitialization(cfg));
  manager.Initialize();
  // Check the complete tree, including daughters of Boolean solids.
  bool overlap=false;
  for (auto* pv:*G4PhysicalVolumeStore::GetInstance())
    if (pv->GetMotherLogical() && pv->CheckOverlaps(opt.check?10000:1000,0,false))
      overlap=true;
  if (overlap) throw std::runtime_error("Geometry overlap detected. Check model dimensions");
  if (opt.check) { G4cout<<"Geometry check passed"<<G4endl; return 0; }

  std::filesystem::create_directories(opt.out);
  std::ofstream log(opt.out/"run.txt");
  log.exceptions(std::ios::badbit|std::ios::failbit);
  log<<G4Version<<"\nmode "<<calib::modeName(opt.mode)<<"\nthreads "<<manager.GetNumberOfThreads()
     <<"\nseed "<<opt.seed<<"\nevents "<<opt.events*opt.batches<<"\nbatches "<<opt.batches<<"\nreverse "<<opt.reverse
     <<"\ntrials "<<opt.trials<<"\nwall_share "<<opt.wallShare<<"\nisotropic "<<opt.isotropic<<"\ncut_mm "<<opt.cut<<'\n';
  log<<"roi_keV "<<cfg.measurement.low<<" "<<cfg.measurement.high<<"\nband_keV "<<opt.band<<'\n';
  for (const auto& file:{opt.model,opt.source,opt.czt,opt.measurement}) {
    if (file.empty()) continue;
    std::ifstream in(file);
    log<<"\n# "<<file.string()<<'\n'<<in.rdbuf()<<'\n';
  }
  log.flush();
  for (int batch=0;batch<opt.batches;++batch) {
    if (batch) G4Random::setTheSeed(opt.seed+batch);
    manager.BeamOn(opt.events);
  }
  const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  log<<"\nelapsed_s "<<seconds<<'\n';
  log.close();
  G4cout<<"Results: "<<opt.out.string()<<" ("<<seconds<<" s)"<<G4endl;
  return 0;
} catch (const std::exception& e) {
  std::cerr<<"Error: "<<e.what()<<'\n';
  return 1;
}
