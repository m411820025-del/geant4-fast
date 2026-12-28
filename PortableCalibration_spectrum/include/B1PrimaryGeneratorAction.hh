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
#pragma once
#include "Settings.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ParticleGun.hh"

struct History {
  std::size_t line=0;
  double weight=1;
  double rateDifference=0;
  int collisions=0;
  double remaining=0;
  double exclusionZ=0;
  bool reverse=false;
  bool wall=false;
  bool testDirect=false;
  bool exclude=false;
};

class B1PrimaryGeneratorAction final : public G4VUserPrimaryGeneratorAction {
 public:
  explicit B1PrimaryGeneratorAction(const calib::Settings& s): cfg(s) {}
  void GeneratePrimaries(G4Event*) override;
  mutable History history;
 private:
  const calib::Settings& cfg;
  G4ParticleGun gun{1};
};
