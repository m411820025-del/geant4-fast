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
/// \file B1DetectorConstruction.hh
/// \brief Definition of the B1DetectorConstruction class

#ifndef B1DetectorConstruction_h
#define B1DetectorConstruction_h 1

#include "G4VUserDetectorConstruction.hh"
#include "G4SystemOfUnits.hh"
#include "globals.hh"

class G4VPhysicalVolume;
class G4LogicalVolume;

/// Detector construction class to define materials and geometry.

class B1DetectorConstruction : public G4VUserDetectorConstruction
{
  public:
    B1DetectorConstruction();
    virtual ~B1DetectorConstruction();

    virtual G4VPhysicalVolume* Construct();

    virtual void ConstructSDandField();


  static bool shieldflag;     //堵头
  static G4double pipeinner;  //管道内径,cm
  static G4double pipeouter;  //管道外径,cm
  static G4double distance;   //探测器距离,cm
  static G4double insulation; //保温层厚度,cm

  static G4String shieldflag_c;
  static G4String pipeinner_c;
  static G4String pipeouter_c;
  static G4String distance_c;
  static G4String insulation_c;
	
  inline static void setShield(G4String shield){
    if(shield == "0"){
      shieldflag_c = "no";
      shieldflag = false;
    }
    else{
      shieldflag_c = "yes";
      shieldflag = true;
    }
  }
  inline static void setInner(G4String inner){
    pipeinner_c = inner;
    pipeinner = atof(inner.c_str()) * cm;
  }
  inline static void setOuter(G4String outer){
    pipeouter_c = outer;
    pipeouter = atof(outer.c_str()) * cm;
  }
  inline static void setDistance(G4String dis){
    distance_c = dis;
    distance = atof(dis.c_str()) * cm;
  }
  inline static void setInsulation(G4String insu){
    insulation_c = insu;
    insulation = atof(insu.c_str()) * cm;
  }

};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#endif

