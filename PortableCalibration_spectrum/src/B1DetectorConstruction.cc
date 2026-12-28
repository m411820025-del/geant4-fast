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
/// \file B1DetectorConstruction.cc
/// \brief Implementation of the B1DetectorConstruction class

#include "B1DetectorConstruction.hh"
#include "B1SensitiveDetector.hh"

#include "G4SDManager.hh"
#include "G4RunManager.hh"
#include "G4NistManager.hh"
#include "G4Element.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4Sphere.hh"
#include "G4SubtractionSolid.hh"
#include "G4IntersectionSolid.hh"
#include "G4UnionSolid.hh"
#include "G4MultiUnion.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"

bool B1DetectorConstruction::shieldflag = false;
G4double B1DetectorConstruction::pipeinner = 3.*cm;
G4double B1DetectorConstruction::pipeouter = 4.*cm;
G4double B1DetectorConstruction::distance = 2.*cm;
G4double B1DetectorConstruction::insulation = 0.*cm;
G4String B1DetectorConstruction::shieldflag_c = "no";
G4String B1DetectorConstruction::pipeinner_c = "3";
G4String B1DetectorConstruction::pipeouter_c = "4";
G4String B1DetectorConstruction::distance_c = "2";
G4String B1DetectorConstruction::insulation_c = "0";

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

B1DetectorConstruction::B1DetectorConstruction()
: G4VUserDetectorConstruction()
{ }

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

B1DetectorConstruction::~B1DetectorConstruction()
{ }

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* B1DetectorConstruction::Construct()
{
  // Get nist material manager
  G4NistManager* nist = G4NistManager::Instance();
  G4Material* air = nist->FindOrBuildMaterial("G4_AIR");
  G4Material* Al = nist->FindOrBuildMaterial("G4_Al");
  G4Element* eW = new G4Element("Tungsten","W",74.,183.84*g/mole);
  G4Element* eCo = new G4Element("Cobalt","Co",27.,58.933*g/mole);
  G4Material* W = new G4Material("W",14.5*g/cm3,2);
  W->AddElement(eW, 92*perCent);
  W->AddElement(eCo, 8*perCent);

  // Option to switch on/off checking of volumes overlaps
  //
  G4bool checkOverlaps = true;

  //     
  // World
  //

  G4double world_XYSize = 4.*m;							// 计算空间XY方向尺寸固定4m
  G4double world_ZSize = 4.*m;							// 计算空间Z方向尺寸默认4m
  
  if(-97.*cm+distance+insulation+2*pipeouter > 100.*cm){
    world_ZSize = 2*(-97.*cm+distance+insulation+2*pipeouter+100.*cm);
  }

  G4Box* solidWorld =    
	  new G4Box("World",                       //its name
	  0.5*world_XYSize, 0.5*world_XYSize, 0.5*world_ZSize);     //its size

  G4LogicalVolume* logicWorld =                         
	  new G4LogicalVolume(solidWorld,          //its solid
	  air,           //its material
	  "World");            //its name

  G4VPhysicalVolume* physWorld = 
	  new G4PVPlacement(0,   //no rotation
	  G4ThreeVector(),       //at (0,0,0)
	  logicWorld,            //its logical volume
	  "World",               //its name
	  0,                     //its mother  volume
	  false,                 //no boolean operation
	  0,                     //copy number
	  checkOverlaps);        //overlaps checking
  
  // 屏蔽体外壳
  G4Tubs* shield1 = new G4Tubs("shield1", 11.5*mm, 33.5*mm, 5.*mm, 0, 360 * degree);
  G4LogicalVolume* logshield1 = new G4LogicalVolume(shield1, W, "logshield1");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm+5*mm), logshield1, "physhield1", logicWorld, false, 0, checkOverlaps);
  G4Tubs* shield2 = new G4Tubs("shield2", 13.5*mm, 33.5*mm, 28.5*mm, 0, 360 * degree);
  G4LogicalVolume* logshield2 = new G4LogicalVolume(shield2, W, "logshield2");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm-28.5*mm), logshield2, "physhield2", logicWorld, false, 0, checkOverlaps);
  G4Tubs* shield3 = new G4Tubs("shield3", 13.5*mm, 18.*mm, 1.5*mm, 0, 360 * degree);
  G4LogicalVolume* logshield3 = new G4LogicalVolume(shield3, W, "logshield3");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm-58.5*mm), logshield3, "physhield3", logicWorld, false, 0, checkOverlaps);
  G4Tubs* shield4 = new G4Tubs("shield4", 13.5*mm, 20.*mm, 6.*mm, 0, 360 * degree);
  G4LogicalVolume* logshield4 = new G4LogicalVolume(shield4, W, "logshield4");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm-66.*mm), logshield4, "physhield4", logicWorld, false, 0, checkOverlaps);
  G4Tubs* shield5 = new G4Tubs("shield5", 20.*mm, 33.5*mm, 6.5*mm, 0, 360 * degree);
  G4LogicalVolume* logshield5 = new G4LogicalVolume(shield5, W, "logshield5");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm-63.5*mm), logshield5, "physhield5", logicWorld, false, 0, checkOverlaps);
  G4Tubs* shield6 = new G4Tubs("shield6", 22.*mm, 33.5*mm, 1.5*mm, 0, 360 * degree);
  G4LogicalVolume* logshield6 = new G4LogicalVolume(shield6, W, "logshield6");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm-71.5*mm), logshield6, "physhield6", logicWorld, false, 0, checkOverlaps);
  G4Tubs* shield7 = new G4Tubs("shield7", 10.*mm, 33.5*mm, 2.*mm, 0, 360 * degree);
  G4LogicalVolume* logshield7 = new G4LogicalVolume(shield7, W, "logshield7");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm-75.*mm), logshield7, "physhield7", logicWorld, false, 0, checkOverlaps);
  G4Box* dutou1 = new G4Box("dutou1", 29*mm, 19*mm, 7.5*mm);
  G4Tubs* dutou2 = new G4Tubs("dutou2", 0, 11.5*mm, 8.*mm, 0, 360*degree);
  G4RotationMatrix* rotNone = new G4RotationMatrix();
  G4SubtractionSolid* dutou = new G4SubtractionSolid("dutou", dutou1, dutou2, rotNone, G4ThreeVector(9*mm, 0, 0));
  G4LogicalVolume* logdutou = new G4LogicalVolume(dutou, W, "logdutou");
  if(shieldflag){
    new G4PVPlacement(0, G4ThreeVector(16.*mm, 0, -100.*cm+17.8*mm), logdutou, "phydutou", logicWorld, false, 0, checkOverlaps);
  }
  else{
    new G4PVPlacement(0, G4ThreeVector(-9.*mm, 0, -100.*cm+17.8*mm), logdutou, "phydutou", logicWorld, false, 0, checkOverlaps);
  }
 
  // 设备铝外壳
  G4double thickness = 1.0*mm;
  G4Box* frontshell = new G4Box("frontshell", 83.*mm, 68.*mm, thickness);
  G4LogicalVolume* logfrontshell = new G4LogicalVolume(frontshell, Al, "logfrontshell");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm+3.*cm-thickness), logfrontshell, "phyfrontshell", logicWorld, false, 0, checkOverlaps);
  G4Box* rearshell = new G4Box("rearshell", 83.*mm, 68.*mm, thickness);
  G4LogicalVolume* logrearshell = new G4LogicalVolume(rearshell, Al, "logrearshell");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm+3.*cm-thickness-195.*mm), logrearshell, "phyrearshell", logicWorld, false, 0, checkOverlaps);
  G4Box* leftshell = new G4Box("leftshell", thickness, 68*mm, 97.5*mm-thickness);
  G4LogicalVolume* logleftshell = new G4LogicalVolume(leftshell, Al, "logleftshell");
  new G4PVPlacement(0, G4ThreeVector(-83.*mm+thickness, 0, -100.*cm+3.*cm-thickness-97.5*mm), logleftshell, "phyleftshell", logicWorld, false, 0, checkOverlaps);
  G4Box* rightshell = new G4Box("rightshell", thickness, 68*mm, 97.5*mm-thickness);
  G4LogicalVolume* logrightshell = new G4LogicalVolume(rightshell, Al, "logrightshell");
  new G4PVPlacement(0, G4ThreeVector(83.*mm-thickness, 0, -100.*cm+3.*cm-thickness-97.5*mm), logrightshell, "phyrightshell", logicWorld, false, 0, checkOverlaps);
  G4Box* topshell = new G4Box("topshell", 83*mm-2*thickness, thickness, 97.5*mm-thickness);
  G4LogicalVolume* logtopshell = new G4LogicalVolume(topshell, Al, "logtopshell");
  new G4PVPlacement(0, G4ThreeVector(0, 68.*mm-thickness, -100.*cm+3.*cm-thickness-97.5*mm), logtopshell, "phytopshell", logicWorld, false, 0, checkOverlaps);
  G4Box* bottomshell = new G4Box("bottomshell", 83*mm-2*thickness, thickness, 97.5*mm-thickness);
  G4LogicalVolume* logbottomshell = new G4LogicalVolume(bottomshell, Al, "logbottomshell");
  new G4PVPlacement(0, G4ThreeVector(0, -68.*mm+thickness, -100.*cm+3.*cm-thickness-97.5*mm), logbottomshell, "phybottomshell", logicWorld, false, 0, checkOverlaps);

  // 源项管道
  G4Material* Fe = nist->FindOrBuildMaterial("G4_Fe");
  G4Tubs* pipe = new G4Tubs("pipe", pipeinner, pipeouter, 1.75*m, 0, 360 * degree);
  G4LogicalVolume* logpipe = new G4LogicalVolume(pipe, Fe, "logpipe");
  G4RotationMatrix* rotY = new G4RotationMatrix();
  rotY->rotateY(90*degree);
  new G4PVPlacement(rotY, G4ThreeVector(0, 0, -100.*cm+3.*cm+distance+insulation+pipeouter), logpipe, "phypipe", logicWorld, false, 0, checkOverlaps);
  // 管道内为水
  G4Material* water = nist->FindOrBuildMaterial("G4_WATER");
  G4Tubs* flowing = new G4Tubs("flowing", 0, pipeinner, 1.75*m, 0, 360 * degree);
  G4LogicalVolume* logflowing = new G4LogicalVolume(flowing, water, "logflowing");
  new G4PVPlacement(rotY, G4ThreeVector(0, 0, -100.*cm+3.*cm+distance+insulation+pipeouter), logflowing, "phyflowing", logicWorld, false, 0, checkOverlaps);

  //
  // CZT探测器，外部有铝壳，内部为晶体、电子学，电子学不建模
  //
  // 实心圆柱
  G4Tubs* shell_mother = new G4Tubs("shell_mo", 0, 13.5 * mm, 35. * mm, 0, 360 * degree);
  // 布尔运算，切除散热器部分，和前端内凹
  G4Box* radiator_air1 = new G4Box("radia_air1", 14.0 * mm, 3. * mm, 6.5 * mm);
  G4Box* radiator_air2 = new G4Box("radia_air2", 14.0 * mm, 4. * mm, 5.5 * mm);
  G4Box* radiator_air3 = new G4Box("radia_air3", 14.0 * mm, 6.5 * mm, 4.5 * mm);
  G4Box* radiator_air4 = new G4Box("radia_air4", 14.0 * mm, 4. * mm, 6.5 * mm);
  G4Box* radiator_air5 = new G4Box("radia_air4", 14.0 * mm, 2.5 * mm, 11.5 * mm);
  G4Tubs* cavity_front = new G4Tubs("solcavity_front", 0, 10.5 * mm, 0.75 * mm, 0, 360 * degree);
  G4SubtractionSolid* subtraction1 = new G4SubtractionSolid("subtraction1", shell_mother, radiator_air1, rotNone, G4ThreeVector(0, -11. * mm, -26. * mm));
  G4SubtractionSolid* subtraction2 = new G4SubtractionSolid("subtraction2", subtraction1, radiator_air2, rotNone, G4ThreeVector(0, -10. * mm, -15. * mm));
  G4SubtractionSolid* subtraction3 = new G4SubtractionSolid("subtraction3", subtraction2, radiator_air3, rotNone, G4ThreeVector(0, -7.5 * mm, -6. * mm));
  G4SubtractionSolid* subtraction4 = new G4SubtractionSolid("subtraction4", subtraction3, radiator_air4, rotNone, G4ThreeVector(0, -10. * mm, 4. * mm));
  G4SubtractionSolid* subtraction5 = new G4SubtractionSolid("subtraction5", subtraction4, radiator_air5, rotNone, G4ThreeVector(0, -11.5 * mm, 21. * mm));
  G4SubtractionSolid* subtraction6 = new G4SubtractionSolid("subtraction6", subtraction5, cavity_front, rotNone, G4ThreeVector(0, 0, 34.75 * mm));
  G4LogicalVolume* logshell = new G4LogicalVolume(subtraction6, Al, "logshell");
  new G4PVPlacement(0, G4ThreeVector(0, 0, -100.*cm-35.*mm), logshell, "physhell", logicWorld, false, 0, checkOverlaps);
  
  // 增加32个散热片
  G4Tubs* radiator_Al = new G4Tubs("radia_Al", 0, 13.5 * mm, 0.5 * mm, 0 * degree, 180 * degree);
  G4IntersectionSolid* radiator_Al1 = new G4IntersectionSolid("radiator_Al1", radiator_Al, radiator_air1, rotNone, G4ThreeVector(0, 11. * mm, 0));
  G4IntersectionSolid* radiator_Al2 = new G4IntersectionSolid("radiator_Al2", radiator_Al, radiator_air2, rotNone, G4ThreeVector(0, 10. * mm, 0));
  G4IntersectionSolid* radiator_Al3 = new G4IntersectionSolid("radiator_Al3", radiator_Al, radiator_air3, rotNone, G4ThreeVector(0, 7.5 * mm, 0));
  G4IntersectionSolid* radiator_Al4 = new G4IntersectionSolid("radiator_Al4", radiator_Al, radiator_air5, rotNone, G4ThreeVector(0, 11.5 * mm, 0));
  G4RotationMatrix* rotZ = new G4RotationMatrix();
  rotZ->rotateZ(180*degree);
  G4LogicalVolume* logradiator1 = new G4LogicalVolume(radiator_Al1, Al, "logradiator1");
  for(int i = 0; i < 6; ++i){
    new G4PVPlacement(rotZ, G4ThreeVector(0, 0, -100.*cm-35.*mm + (-31+2*i) * mm), logradiator1, "phyradiator"+std::to_string(i), logicWorld, true, 0, checkOverlaps);
  }
  G4LogicalVolume* logradiator2 = new G4LogicalVolume(radiator_Al2, Al, "logradiator2");
  for(int i = 0; i < 5; ++i){
    new G4PVPlacement(rotZ, G4ThreeVector(0, 0, -100.*cm-35.*mm + (-19+2*i) * mm), logradiator2, "phyradiator"+std::to_string(i+6), logicWorld, true, 0, checkOverlaps);
  }
  for(int i = 0; i < 6; ++i){
    new G4PVPlacement(rotZ, G4ThreeVector(0, 0, -100.*cm-35.*mm + (-1+2*i) * mm), logradiator2, "phyradiator"+std::to_string(i+15), logicWorld, true, 0, checkOverlaps);
  }
  G4LogicalVolume* logradiator3 = new G4LogicalVolume(radiator_Al3, Al, "logradiator3");
  for(int i = 0; i < 4; ++i){
    new G4PVPlacement(rotZ, G4ThreeVector(0, 0, -100.*cm-35.*mm + (-9+2*i) * mm), logradiator3, "phyradiator"+std::to_string(i+11), logicWorld, true, 0, checkOverlaps);
  }
  G4LogicalVolume* logradiator4 = new G4LogicalVolume(radiator_Al4, Al, "logradiator4");
  for(int i = 0; i < 11; ++i){
    new G4PVPlacement(rotZ, G4ThreeVector(0, 0, -100.*cm-35.*mm + (+11+2*i) * mm), logradiator4, "phyradiator"+std::to_string(i+21), logicWorld, true, 0, checkOverlaps);
  }
  
  // 建立内部空腔（上半圆柱空腔，下半方形空腔）
  G4Tubs* cavity_halfTub = new G4Tubs("solcavity_halfTub", 0, 12. * mm, 32.75 * mm, 0, 180 * degree);
  G4Box* cavity_box1 = new G4Box("solcavity_box1", 7.75 * mm, 4.5 * mm, 11 * mm);
  G4UnionSolid* cavity_union1 = new G4UnionSolid("solcavity_uni1", cavity_halfTub, cavity_box1, rotNone, G4ThreeVector(0,-3.5*mm,21.75*mm));
  G4LogicalVolume* logcavity_union1 = new G4LogicalVolume(cavity_union1, air, "logcavity_union1");
  new G4PVPlacement(0, G4ThreeVector(0, 0, 0.75 * mm), logcavity_union1, "phycavity_union1", logshell, false, 0, checkOverlaps);
  G4Box* cavity_box2 = new G4Box("solcavity_box2", 4.75 * mm, 2.5 * mm, 2.5 * mm);
  G4LogicalVolume* logcavity_box2 = new G4LogicalVolume(cavity_box2, air, "logcavity_box2");
  new G4PVPlacement(0, G4ThreeVector(0, -2.5 * mm, 9 * mm), logcavity_box2, "phycavity_box2", logshell, false, 0, checkOverlaps);
  G4Tubs* cavity_tubs1 = new G4Tubs("solcavity_tubs1", 0, 12. * mm, 3.5 * mm, 0 * degree, 180 * degree);
  G4Box* cavity_box3 = new G4Box("solcavity_box3", 12.5 * mm, 4. * mm, 4 * mm);
  G4SubtractionSolid* cavity_sub1 = new G4SubtractionSolid("solcavity_sub1", cavity_tubs1, cavity_box3, rotNone, G4ThreeVector(0, 9 * mm, 0));
  G4LogicalVolume* logcavity_sub1 = new G4LogicalVolume(cavity_sub1, air, "logcavity_sub1");
  new G4PVPlacement(rotZ, G4ThreeVector(0, 0, 3 * mm), logcavity_sub1, "phycavity_sub1", logshell, false, 0, checkOverlaps);
  G4Tubs* cavity_tubs2 = new G4Tubs("solcavity_tubs2", 0, 12. * mm, 5.5 * mm, 0 * degree, 180 * degree);
  G4Box* cavity_box4 = new G4Box("solcavity_box4", 12.5 * mm, 4. * mm, 6 * mm);
  G4SubtractionSolid* cavity_sub2 = new G4SubtractionSolid("solcavity_sub2", cavity_tubs2, cavity_box4, rotNone, G4ThreeVector(0, 9 * mm, 0));
  G4LogicalVolume* logcavity_sub2 = new G4LogicalVolume(cavity_sub2, air, "logcavity_sub2");
  new G4PVPlacement(rotZ, G4ThreeVector(0, 0, -17 * mm), logcavity_sub2, "phycavity_sub2", logshell, false, 0, checkOverlaps);
  G4Tubs* cavity_tubs3 = new G4Tubs("solcavity_tubs3", 0, 12. * mm, 4.75 * mm, 0 * degree, 180 * degree);
  G4Box* cavity_box5 = new G4Box("solcavity_box5", 12.5 * mm, 3. * mm, 5 * mm);
  G4SubtractionSolid* cavity_sub3 = new G4SubtractionSolid("solcavity_sub3", cavity_tubs3, cavity_box5, rotNone, G4ThreeVector(0, 10 * mm, 0));
  G4LogicalVolume* logcavity_sub3 = new G4LogicalVolume(cavity_sub3, air, "logcavity_sub3");
  new G4PVPlacement(rotZ, G4ThreeVector(0, 0, -27.25 * mm), logcavity_sub3, "phycavity_sub3", logshell, false, 0, checkOverlaps);

  // 建立晶体四周围栏
  G4Box* fence1 = new G4Box("solfence1", 0.5 * mm, 2.5 * mm, 4.5 * mm);
  G4Box* fence2 = new G4Box("solfence2", 2. * mm, 2.5 * mm, 0.5 * mm);
  G4LogicalVolume* logfence1 = new G4LogicalVolume(fence1, Al, "logfence1");
  G4LogicalVolume* logfence2 = new G4LogicalVolume(fence2, Al, "logfence2");
  new G4PVPlacement(0, G4ThreeVector(8.25*mm, 2.5*mm,  28.25*mm), logfence1, "phyfence1", logcavity_union1, true, 0, checkOverlaps);
  new G4PVPlacement(0, G4ThreeVector(-8.25*mm, 2.5*mm,  28.25*mm), logfence1, "phyfence2", logcavity_union1, true, 0, checkOverlaps);
  new G4PVPlacement(0, G4ThreeVector(8.25*mm, 2.5*mm,  15.25*mm), logfence1, "phyfence3", logcavity_union1, true, 0, checkOverlaps);
  new G4PVPlacement(0, G4ThreeVector(-8.25*mm, 2.5*mm,  15.25*mm), logfence1, "phyfence4", logcavity_union1, true, 0, checkOverlaps);
  new G4PVPlacement(0, G4ThreeVector(6.75*mm, 2.5*mm,  10.25*mm), logfence2, "phyfence5", logcavity_union1, true, 0, checkOverlaps);
  new G4PVPlacement(0, G4ThreeVector(-6.75*mm, 2.5*mm,  10.25*mm), logfence2, "phyfence6", logcavity_union1, true, 0, checkOverlaps);

  // 
  // CZT晶体,晶体外壳为尼龙，内部两个小晶体，间隙空气
  //
  G4Element* Cd = nist->FindOrBuildElement("Cd",false);
  G4Element* Zn = nist->FindOrBuildElement("Zn",false);
  G4Element* Te = nist->FindOrBuildElement("Te",false);
  G4Material* CZT = new G4Material("CZT",5.78*g/cm3,3);
  G4Material* nylon = nist->FindOrBuildMaterial("G4_NYLON-6-6");
  CZT->AddElement(Cd,42.99*perCent);
  CZT->AddElement(Zn,2.78*perCent);
  CZT->AddElement(Te,54.23*perCent);

  //探头周围包的尼龙
  G4Box* solnylon = new G4Box("solnylon",7.*mm,7.75*mm,7.5*mm);
  G4LogicalVolume* lognylon = new G4LogicalVolume(solnylon,nylon,"lognylon");
  new G4PVPlacement(0,G4ThreeVector(0,-0.25*mm,24.85*mm),lognylon,"phynylon",logcavity_union1,false,0,checkOverlaps);

  //探头内填充有机物，视为空气
  G4Box* solfill = new G4Box("solfill",6.*mm,7.*mm,6.5*mm);
  G4LogicalVolume* logfill = new G4LogicalVolume(solfill,air,"logfill");
  new G4PVPlacement(0,G4ThreeVector(),logfill,"phyfill",lognylon,false,0,checkOverlaps);

  //CZT小晶体
  G4Box* solCZT1 = new G4Box("solCZT1",5.*mm,5.*mm,2.5*mm);
  G4Box* solCZT2 = new G4Box("solCZT2",5.*mm,5.*mm,2.5*mm);
  G4LogicalVolume* logCZT1 = new G4LogicalVolume(solCZT1,CZT,"logCZT1");
  G4LogicalVolume* logCZT2 = new G4LogicalVolume(solCZT2,CZT,"logCZT2");
  new G4PVPlacement(0,G4ThreeVector(0,0.8*mm,-3.*mm),logCZT1,"phyCZT1",logfill,false,0,checkOverlaps);
  new G4PVPlacement(0,G4ThreeVector(0,0.8*mm,3.1*mm),logCZT2,"phyCZT2",logfill,false,0,checkOverlaps);

  //
  //always return the physical World
  //
  return physWorld;
}

void B1DetectorConstruction::ConstructSDandField() {
    G4SDManager* sdMan = G4SDManager::GetSDMpointer();

    // CZT晶体的 Sensitive Detector
    // 参数1：SD 的路径名；参数2：该 SD 关联的 HitsCollection 名字
    B1SensitiveDetector* sdA = new B1SensitiveDetector("SD_A", "HitsColl_A");
    sdMan->AddNewDetector(sdA);
    SetSensitiveDetector("logCZT1", sdA);
    SetSensitiveDetector("logCZT2", sdA);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
