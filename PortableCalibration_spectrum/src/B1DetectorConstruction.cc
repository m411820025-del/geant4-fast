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
#include "B1DetectorConstruction.hh"
#include "B1SensitiveDetector.hh"
#include "G4Box.hh"
#include "G4IntersectionSolid.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4SDManager.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4UnionSolid.hh"

#include <algorithm>
#include <stdexcept>

namespace {
// All spatial inputs use Geant4's native length unit (mm).
G4LogicalVolume* place(G4LogicalVolume* parent, G4VSolid* shape, G4Material* material,
                       G4ThreeVector pos, const G4RotationMatrix& rotation={}) {
  auto* lv=new G4LogicalVolume(shape,material,shape->GetName());
  new G4PVPlacement(G4Transform3D(rotation,pos),lv,shape->GetName(),parent,false,0);
  return lv;
}
G4Tubs* tube(const G4String& name,double inner,double outer,double halfZ,double phi=twopi) {
  return new G4Tubs(name,inner,outer,halfZ,0,phi);
}
G4Box* box(const G4String& name,const calib::Row<5>& r) {
  return new G4Box(name,r[0],r[1],r[2]);
}
}

G4VPhysicalVolume* B1DetectorConstruction::Construct() {
  auto* nist=G4NistManager::Instance();
  auto* air=nist->FindOrBuildMaterial("G4_AIR");
  auto* al=nist->FindOrBuildMaterial("G4_Al");
  auto* tungsten=new G4Material("WCo",m.shieldMix[0]*g/cm3,2);
  tungsten->AddElement(nist->FindOrBuildElement("W"),m.shieldMix[1]);
  tungsten->AddElement(nist->FindOrBuildElement("Co"),m.shieldMix[2]);

  const auto& b=m.box;
  const double radial=m.outer()+m.insulation;
  const double zFront=m.nose+b[2];
  const double worldXY=std::max({m.worldSide/2,m.length/2+m.margin,radial+m.margin,
                                 b[0]+m.margin,b[1]+m.margin});
  const double worldZ=std::max({m.worldSide/2,std::abs(m.pipeZ())+radial+m.margin,
                                std::abs(zFront-b[3]-b[4])+m.margin});
  auto* world=new G4LogicalVolume(new G4Box("World",worldXY,worldXY,worldZ),air,"World");
  auto* physical=new G4PVPlacement(nullptr,{},world,"World",nullptr,false,0);

  G4RotationMatrix alongX;
  alongX.rotateY(halfpi);
  auto pipe=[&](const G4String& name,double r1,double r2,const G4String& material) {
    auto* mat=nist->FindOrBuildMaterial(material);
    if (!mat) throw std::runtime_error("Unknown material: "+std::string(material));
    place(world,tube(name,r1,r2,m.length/2),mat,{0,0,m.pipeZ()},alongX);
  };
  pipe("Water",0,m.inner(),"G4_WATER");
  pipe("Pipe",m.inner(),m.outer(),"G4_Fe");
  if (m.insulation>0) pipe("Insulation",m.outer(),radial,m.insulationMaterial);

  int index=0;
  for (const auto& r:m.rings) {
    place(world,tube("Shield"+std::to_string(++index),r[0],r[1],r[2]),tungsten,{0,0,m.nose+r[3]});
  }
  const auto& sh=m.shutter;
  auto* shutter=new G4SubtractionSolid("Shutter",new G4Box("Block",sh[0],sh[1],sh[2]),
      tube("Bore",0,sh[3],2*sh[2]),nullptr,{sh[4],0,0});
  place(world,shutter,tungsten,{(m.closed?sh[5]:0)-sh[4],0,m.nose+sh[6]});

  const double t=b[4]/2, mid=zFront-t-b[3]/2, dz=b[3]/2-t;
  for (int sign:{-1,1}) {
    const auto id=std::to_string(sign);
    place(world,new G4Box("End"+id,b[0],b[1],t),al,{0,0,mid+sign*b[3]/2});
    place(world,new G4Box("Side"+id,t,b[1],dz),al,{sign*(b[0]-t),0,mid});
    place(world,new G4Box("Top"+id,b[0]-2*t,t,dz),al,{0,sign*(b[1]-t),mid});
  }

  const double radius=m.probe[0], half=m.probe[1]/2, zProbe=m.nose-half;
  G4VSolid* shell=tube("Probe",0,radius,half);
  index=0;
  for (const auto& s:m.slots) {
    const auto id=std::to_string(++index);
    auto* cut=new G4Box("Slot"+id,2*radius,s[0],s[1]);
    shell=new G4SubtractionSolid("ProbeSlot"+id,shell,cut,nullptr,{0,s[2],s[3]});
    auto* fin=new G4IntersectionSolid("Fin"+id,
        tube("Disk"+id,0,radius,m.finThickness/2),cut,nullptr,{0,s[2],0});
    auto* fins=new G4LogicalVolume(fin,al,fin->GetName());
    for (int j=0;j<static_cast<int>(s[6]);++j)
      new G4PVPlacement(nullptr,{0,0,zProbe+s[4]+j*s[5]},fins,fin->GetName(),world,false,j);
  }
  shell=new G4SubtractionSolid("Recessed",shell,tube("Recess",0,m.probe[2],m.probe[3]),
                               nullptr,{0,0,half});
  auto* probe=place(world,shell,al,{0,0,zProbe});
  const auto& ex=m.extension;
  const double r=m.cavity[0];
  auto* cavity=place(probe,new G4UnionSolid("Cavity",tube("Upper",0,r,m.cavity[1],pi),
                   box("Extension",ex),nullptr,{0,ex[3],ex[4]}),air,{0,0,m.cavity[2]});
  place(probe,box("Pocket",m.pocket),air,{0,m.pocket[3],m.pocket[4]});
  index=0;
  for (const auto& l:m.lower) {
    auto* lower=new G4SubtractionSolid("Lower"+std::to_string(++index),
        new G4Tubs("LowerHalf",0,r,l[0],pi,pi),new G4Box("Trim",2*r,r,2*l[0]),
        nullptr,{0,-l[1]-r,0});
    place(probe,lower,air,{0,0,l[2]});
  }
  index=0;
  for (const auto& s:m.supports) {
    for (int sign:{-1,1})
      place(cavity,new G4Box("Support"+std::to_string(++index),s[0],s[1],s[2]),
            al,{sign*s[3],s[4],s[5]});
  }
  auto* nylon=place(cavity,box("Nylon",m.nylon),nist->FindOrBuildMaterial("G4_NYLON-6-6"),
                    {0,m.nylon[3],m.nylon[4]});
  auto* fill=place(nylon,new G4Box("Fill",m.fill[0],m.fill[1],m.fill[2]),air,{});
  auto* czt=new G4Material("CZT",m.cztMix[0]*g/cm3,3);
  czt->AddElement(nist->FindOrBuildElement("Cd"),m.cztMix[1]);
  czt->AddElement(nist->FindOrBuildElement("Zn"),m.cztMix[2]);
  czt->AddElement(nist->FindOrBuildElement("Te"),m.cztMix[3]);
  const auto& c=m.crystals;
  crystal=new G4LogicalVolume(new G4Box("CZT",c[0]/2,c[1]/2,c[2]/2),czt,"CZT");
  for (int i=0;i<2;++i)
    new G4PVPlacement(nullptr,{0,c[3],c[4+i]},crystal,"CZT",fill,false,i);
  return physical;
}

void B1DetectorConstruction::ConstructSDandField() {
  auto* sd=new B1SensitiveDetector("CZT_SD");
  G4SDManager::GetSDMpointer()->AddNewDetector(sd);
  SetSensitiveDetector(crystal,sd);
}
