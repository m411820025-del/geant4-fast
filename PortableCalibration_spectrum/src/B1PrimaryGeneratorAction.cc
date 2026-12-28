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
/// \file B1PrimaryGeneratorAction.cc
/// \brief Implementation of the B1PrimaryGeneratorAction class

#include "B1PrimaryGeneratorAction.hh"

#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "G4RotationMatrix.hh"
#include "G4Event.hh"
#include "Randomize.hh"
#include "B1DetectorConstruction.hh"

extern B1DetectorConstruction * B1Det;

G4double B1PrimaryGeneratorAction::type = 0;
G4double B1PrimaryGeneratorAction::energy = 662. * keV;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

B1PrimaryGeneratorAction::B1PrimaryGeneratorAction()
: G4VUserPrimaryGeneratorAction(),
  fParticleGun(0)
{
  G4int n_particle = 10;
  fParticleGun  = new G4ParticleGun(n_particle);

  // default particle kinematic
  G4ParticleTable* particleTable = G4ParticleTable::GetParticleTable();
  G4String particleName;
  G4ParticleDefinition* particle
    = particleTable->FindParticle(particleName="gamma");
  fParticleGun->SetParticleDefinition(particle);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

B1PrimaryGeneratorAction::~B1PrimaryGeneratorAction()
{
  delete fParticleGun;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void B1PrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
  //this function is called at the begining of ecah event
  //
  //源能量
  //G4double re = CLHEP::RandFlat::shoot();
  //G4double energy = 937.48;
  // if(re < 0.191610547){
  //   energy = 121.78;
  // }
  // else if(re < 0.369506857){
  //   energy = 344.28;
  // }
  // else if(re < 0.510303943){
  //   energy = 1408.01;
  // }
  // else if(re < 0.608201945){
  //   energy = 964.08;
  // }
  // else if(re < 0.699658411){
  //   energy = 1112.07;
  // }
  // else if(re < 0.786409272){
  //   energy = 778.9;
  // }
  // else if(re < 0.854827696){
  //   energy = 1085.87;
  // }
  // else if(re < 0.905657445){
  //   energy = 244.7;
  // }
  // else if(re < 0.934112743){
  //   energy = 867.38;
  // }
  // else if(re < 0.953023041){
  //   energy = 443.97;
  // }
  // else if(re < 0.968000114){
  //   energy = 411.12;
  // }
  // else if(re < 0.979580131){
  //   energy = 1089.74;
  // }
  // else if(re < 0.990464382){
  //   energy = 1299.14;
  // }
  // else{
  //   energy = 1212.95;
  // }
  fParticleGun->SetParticleEnergy(energy);
  //源位置
  G4double x0=0;
  G4double y0=0;
  G4double z0=-100.*cm + 3.*cm + B1Det->distance + B1Det->insulation + B1Det->pipeouter; //水管中心
  G4double pipeRo = B1Det->pipeinner;
  G4double pipeRi = B1Det->pipeinner - 0.1 * mm;
  G4double pipeH = 3. * m;
  if (type == 0) {
    z0 -= B1Det->pipeinner;
  }
  else if (type == 1) {
    G4double rand1 = CLHEP::RandFlat::shoot();
    x0 = pipeH * (rand1 - 0.5);                        //抽样管道长度方向
    G4double rand2 = CLHEP::RandFlat::shoot();
    G4double ro = pipeRo / cm;
    G4double ri = pipeRi / cm;
    G4double r = Invsqrt(rand2*(ro*ro-ri*ri)+ri*ri);  //抽样管道径向
    G4double rand3 = CLHEP::RandFlat::shoot();        //抽样角度
    y0 = r * cos(rand3 * 360. * deg) * cm;
    z0 = r * sin(rand3 * 360. * deg) * cm + z0;
  }
  G4ThreeVector source = G4ThreeVector(x0, y0, z0);
  fParticleGun->SetParticlePosition(source);
  //方向抽样
  G4ThreeVector dir;//出射方向向量变量
  G4ThreeVector SD = G4ThreeVector(-x0,-y0,-z0-100.*cm-9.4*mm);//点源指向探测器中心的向量：D-探测器中心，S-点源坐标
  G4double SDmag2 = SD.mag2();//DS的模方
  G4double detectorr = 1.5*cm;
  G4double rcos_star = Invsqrt(1-detectorr*detectorr/SDmag2);//最大theta角偏倚
  G4double efficiency = (1-rcos_star)/2;//确定角度抽样权重（theta角抽样面积与4π之比）
  G4double rand1 = CLHEP::RandFlat::shoot();
  G4double rcos_theta = 1.-(1-rcos_star)*rand1;//均匀抽样theta角
  G4double rsin_theta = Invsqrt(1-rcos_theta*rcos_theta);
  G4double rand2 = CLHEP::RandFlat::shoot();
  G4double rcos_fi = cos(rand2*360.*degree);//均匀抽样phi角
  G4double rsin_fi = sin(rand2*360.*degree);
  dir.setX(rsin_theta*rcos_fi);
  dir.setY(rsin_theta*rsin_fi);
  dir.setZ(rcos_theta);

  G4ThreeVector star = G4ThreeVector(0,0,1);	//z轴方向
  G4ThreeVector aim = SD.unit();        //归一化的SD
  G4ThreeVector axis = star.cross(aim);
  G4double delta = acos(star.dot(aim));
  G4RotationMatrix* Rotation = new G4RotationMatrix(axis,delta);
  dir *= (*Rotation);
  fParticleGun->SetParticleMomentumDirection(dir); 
  fParticleGun->GeneratePrimaryVertex(anEvent);
  
  // 偏倚权重赋予粒子
  G4PrimaryVertex* vertex = anEvent->GetPrimaryVertex();
    if (vertex) {
        G4PrimaryParticle* primary = vertex->GetPrimary();
        if (primary) {
            primary->SetWeight(efficiency);
        }
    }

  delete Rotation;
}

//开方函数定义
float B1PrimaryGeneratorAction::Invsqrt(float x)
{
	float xhalf = 0.5f*x;
	int i = *(int*)&x;
	i = 0x5f375a86- (i>>1);
	x = *(float*)&i;
	x = x*(1.5f-xhalf*x*x); 
	x = x*(1.5f-xhalf*x*x); 
	x = x*(1.5f-xhalf*x*x);
	return 1/x;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

