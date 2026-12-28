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
#include "B1PrimaryGeneratorAction.hh"
#include "Sampling.hh"
#include "G4AdjointGamma.hh"
#include "G4Gamma.hh"
#include "G4Electron.hh"
#include "G4Positron.hh"
#include "G4RandomDirection.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include <algorithm>

namespace {
G4ThreeVector sourcePosition(const calib::Model& m,bool bias,double& weight) {
  if (!m.layer) return {0,0,m.pipeZ()-m.inner()+m.inset};
  const double half=m.sourceLength/2, scale=m.pipeZ()-m.planeZ();
  const double x=bias?calib::sampleX(half,scale,G4UniformRand()):(2*G4UniformRand()-1)*half;
  if (bias) weight*=calib::axialWeight(x,half,scale);
  const double inner=m.inner()-m.depth;
  const double r=std::sqrt(inner*inner+G4UniformRand()*m.depth*(m.inner()+inner));
  const double phi=2*calib::piValue*G4UniformRand();
  return {x,r*std::cos(phi),m.pipeZ()+r*std::sin(phi)};
}
}

void B1PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
  history={};
  auto& h=history;
  h.line=cfg.select(G4UniformRand());
  const auto& line=cfg.lines[h.line];
  const auto& m=cfg.m;
  const auto& opt=cfg.opt;
  const bool gamma=line.particle=="gamma";
  const bool hybrid=gamma && opt.mode==calib::Mode::Hybrid;
  const bool guided=gamma && opt.mode!=calib::Mode::Analog;
  const auto source=sourcePosition(m,guided,h.weight);
  // Nested rectangles as seen from this source. Every uncollided path
  // to the small face also passes through the larger wall rectangle.
  const double dz=source.z()-m.planeZ();
  const G4ThreeVector face(0,m.centerY(),m.planeZ());
  const double wallZ=m.pipeZ()-m.outer()+0.25*m.wall;
  const double dzWall=source.z()-wallZ;
  const double extra=std::min({dzWall,wallZ-m.planeZ(),m.margin});
  const bool splitWall=hybrid && opt.wallShare>0 && extra>0;
  const auto panel=source+(dzWall/dz)*(face-source);
  const double w=m.crystals[0], height=m.crystals[1];
  const double wallWidth=w+extra, wallHeight=height+extra;
  auto target=[](G4ThreeVector center,double width,double sizeY) {
    const double x=(G4UniformRand()-0.5)*width;
    const double y=(G4UniformRand()-0.5)*sizeY;
    return center+G4ThreeVector(x,y,0);
  };
  auto excludeDirect=[&](const G4ThreeVector& dir,G4ThreeVector center,double width,double sizeY) {
    if (dir.z()>=0) return;
    const auto offset=source+((center.z()-source.z())/dir.z())*dir-center;
    h.testDirect=std::abs(offset.x())<=width/2 && std::abs(offset.y())<=sizeY/2;
    h.exclusionZ=center.z();
  };
  auto emit=[&](G4ParticleDefinition* particle,const G4ThreeVector& pos,const G4ThreeVector& dir) {
    gun.SetParticleDefinition(particle);
    gun.SetParticleEnergy(line.energy*keV);
    gun.SetParticlePosition(pos);
    gun.SetParticleMomentumDirection(dir);
    gun.GeneratePrimaryVertex(event);
  };

  const double draw=hybrid?G4UniformRand():1;
  const double pWall=splitWall?(1-opt.reverse)*opt.wallShare:0;
  if (hybrid && draw<opt.reverse+pWall) {
    // One physical history consists of a zero-collision adjoint probe
    // and its forward response. Only the response deposits energy.
    h.wall=draw>=opt.reverse;
    const auto start=h.wall?target(panel,wallWidth,wallHeight):target(face,w,height);
    const auto ray=source-start;
    h.reverse=true;
    h.remaining=ray.mag();
    if (h.wall) {
      // Integrate free flight to the wall plane, then include collisions
      // in the remaining wall and housing. Remove direct face paths.
      h.weight*=calib::areaWeight(wallWidth*wallHeight,dzWall,h.remaining)/pWall;
      excludeDirect(-ray.unit(),face,w,height);
    } else {
      h.weight*=calib::areaWeight(w*height,dz,h.remaining)/opt.reverse;
    }
    emit(G4Gamma::Gamma(),start,-ray.unit());
    emit(G4AdjointGamma::Definition(),start,ray.unit());
    return;
  }
  if (hybrid) h.weight/=(1-opt.reverse)*(splitWall?1-opt.wallShare:1);
  const double a=opt.isotropic;
  // Use a wider proposal for the collision branch. Even off-axis rays
  // that scatter back into the crystals retain non-zero probability.
  const double factor=hybrid?3.0:1.5;
  G4ThreeVector dir;
  if (hybrid && opt.trials) {
    const auto axis=(face-source).unit();
    if (G4UniformRand()<a) dir=G4RandomDirection();
    else {
      const double c=std::pow(G4UniformRand(),1./7), s=std::sqrt(1-c*c);
      const double phi=2*calib::piValue*G4UniformRand();
      dir=G4ThreeVector(s*std::cos(phi),s*std::sin(phi),c).rotateUz(axis);
    }
    h.weight/=a+(1-a)*calib::lobeRatio(dir.dot(axis));
  } else {
    dir=guided && G4UniformRand()>=a ? (target(face,w*factor,height*factor)-source).unit() : G4RandomDirection();
  }
  if (guided && !opt.trials) {
    const double distance=dir.z()<0 ? dz/(-dir.z()) : 0;
    const auto intercept=source+distance*dir;
    auto inside=[&](double k) {
      return distance>0 && std::abs(intercept.x())<=k*w/2 &&
             std::abs(intercept.y()-m.centerY())<=k*height/2;
    };
    const bool aimed=inside(factor);
    const double ratio=aimed?calib::areaWeight(w*height*factor*factor,dz,distance):1;
    h.weight*=calib::mixedWeight(a,ratio,aimed);
  }
  if (hybrid) {
    if (splitWall) excludeDirect(dir,panel,wallWidth,wallHeight);
    else excludeDirect(dir,face,w,height);
  }
  G4ParticleDefinition* particle=G4Gamma::Gamma();
  if (line.particle=="e-") particle=G4Electron::Electron();
  if (line.particle=="e+") particle=G4Positron::Positron();
  emit(particle,source,dir);
}
