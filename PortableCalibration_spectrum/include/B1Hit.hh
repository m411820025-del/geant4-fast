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
/// \file B1Hit.hh
/// \brief Definition of the B1Hit class

#ifndef B1Hit_h
#define B1Hit_h 1

#include "G4VHit.hh"
#include "G4THitsCollection.hh"
#include "G4Allocator.hh"

class B1Hit : public G4VHit {
public:
    B1Hit() = default;
    ~B1Hit() override = default;

    // 重载 new 和 delete 操作符以提高内存分配效率
    inline void* operator new(size_t);
    inline void  operator delete(void*);

    // 设置和获取能量沉积的接口
    void SetEdep(G4double de) { fEdep = de; }
    void AddEdep(G4double de) { fEdep += de; }
    G4double GetEdep() const { return fEdep; }

    // 记录该体积被击中的最早时间
    void SetTime(G4double t) { if(t < fTime) fTime = t; }
    G4double GetTime() const { return fTime; }

    // 记录粒子权重
    void SetWeight(G4double w) { fWeight = w; }
    G4double GetWeight() const { return fWeight; }

private:
    G4double fEdep = 0.; // 能量沉积
    G4double fTime = 1.e99; // 粒子到达该体积的时间
    G4double fWeight = 1.; // 粒子权重
};

// 定义 HitsCollection 的类型
typedef G4THitsCollection<B1Hit> B1HitsCollection;

extern G4ThreadLocal G4Allocator<B1Hit>* B1HitAllocator;

inline void* B1Hit::operator new(size_t) {
    if (!B1HitAllocator) B1HitAllocator = new G4Allocator<B1Hit>;
    return (void*) B1HitAllocator->MallocSingle();
}

inline void B1Hit::operator delete(void* hit) {
    B1HitAllocator->FreeSingle((B1Hit*) hit);
}

#endif

