#include "ScatterBias.hh"
#include "B1PrimaryGeneratorAction.hh"
#include "G4EmProcessSubType.hh"
#include "G4Gamma.hh"
#include "G4ParticleChangeForGamma.hh"
#include "G4ProcessManager.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4VEmProcess.hh"
#include "G4WrapperProcess.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
// How well would this outgoing ray connect to the CZT? Used ONLY to
// propose samples. Visibility and energy deposition use the real geometry.
struct Aim {
  G4ThreeVector to;
  double dx,dy;
  Aim(const calib::Model& m,const G4ThreeVector& x)
    :to(G4ThreeVector(0,m.centerY(),m.planeZ())-x),
     dx(m.crystals[0]/2),dy(m.crystals[1]/2) {}
  double miss(const G4ThreeVector& u) const {
    if (to.z()>=0 || u.z()>=0) return 1e10;
    const auto d=to-(to.z()/u.z())*u;
    return std::max(std::abs(d.x())/dx,std::abs(d.y())/dy);
  }
  double align(const G4ThreeVector& u) const {
    return std::max(0.,to.dot(u)/std::max(1.,to.mag()));
  }
  double merit(const G4ThreeVector& u) const {
    const double r=miss(u), c=align(u);
    return 1+14*std::pow(c,12)+(r<1.1?1200:r<2.5?60:0);
  }
};

// A complete sampled final state includes the recoil and fluorescence.
// Transfer secondary ownership out of the reused G4 particle-change buffer.
struct Candidate {
  G4ThreeVector direction,polarization;
  double energy,deposit,niel,score;
  G4TrackStatus status;
  std::vector<G4Track*> children;
  void capture(G4ParticleChangeForGamma& p,const Aim& target) {
    direction=p.GetProposedMomentumDirection();
    polarization=p.GetProposedPolarization();
    energy=p.GetProposedKineticEnergy();
    deposit=p.GetLocalEnergyDeposit();
    niel=p.GetNonIonizingEnergyDeposit();
    status=p.GetTrackStatus();
    score=energy>0?target.merit(direction):1;
    for (int i=0;i<p.GetNumberOfSecondaries();++i) children.push_back(p.GetSecondary(i));
    p.Clear();
  }
  void restore(G4ParticleChangeForGamma& p) {
    p.ProposeMomentumDirection(direction);
    p.ProposePolarization(polarization);
    p.SetProposedKineticEnergy(energy);
    p.ProposeLocalEnergyDeposit(deposit);
    p.ProposeNonIonizingEnergyDeposit(niel);
    p.ProposeTrackStatus(status);
    p.SetNumberOfSecondaries(static_cast<int>(children.size()));
    for (auto* child:children) p.G4VParticleChange::AddSecondary(child);
    children.clear();
  }
  void discard() {
    for (auto* child:children) delete child;
    children.clear();
  }
};

// These process instances belong to one Geant4 worker. Only the primary
// gamma is biased. Its event weight applies once to the complete CZT pulse.
class Bias final : public G4WrapperProcess {
  const calib::Settings& cfg;
  History* h=nullptr;
  double factor=1;
  std::vector<Candidate> states;
public:
  Bias(G4VEmProcess* p,const calib::Settings& s):G4WrapperProcess("biased_"),cfg(s),states(s.opt.trials) {
    RegisterProcess(p);
    SetProcessSubType(p->GetProcessSubType());
  }
  G4VEmProcess* original() const { return static_cast<G4VEmProcess*>(pRegProcess); }
  void StartTracking(G4Track* t) override {
    factor=1;
    if (!h) h=&dynamic_cast<const B1PrimaryGeneratorAction&>(
      *G4RunManager::GetRunManager()->GetUserPrimaryGeneratorAction()).history;
    G4WrapperProcess::StartTracking(t);
  }
  G4double PostStepGetPhysicalInteractionLength(const G4Track& t,double previous,
                                                G4ForceCondition* cond) override {
    // The underlying process carries its residual *optical* depth.
    // Charge it for the previous step using that step's rate multiplier.
    double d=pRegProcess->PostStepGetPhysicalInteractionLength(t,previous*factor,cond);
    factor=1;
    if (t.GetParentID()!=0 || t.GetVolume()->GetName()!="Pipe") return d;
    const Aim a(cfg.m,t.GetPosition());
    const auto& u=t.GetMomentumDirection();
    const double c=a.align(u);
    factor=(h->collisions && a.miss(u)<1.12)?0.20:1-0.55*c*c*c;
    if (original()->CrossSectionType()!=fEmNoIntegral)
      throw std::runtime_error("Bias requires non-integral gamma processes");
    const double mfp=pRegProcess->GetCurrentInteractionLength();
    if (mfp<DBL_MAX && mfp>0) h->rateDifference+=(1-factor)/mfp;
    return d>=factor*DBL_MAX?DBL_MAX:d/factor;
  }
  G4VParticleChange* PostStepDoIt(const G4Track& t,const G4Step& step) override {
    if (t.GetParentID()!=0) return pRegProcess->PostStepDoIt(t,step);
    h->weight/=factor;
    ++h->collisions;
    const auto type=GetProcessSubType();
    if ((type!=fComptonScattering && type!=fRayleigh) ||
        t.GetPosition().z()<=cfg.m.planeZ()+2*mm || t.GetKineticEnergy()<65*keV ||
        h->collisions>8 || cfg.opt.trials==1)
      return pRegProcess->PostStepDoIt(t,step);

    const Aim target(cfg.m,t.GetPosition());
    const int n=cfg.opt.trials;
    G4ParticleChangeForGamma* change=nullptr;
    double sum=0;
    for (auto& s:states) {
      change=static_cast<G4ParticleChangeForGamma*>(pRegProcess->PostStepDoIt(t,step));
      s.capture(*change,target);
      sum+=s.score;
    }
    // P(i) = alpha/N + (1-alpha) s_i / sum(s). The likelihood
    // 1/(N P(i)) recovers the mean of the N original Geant4 outcomes.
    const double alpha=0.29;
    const double draw=G4UniformRand();
    double cdf=0;
    int selected=0;
    for (int i=0;i<n;++i) {
      cdf+=alpha/n+(1-alpha)*states[i].score/sum;
      if (draw<cdf || i==n-1) { selected=i; break; }
    }
    h->weight/=alpha+(1-alpha)*n*states[selected].score/sum;
    for (int i=0;i<n;++i)
      if (i==selected) states[i].restore(*change);
      else states[i].discard();
    return change;
  }
};
}

G4VEmProcess* unwrappedEM(G4VProcess* p) {
  if (auto* b=dynamic_cast<Bias*>(p)) return b->original();
  return dynamic_cast<G4VEmProcess*>(p);
}
void installScatterBias(const calib::Settings& cfg) {
  auto* pm=G4Gamma::Gamma()->GetProcessManager();
  std::vector<G4VEmProcess*> all;
  for (int i=0;i<pm->GetProcessListLength();++i)
    if (auto* p=dynamic_cast<G4VEmProcess*>((*pm->GetProcessList())[i])) all.push_back(p);
  if (all.size()!=4) throw std::runtime_error("Need four independent gamma processes");
  for (auto* p:all) {
    pm->RemoveProcess(p);
    pm->AddDiscreteProcess(new Bias(p,cfg));
  }
}
