#include "ReverseTransport.hh"
#include "ScatterBias.hh"
#include "B1PrimaryGeneratorAction.hh"

#include "G4AdjointGamma.hh"
#include "G4Gamma.hh"
#include "G4MaterialCutsCouple.hh"
#include "G4ProcessManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4VEmProcess.hh"

#include <algorithm>
#include <cmath>
#include <stdexcept>

// Reciprocity for the uncollided term: the extinction integral along the
// adjoint ray equals that along the forward ray. Query the actual worker's
// individual forward gamma processes, using the same material/cuts couple.
double ReverseTransport::attenuation(const G4MaterialCutsCouple* couple) {
  const auto key=std::make_pair(history.line,couple->GetIndex());
  auto it=cache.find(key);
  if (it!=cache.end()) return it->second;
  auto* pm=G4Gamma::Gamma()->GetProcessManager();
  const double energy=cfg.lines[history.line].energy*keV;
  double mu=0;
  int processes=0;
  for (int i=0;i<pm->GetProcessListLength();++i) {
    auto* p=(*pm->GetProcessList())[i];
    if (p->GetProcessType()==fTransportation) continue;
    auto* em=unwrappedEM(p);
    if (!em || !pm->GetProcessActivation(i))
      throw std::runtime_error("Hybrid mode requires separate, active gamma EM processes");
    mu+=em->GetCrossSection(energy,couple);
    ++processes;
  }
  if (processes!=4 || !(mu>=0) || !std::isfinite(mu))
    throw std::runtime_error("Invalid gamma attenuation. Check the EM physics list");
  cache.emplace(key,mu);
  return mu;
}

void ReverseTransport::UserSteppingAction(const G4Step* step) {
  auto& h=history;
  auto* track=step->GetTrack();
  if (track->GetParentID()!=0) return;
  if (h.reverse && track->GetDefinition()==G4AdjointGamma::Definition()) {
    const double distance=std::min(h.remaining,step->GetStepLength());
    const double mu=attenuation(step->GetPreStepPoint()->GetMaterialCutsCouple());
    h.weight*=std::exp(-mu*distance);
    h.remaining-=distance;
    if (h.remaining<=0) track->SetTrackStatus(fStopAndKill);
    return;
  }
  if (h.rateDifference!=0) {
    h.weight*=std::exp(-h.rateDifference*step->GetStepLength());
    h.rateDifference=0;
  }
  if (h.testDirect) {
    // Partition by the FIRST physical collision. Rayleigh is a collision
    // even though its energy change can be zero. Ignore the whole forward
    // history if its direct prefix was already integrated in reverse.
    const auto* post=step->GetPostStepPoint();
    if (post->GetPosition().z()<=h.exclusionZ) {
      h.exclude=true;
      h.testDirect=false;
      track->SetTrackStatus(fStopAndKill);
    } else if (post->GetProcessDefinedStep() &&
               post->GetProcessDefinedStep()->GetProcessType()!=fTransportation) {
      h.testDirect=false;
    }
  }
}
