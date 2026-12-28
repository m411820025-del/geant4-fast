#pragma once
#include "G4UserSteppingAction.hh"
#include "Settings.hh"
#include <map>

class G4MaterialCutsCouple;
struct History;
class ReverseTransport final : public G4UserSteppingAction {
 public:
  ReverseTransport(const calib::Settings& s,History& h):cfg(s),history(h) {}
  void UserSteppingAction(const G4Step*) override;
 private:
  double attenuation(const G4MaterialCutsCouple*);
  const calib::Settings& cfg;
  History& history;
  std::map<std::pair<std::size_t,int>,double> cache;
};
