#pragma once
namespace calib { struct Settings; }
class G4VProcess;
class G4VEmProcess;
void installScatterBias(const calib::Settings&);
G4VEmProcess* unwrappedEM(G4VProcess*);
