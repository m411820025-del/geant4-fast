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
#include "B1RunAction.hh"
#include "Efficiency.hh"
#include "B1PrimaryGeneratorAction.hh"

#include "G4Run.hh"
#include "Randomize.hh"
#if __has_include("tools/histo/h1d.hh")
#include "tools/histo/h1d.hh"
#include "tools/wroot/file.hh"
#include "tools/wroot/to.hh"
#else
#include "tools/histo/h1d"
#include "tools/wroot/file"
#include "tools/wroot/to"
#endif

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace {
double error(double sum,double sum2,double n) {
  if (n<2 || sum2==0) return std::numeric_limits<double>::quiet_NaN();
  return std::sqrt(std::max(0.,sum2-sum*sum/n)/(n*(n-1)));
}
struct Score {
  double sum=0, sum2=0;
  void add(double w) { sum+=w; sum2+=w*w; }
  void merge(const Score& o) { sum+=o.sum; sum2+=o.sum2; }
};
struct Counts {
  int emitted=0, probes=0, hits=0, reverseHits=0, wallHits=0, wallProbes=0;
  Score deposited, rawPeak, measuredPeak, directPeak;
  void merge(const Counts& o) {
    emitted+=o.emitted;
    probes+=o.probes;
    hits+=o.hits;
    reverseHits+=o.reverseHits;
    wallHits+=o.wallHits;
    wallProbes+=o.wallProbes;
    deposited.merge(o.deposited);
    rawPeak.merge(o.rawPeak);
    measuredPeak.merge(o.measuredPeak);
    directPeak.merge(o.directPeak);
  }
};
std::ofstream output(const std::filesystem::path& file) {
  std::ofstream out(file);
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out<<std::setprecision(15);
  return out;
}
}

class SpectrumRun final : public G4Run {
 public:
  explicit SpectrumRun(const calib::Settings& cfg)
    : ideal("CZT deposited energy;keV;weighted pulses",cfg.response.bins,0,cfg.response.maximum),
      measured("CZT measured energy;keV;weighted pulses",cfg.response.bins,0,cfg.response.maximum),
      lines(cfg.lines.size()),efficiency(cfg) {}

  void Merge(const G4Run* other) override {
    const auto& r=*static_cast<const SpectrumRun*>(other);
    if (!ideal.add(r.ideal) || !measured.add(r.measured))
      throw std::runtime_error("Incompatible worker histograms");
    for (std::size_t i=0;i<lines.size();++i) lines[i].merge(r.lines[i]);
    efficiency.merge(r.efficiency);
    G4Run::Merge(other);
  }
  tools::histo::h1d ideal, measured;
  std::vector<Counts> lines;
  calib::Efficiency efficiency;
};

G4Run* B1RunAction::GenerateRun() {
  current=new SpectrumRun(cfg);
  return current;
}

void B1RunAction::record(const History& h,double energy) {
  if (h.remaining>0 || !std::isfinite(h.weight) || h.weight<0)
    throw std::runtime_error("Incomplete adjoint ray or invalid likelihood ratio");
  auto& line=current->lines[h.line];
  ++line.emitted;
  if (h.reverse) ++line.probes;
  if (h.wall) ++line.wallProbes;
  if (h.exclude || energy<=0 || h.weight==0) return;
  ++line.hits;
  if (h.reverse) ++line.reverseHits;
  if (h.wall) ++line.wallHits;
  line.deposited.add(h.weight);
  const auto& response=cfg.response;
  const double e0=cfg.lines[h.line].energy;
  // Full absorption can differ by a few rounding bits in the sum of steps.
  // Make a line on a bin boundary fall on the same side across compilers.
  if (std::abs(energy-e0)<1e-10) energy=e0;
  const double sigma=response.fwhm(energy)/2.3548200450309493;
  const double measured=sigma>0?G4RandGauss::shoot(energy,sigma):energy;
  current->efficiency.score(h.weight,energy,sigma,h.reverse,h.wall);
  current->ideal.fill(energy,h.weight);
  current->measured.fill(measured,h.weight);
  if (std::abs(energy-e0)<=response.window) {
    line.rawPeak.add(h.weight);
    if (h.reverse && !h.wall) line.directPeak.add(h.weight);
  }
  if (std::abs(measured-e0)<=response.window) line.measuredPeak.add(h.weight);
}

void B1RunAction::EndOfRunAction(const G4Run* run) {
  if (!IsMaster()) return;
  const auto& part=*static_cast<const SpectrumRun*>(run);
  if (part.GetNumberOfEvent()!=cfg.opt.events)
    throw std::runtime_error("Incomplete batch");
  if (!accumulated) accumulated=std::make_shared<SpectrumRun>(cfg);
  accumulated->Merge(&part);
  ++batches;
  const auto& data=*accumulated;
  const int n=data.GetNumberOfEvent();
  int total=0;
  for (const auto& line:data.lines) total+=line.emitted;
  if (total!=n || n!=cfg.opt.events*batches) throw std::runtime_error("Run incomplete");
  accumulated->efficiency.batch(cfg,part.efficiency,batches);
  if (batches<cfg.opt.batches) return;
  const auto& opt=cfg.opt;
  auto csv=output(opt.out/"spectrum.csv");
  csv<<"bin,center_keV,ideal_per_primary,ideal_se,measured_per_primary,measured_se,folded_per_primary,folded_se\n";
  const auto& r=cfg.response;
  for (int i=-1;i<=r.bins;++i) {
    const int k=i<0?-2:(i==r.bins?-1:i);
    if (i<0) csv<<"underflow,";
    else if (i==r.bins) csv<<"overflow,";
    else csv<<i<<','<<(i+0.5)*r.maximum/r.bins;
    for (const auto* hist:{&data.ideal,&data.measured}) {
      const double y=hist->bin_height(k);
      const double e=hist->bin_error(k);
      csv<<','<<y/n<<','<<error(y,e*e,n);
    }
    const auto& folded=data.efficiency.folded[i+1];
    csv<<','<<folded.sum/n<<','<<folded.error(n)<<'\n';
  }
  csv.close();
  auto peaks=output(opt.out/"peaks.csv");
  peaks<<"particle,energy_keV,probability,events,reverse_probes,positive_histories,"
         "detection,detection_se,ideal_window,ideal_se,measured_window,measured_se,"
         "direct_ideal_window,forward_positive_histories,wall_probes,wall_positive_histories\n";
  for (std::size_t i=0;i<data.lines.size();++i) {
    const auto& l=cfg.lines[i];
    const auto& counts=data.lines[i];
    const double count=counts.emitted;
    peaks<<l.particle<<','<<l.energy<<','<<l.probability<<','<<counts.emitted
         <<','<<counts.probes<<','<<counts.hits;
    for (const auto& score:{counts.deposited,counts.rawPeak,counts.measuredPeak})
      peaks<<','<<(count?score.sum/count:std::numeric_limits<double>::quiet_NaN())
           <<','<<error(score.sum,score.sum2,count);
    peaks<<','<<(count?counts.directPeak.sum/count:std::numeric_limits<double>::quiet_NaN())
         <<','<<counts.hits-counts.reverseHits<<','<<counts.wallProbes<<','<<counts.wallHits<<'\n';
    G4cout<<l.particle<<" "<<l.energy<<" keV: "<<counts.emitted
          <<" events, "<<counts.probes<<" adjoint probes, "<<counts.hits<<" positive histories"<<G4endl;
    if (counts.probes>0 && counts.hits-counts.reverseHits<30)
      G4cerr<<"Warning: few forward contributions for "<<l.energy
            <<" keV. The scattered continuum and its uncertainty may be poorly sampled."
            <<G4endl;
  }
  peaks.close();
  tools::wroot::file root(G4cout,(opt.out/"spectrum.root").string());
  unsigned int written=0;
  if (!tools::wroot::to(root.dir(),data.ideal,"Edep_Weight") ||
      !tools::wroot::to(root.dir(),data.measured,"Emeas_Weight") || !root.write(written))
    throw std::runtime_error("Could not write spectrum.root");
  root.close();
  data.efficiency.write(cfg,n);
}
