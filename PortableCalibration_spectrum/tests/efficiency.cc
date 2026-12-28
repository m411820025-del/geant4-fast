#include "Efficiency.hh"
#include "Sampling.hh"
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
void check(bool condition,const char* what) {
  if (!condition) throw std::runtime_error(what);
}
void near(double x,double y,double tol=1e-11) { check(std::abs(x-y)<tol,"numerical mismatch"); }
}
int main() try {
  using namespace calib;
  // Normalization of the cos^6 proposal and the flight likelihood for
  // interaction anywhere in a slab plus survival to its back surface.
  double lobe=0,collision=0;
  constexpr int n=100000;
  const double f=0.2, depth=7;
  for (int i=0;i<n;++i) {
    const double u=(i+0.5)/n;
    lobe+=lobeRatio(2*u-1)/n;
    const double x=depth*u;
    collision+=depth*f*std::exp(-f*x)*std::exp(-(1-f)*x)/(f*n);
  }
  near(lobe,1,1e-8);
  near(collision+std::exp(-f*depth)*std::exp(-(1-f)*depth),1,1e-8);
  near(acceptance(100,0,100,110),1);
  near(acceptance(100,0,90,100),0);
  near(acceptance(100,5,95,105),0.682689492137086);
  check(acceptance(0,1,9,10)>0,"upper tail lost");
  Measurement m{50,700,100,1100,200,200,0.5,0.01};
  const auto a=activity(m,0.01,0.0001,0.001);
  near(a.net,10);
  near(a.bq,2000);
  near(a.bqError,2000*std::sqrt(0.115/100+0.01*0.01+0.02*0.02));
  check(activity(m,0,0,0).status=="insufficient_mc","no denominator");
  check(activity(m,0.01,0.001,0.01).status=="check_mc","large MC error");
  m.gross=90;
  check(activity(m,0.01,0.0001,0.001).status=="nonpositive_net","negative net counts");
  const auto file="invalid-measurement.txt";
  for (const auto* bad:{"live_s 0","live_s -10","live_s 10.2\nyield_se 1"}) {
    std::ofstream(file)<<"roi_keV 50 700\ngross_counts 10\nbackground_counts 2\n"
      "background_live_s 10\nyield_per_decay 1\nyield_se 0\n"<<bad<<'\n';
    bool rejected=false;
    try { loadMeasurement(file); } catch (const std::runtime_error&) { rejected=true; }
    check(rejected,"invalid measurement accepted");
  }
  std::filesystem::remove(file);
  Options opt;
  opt.low=50; opt.high=700;
  Settings cfg(opt);
  Efficiency a1(cfg),a2(cfg);
  a1.score(.2,50,3,false,false); a2.score(.4,662,6,true,false);
  a1.merge(a2);
  near(a1.deposited.sum,.6);
  near(a1.windows.front().tally.sum,.5,1e-9);
  near(a1.deposited.error(2),.1);
  a1.deposited.addBatch(.2); a1.deposited.addBatch(.4);
  near(a1.deposited.batchError(2,2),.1);
  double sum=0;
  for (const auto& t:a1.folded) sum+=t.sum;
  near(sum,.6);
  std::cout<<"Efficiency, activity, Gaussian and weighting checks passed\n";
  return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
