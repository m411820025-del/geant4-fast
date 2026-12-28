#pragma once
#include "Settings.hh"
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace calib {
struct Tally {
  double sum=0, squares=0, largest=0;
  double batchSquares=0;
  void addBatch(double mean) { batchSquares+=mean*mean; }
  double batchError(double events,int batches) const;
  void add(double x);
  void merge(const Tally& other);
  double error(double n) const;
};
struct Window {
  std::string name;
  double low,high;
  Tally tally;
};
struct Efficiency {
  explicit Efficiency(const Settings&);
  Tally deposited,face,wall,forward;
  std::vector<Window> windows;
  std::vector<Tally> folded;
  double binWidth;
  void score(double w,double energy,double sigma,bool reverse,bool inWall);
  void merge(const Efficiency&);
  void batch(const Settings&,const Efficiency&,int index);
  void write(const Settings& cfg,int n) const;
};
double acceptance(double e,double sigma,double low,double high);
struct Estimate {
  double net,netError,bq,bqError;
  std::string status;
};
Estimate activity(const Measurement& m,double efficiency,double se,double maxShare);
void recalculate(const Options&);
} // namespace calib
