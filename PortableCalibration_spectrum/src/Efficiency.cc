#include "Efficiency.hh"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace calib {
namespace {
constexpr double missing=std::numeric_limits<double>::quiet_NaN();
const std::string header="quantity,low_keV,high_keV,events,absolute_efficiency,mc_se,relative_se,effective_histories,max_share,batch_se,batches";
std::ofstream stream(const std::filesystem::path& file) {
  std::ofstream s(file);
  s.exceptions(std::ios::badbit|std::ios::failbit);
  s<<std::setprecision(17);
  return s;
}
void report(const Options& opt,const Measurement& m,double eff,double se,double share) {
  auto out=stream(opt.out/"activity.csv");
  const auto a=activity(m,eff,se,share);
  out<<"status,low_keV,high_keV,gross_counts,live_s,background_counts,background_live_s,"
       "yield_per_decay,yield_se,net_cps,net_cps_se,absolute_efficiency,mc_se,"
       "counts_per_decay,activity_Bq,activity_se_Bq\n"
     <<a.status<<','<<m.low<<','<<m.high<<','<<m.gross<<','<<m.live<<','<<m.bg<<','
     <<m.bgLive<<','<<m.yield<<','<<m.yieldError<<','<<a.net<<','<<a.netError
     <<','<<eff<<','<<se<<','<<m.yield*eff<<','<<a.bq<<','<<a.bqError<<'\n';
  out.close();
  std::cout<<"Activity: "<<a.bq<<" +/- "<<a.bqError<<" Bq ("<<a.status<<")\n";
}
}
void Tally::add(double w) {
  sum+=w; squares+=w*w; largest=std::max(largest,w);
}
void Tally::merge(const Tally& b) {
  sum+=b.sum; squares+=b.squares; largest=std::max(largest,b.largest);
}
double Tally::error(double n) const {
  return n>1 && squares>0 ? std::sqrt(std::max(0.,squares-sum*sum/n)/(n*(n-1))) : missing;
}
// Exact conditional Gaussian probability, including both tails. The two
// sides of the mean use complementary CDFs to avoid subtracting two ones.
double acceptance(double e,double sigma,double low,double high) {
  if (!sigma) return e>=low && e<high ? 1 : 0;
  const double a=(low-e)/(std::sqrt(2.)*sigma), b=(high-e)/(std::sqrt(2.)*sigma);
  return 0.5*(a>0 ? std::erfc(a)-std::erfc(b) : std::erfc(-b)-std::erfc(-a));
}
Efficiency::Efficiency(const Settings& s)
  :folded(s.response.bins+2),binWidth(s.response.maximum/s.response.bins) {
  const auto& m=s.measurement;
  windows.push_back({"roi",m.low,m.high,{}});
  const double limit=s.response.maximum;
  const int count=static_cast<int>(std::ceil(limit/s.opt.band));
  for (int i=0;i<count;++i)
    windows.push_back({"band",i*s.opt.band,std::min(limit,(i+1)*s.opt.band),{}});
  for (const auto& line:s.lines)
    windows.push_back({"line_roi",std::max(0.,line.energy-s.response.window),line.energy+s.response.window,{}});
}
void Efficiency::score(double w,double energy,double sigma,bool reverse,bool inWall) {
  deposited.add(w);
  (reverse?(inWall?wall:face):forward).add(w);
  for (auto& win:windows) win.tally.add(w*acceptance(energy,sigma,win.low,win.high));
  // Conditional expectation per channel instead of one random Gaussian
  // draw. Keep the independent random-draw histogram for comparison.
  const int bins=static_cast<int>(folded.size())-2;
  const double inf=std::numeric_limits<double>::infinity();
  auto bin=[&](double e) {
    return static_cast<int>(std::clamp(e/binWidth,0.,static_cast<double>(bins)));
  };
  if (!sigma) {
    folded[1+bin(energy)].add(w);
    return;
  }
  folded.front().add(w*acceptance(energy,sigma,-inf,0));
  folded.back().add(w*acceptance(energy,sigma,bins*binWidth,inf));
  // Less than 4e-33 per event outside +/-12 sigma.
  const int last=std::min(bins-1,bin(energy+12*sigma));
  for (int i=bin(energy-12*sigma);i<=last;++i)
    folded[i+1].add(w*acceptance(energy,sigma,i*binWidth,(i+1)*binWidth));
}
void Efficiency::merge(const Efficiency& b) {
  for (std::size_t i=0;i<folded.size();++i) folded[i].merge(b.folded[i]);
  deposited.merge(b.deposited); face.merge(b.face); wall.merge(b.wall); forward.merge(b.forward);
  for (std::size_t i=0;i<windows.size();++i) windows[i].tally.merge(b.windows[i].tally);
}
double Tally::batchError(double events,int count) const {
  if (count<2 || !sum) return missing;
  const double mean=sum/events;
  return std::sqrt(std::max(0.,batchSquares/count-mean*mean)/(count-1));
}
void Efficiency::batch(const Settings& cfg,const Efficiency& part,int index) {
  const auto& opt=cfg.opt;
  std::ofstream log(opt.out/"convergence.csv",index==1?std::ios::trunc:std::ios::app);
  log.exceptions(std::ios::badbit|std::ios::failbit);
  if (index==1)
    log<<"batch,seed,quantity,low_keV,high_keV,batch_efficiency,cumulative_efficiency,mc_se,batch_se,max_share\n";
  log<<std::setprecision(17);
  const int n=index*opt.events;
  auto row=[&](const std::string& name,Tally& t,const Tally& b,double lo=missing,double hi=missing) {
    t.addBatch(b.sum/opt.events);
    log<<index<<','<<opt.seed+index-1<<','<<name<<','<<lo<<','<<hi<<','<<b.sum/opt.events
       <<','<<t.sum/n<<','<<t.error(n)<<','<<t.batchError(n,index)<<','<<(t.sum?t.largest/t.sum:missing)<<'\n';
  };
  row("total",deposited,part.deposited);
  for (std::size_t i=0;i<windows.size();++i) {
    auto& w=windows[i];
    row(w.name,w.tally,part.windows[i].tally,w.low,w.high);
  }
  row("face_part",face,part.face); row("wall_part",wall,part.wall); row("forward_part",forward,part.forward);
  log.close();
  std::cout<<"Batch "<<index<<"/"<<opt.batches<<": total "<<deposited.sum/n
           <<", ROI "<<windows.front().tally.sum/n<<std::endl;
}
void Efficiency::write(const Settings& cfg,int n) const {
  const auto& opt=cfg.opt;
  auto out=stream(opt.out/"efficiency.csv");
  out<<header<<'\n';
  auto row=[&](const std::string& name,const Tally& t,double lo=missing,double hi=missing) {
    const double mean=t.sum/n, se=t.error(n);
    out<<name<<','<<lo<<','<<hi<<','<<n<<','<<mean<<','<<se<<','<<(mean?se/mean:missing)
       <<','<<(t.squares?t.sum*t.sum/t.squares:0)<<','<<(t.sum?t.largest/t.sum:missing)
       <<','<<t.batchError(n,opt.batches)<<','<<opt.batches<<'\n';
  };
  row("total",deposited);
  for (const auto& w:windows) row(w.name,w.tally,w.low,w.high);
  row("face_part",face); row("wall_part",wall); row("forward_part",forward);
  out.close();
  const auto& roi=windows.front().tally;
  std::cout<<"Absolute efficiency, Edep > 0: "<<deposited.sum/n<<" +/- "<<deposited.error(n)
           <<"\nAbsolute efficiency, measured ROI: "<<roi.sum/n<<" +/- "<<roi.error(n)<<'\n';
  if (!opt.measurement.empty())
    report(opt,cfg.measurement,roi.sum/n,std::max(roi.error(n),roi.batchError(n,opt.batches)),roi.sum?roi.largest/roi.sum:missing);
  else {
    auto empty=stream(opt.out/"activity.csv");
    empty<<"status\nno_measurement\n";
    empty.close();
  }
  for (const auto* t:{&deposited,&roi}) {
    if (!t->sum || !std::isfinite(t->error(n)) || std::max(t->error(n),t->batchError(n,opt.batches))*n>0.05*t->sum || t->largest>0.02*t->sum) {
      std::cerr<<"Warning: total or ROI efficiency poorly sampled. Repeat with independent seeds.\n";
      break;
    }
  }
}
Estimate activity(const Measurement& m,double eff,double se,double share) {
  const double net=m.gross/m.live-m.bg/m.bgLive;
  const double err=std::hypot(std::sqrt(m.gross)/m.live,std::sqrt(m.bg)/m.bgLive);
  if (!(eff>0) || !std::isfinite(eff) || !(se>=0) || !std::isfinite(se) ||
      !std::isfinite(share) || share<0 || share>1)
    return {net,err,missing,missing,"insufficient_mc"};
  if (!(net>0)) return {net,err,missing,missing,"nonpositive_net"};
  const double a=net/(eff*m.yield);
  const double u=a*std::hypot(err/net,se/eff,m.yieldError/m.yield);
  if (!std::isfinite(a) || !std::isfinite(u)) throw std::runtime_error("Activity out of range");
  std::string status=(se>0.05*eff || share>0.02)?"check_mc":"estimate";
  if (net<3*err) status+="_weak_net";
  return {net,err,a,u,status};
}
void recalculate(const Options& opt) {
  if (opt.measurement.empty()) throw std::runtime_error("--activity-from requires --measurement");
  const auto m=loadMeasurement(opt.measurement);
  std::ifstream file(opt.from);
  std::string line;
  if (!std::getline(file,line) || line.substr(0,line.find('\r'))!=header)
    throw std::runtime_error("Expected an efficiency.csv from this program");
  while (std::getline(file,line)) {
    if (line.rfind("roi,",0)!=0) continue;
    std::replace(line.begin(),line.end(),',',' ');
    std::istringstream r(line);
    std::string kind;
    double lo,hi,eff,se,rel,ess,share;
    int n;
    if (!(r>>kind>>lo>>hi>>n>>eff) || lo!=m.low || hi!=m.high || n<1)
      throw std::runtime_error("Measurement ROI must exactly match efficiency.csv ROI");
    if (!eff || n<2) se=share=missing;
    else {
      std::string batchError;
      int batches;
      if (!(r>>se>>rel>>ess>>share>>batchError>>batches) || batches<1)
        throw std::runtime_error("Invalid efficiency row");
      if (batches>1) {
        std::istringstream parse(batchError);
        double e;
        if (!(parse>>e) || !parse.eof() || e<0) throw std::runtime_error("Invalid batch error");
        se=std::max(se,e);
      }
    }
    std::filesystem::create_directories(opt.out);
    report(opt,m,eff,se,share);
    return;
  }
  throw std::runtime_error("Missing ROI");
}
} // namespace calib
