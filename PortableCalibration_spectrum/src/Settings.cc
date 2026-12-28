#include "Settings.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace calib {
namespace {
void require(bool ok, const std::string& msg) {
  if (!ok) throw std::runtime_error(msg);
}
double number(const std::string& s) {
  std::istringstream in(s);
  double x;
  require((in>>x) && in.eof() && std::isfinite(x), "Invalid number: "+s);
  return x;
}
int integer(double x, int lo, int hi, const std::string& name) {
  require(x>=lo && x<=hi && x==std::floor(x),"Invalid integer for "+name);
  return static_cast<int>(x);
}
using Tokens=std::vector<std::string>;
template<class F> void readRows(const std::filesystem::path& path, F handle) {
  std::ifstream input(path);
  require(input.good(),"Cannot open "+path.string());
  std::string line;
  int n=0;
  while (std::getline(input,line)) {
    if (++n==1 && line.compare(0,3,"\xef\xbb\xbf")==0) line.erase(0,3);
    std::istringstream in(line.substr(0,line.find('#')));
    Tokens tokens;
    for (std::string s; in>>s;) tokens.push_back(s);
    if (tokens.empty()) continue;
    try { handle(tokens); }
    catch (const std::exception& e) {
      throw std::runtime_error(path.string()+":"+std::to_string(n)+": "+e.what());
    }
  }
  require(input.eof(),"Cannot read "+path.string());
}

class Fields {
  std::map<std::string,Tokens> rows;
public:
  explicit Fields(const std::filesystem::path& path) {
    readRows(path,[&](const Tokens& t) {
      require(rows.emplace(t[0],Tokens(t.begin()+1,t.end())).second,"Duplicate "+t[0]);
    });
  }
  Tokens take(const std::string& key,std::size_t n) {
    auto it=rows.find(key);
    require(it!=rows.end(),"Missing key "+key);
    require(it->second.size()==n,"Expected "+std::to_string(n)+" values for "+key);
    auto v=std::move(it->second);
    rows.erase(it);
    return v;
  }
  template<std::size_t N> Row<N> row(const std::string& key, std::size_t positive=0) {
    auto t=take(key,N);
    Row<N> v;
    for (std::size_t i=0;i<N;++i) {
      v[i]=number(t[i]);
      require(i>=positive || v[i]>0,"Expected positive dimension in "+key);
    }
    return v;
  }
  double value(const std::string& key) { return row<1>(key)[0]; }
  void finish() const {
    if (!rows.empty()) throw std::runtime_error("Unknown key "+rows.begin()->first);
  }
};
template<std::size_t N> void checkMix(const Row<N>& r) {
  double sum=0;
  for (std::size_t i=1;i<N;++i) sum+=r[i];
  require(std::abs(sum-1)<1e-9,"Material fractions must sum to 1");
}

Model loadModel(const std::filesystem::path& path) {
  Fields f(path);
  Model m{};
  m.diameter=f.value("pipe_inner_diameter");
  m.wall=f.value("pipe_wall");
  m.length=f.value("pipe_length");
  m.gap=f.value("gap");
  m.insulation=f.value("insulation");
  m.insulationMaterial=f.take("insulation_material",1)[0];
  m.closed=integer(f.value("shutter_closed"),0,1,"shutter_closed")!=0;
  m.nose=f.value("nose_z");
  m.worldSide=f.value("world_min_side");
  m.margin=f.value("world_margin");
  auto shape=f.take("source_shape",1)[0];
  require(shape=="point" || shape=="layer","source_shape must be point or layer");
  m.layer=shape=="layer";
  m.sourceLength=f.value("source_length");
  m.depth=f.value("source_depth");
  m.inset=f.value("point_inset");
  require(m.diameter>0 && m.wall>0 && m.length>0 && m.gap>=0 && m.insulation>=0
          && m.worldSide>0 && m.margin>0,"Invalid pipe, world or gap dimensions");
  if (m.layer) require(m.sourceLength>0 && m.sourceLength<=m.length &&
                       m.depth>0 && m.depth<=m.inner(),"Source layer outside water");
  else require(m.inset>0 && m.inset<m.inner(),"point_inset must be inside water");
  m.box=f.row<5>("case",5);
  require(m.box[4]<std::min({m.box[0],m.box[1],m.box[3]}),"Case wall too thick");
  for (int i=0;i<7;++i) {
    auto& r=m.rings[i];
    r=f.row<4>("ring"+std::to_string(i+1),3);
    require(r[0]<r[1],"Invalid shield ring");
  }
  m.shutter=f.row<7>("shutter",4);
  m.probe=f.row<4>("probe",4);
  require(m.probe[0]>m.probe[2] && m.probe[1]>m.probe[3],"Invalid recess");
  m.finThickness=f.row<1>("fin_thickness",1)[0];
  for (int i=0;i<5;++i) {
    auto& s=m.slots[i];
    s=f.row<7>("slot"+std::to_string(i+1),2);
    integer(s[6],0,10000,"fin count");
    require(s[5]>=m.finThickness && s[2]<0 && -s[2]>=s[0] &&
            s[4]-m.finThickness/2>=s[3]-s[1] &&
            s[4]+s[5]*(s[6]-1)+m.finThickness/2<=s[3]+s[1],"Invalid fin layout");
  }
  m.cavity=f.row<3>("cavity",2);
  m.extension=f.row<5>("extension",3);
  m.pocket=f.row<5>("pocket",3);
  for (int i=0;i<3;++i) {
    m.lower[i]=f.row<3>("lower"+std::to_string(i+1),2);
    m.supports[i]=f.row<6>("support"+std::to_string(i+1),3);
  }
  m.nylon=f.row<5>("nylon",3);
  m.fill=f.row<3>("fill_half",3);
  m.crystals=f.row<6>("crystals",3);
  const auto& c=m.crystals;
  for (int j=0;j<3;++j) require(m.fill[j]<m.nylon[j],"Fill exceeds nylon");
  require(c[0]/2<m.fill[0] && std::abs(c[3])+c[1]/2<m.fill[1] &&
          c[4]-c[2]/2 > -m.fill[2] && c[5]+c[2]/2<m.fill[2] &&
          c[5]-c[4]>=c[2],"Crystals overlap or extend outside the fill");
  require(m.pipeZ()-m.inner()>m.planeZ(),"Source must be in front of CZT");
  m.cztMix=f.row<4>("czt_mix",4);
  m.shieldMix=f.row<3>("shield_mix",3);
  checkMix(m.cztMix);
  checkMix(m.shieldMix);
  f.finish();
  return m;
}
} // namespace

Measurement loadMeasurement(const std::filesystem::path& path) {
  Fields f(path);
  const auto roi=f.row<2>("roi_keV");
  Measurement m{roi[0],roi[1],f.value("live_s"),f.value("gross_counts"),
                f.value("background_live_s"),f.value("background_counts"),
                f.value("yield_per_decay"),f.value("yield_se")};
  f.finish();
  require(m.low>=0 && m.high>m.low && m.live>0 && m.bgLive>0 &&
          m.gross>=0 && m.gross==std::floor(m.gross) && m.bg>=0 && m.bg==std::floor(m.bg) &&
          m.yield>0 && m.yieldError>=0,"Invalid measurement, exposure, counts or yield");
  return m;
}

double Response::fwhm(double e) const { return std::sqrt(a*a+b*e+(c*e)*(c*e)); }

Settings::Settings(Options options) : opt(std::move(options)),m(loadModel(opt.model)) {
  // Fraction of the remaining histories used for the intermediate plane.

  if (opt.trials<0) opt.trials=opt.mode==Mode::Hybrid && m.wall>=100 ? 32 : 0;
  require(opt.mode==Mode::Hybrid || !opt.trials,"--trials requires hybrid mode");
  if (opt.wallShare<0) opt.wallShare=opt.trials?0.12:(m.wall>=50 ? 0.5 : 0);
  if (opt.reverse<0) opt.reverse=opt.trials?0.12:0.45;
  if (opt.isotropic<0) opt.isotropic=opt.trials?0.25:0.5;
  Fields f(opt.czt);
  response={f.value("a"),f.value("b"),f.value("c"),
            integer(f.value("bins"),1,1000000,"bins"),f.value("max_keV"),f.value("window_half_keV")};
  f.finish();
  const auto& r=response;
  require(r.a>=0 && r.b>=0 && r.c>=0 && r.maximum>0 && r.window>0 &&
          std::isfinite(r.fwhm(r.maximum)),"Invalid CZT parameters");
  require(opt.band>0 && r.maximum/opt.band<=10000,"Invalid band width or more than 10000 bands");
  if (!opt.measurement.empty()) measurement=loadMeasurement(opt.measurement);
  else {
    measurement.low=opt.low;
    measurement.high=opt.high<0?r.maximum:opt.high;
  }
  double total=0;
  readRows(opt.source,[&](const Tokens& t) {
    require(t.size()==3,"Expected particle energy_keV intensity");
    require(t[0]=="gamma" || t[0]=="e-" || t[0]=="e+","Supported particles: gamma e- e+");
    const double e=number(t[1]), weight=number(t[2]);
    require(e>0 && weight>=0,"Energy must be positive and intensity nonnegative");
    if (!weight) return;
    total+=weight;
    lines.push_back({t[0],e,weight,total});
  });
  require(total>0 && std::isfinite(total),"Invalid total source intensity");
  for (auto& line:lines) {
    line.probability/=total;
    line.cdf/=total;
  }
}
std::size_t Settings::select(double u) const {
  auto it=std::upper_bound(lines.begin(),lines.end(),u,
    [](double x,const Line& l){return x<l.cdf;});
  return it==lines.end()?lines.size()-1:static_cast<std::size_t>(it-lines.begin());
}

const char* modeName(Mode m) {
  return m==Mode::Analog?"analog":m==Mode::Guided?"guided":"hybrid";
}
Options parse(int argc,char** argv) {
  Options o;
  for (int i=1;i<argc;++i) {
    const std::string key=argv[i];
    if (key=="--check") { o.check=true; continue; }
    require(++i<argc,"Missing value for "+key);
    const std::string s=argv[i];
    if (key=="--model") o.model=s;
    else if (key=="--source") o.source=s;
    else if (key=="--czt") o.czt=s;
    else if (key=="--measurement") o.measurement=s;
    else if (key=="--activity-from") o.from=s;
    else if (key=="--band-keV") o.band=number(s);
    else if (key=="--roi") {
      require(++i<argc,"Expected --roi LOW HIGH in keV");
      o.low=number(s); o.high=number(argv[i]);
      require(o.low>=0 && o.high>o.low,"Invalid ROI");
    }
    else if (key=="--out") o.out=s;
    else if (key=="--threads") o.threads=integer(number(s),1,1024,key);
    else if (key=="--events") o.events=integer(number(s),1,2000000000,key);
    else if (key=="--batches") o.batches=integer(number(s),1,10000,key);
    else if (key=="--trials") o.trials=integer(number(s),0,512,key);
    else if (key=="--seed") o.seed=integer(number(s),1,2147483646,key);
    else if (key=="--reverse") {
      o.reverse=number(s);
      require(o.reverse>0 && o.reverse<1,"Require 0 < reverse < 1");
    }
    else if (key=="--isotropic") {
      o.isotropic=number(s);
      require(o.isotropic>0 && o.isotropic<=1,"Require 0 < isotropic <= 1");
    }
    else if (key=="--wall-share") {
      o.wallShare=number(s);
      require(o.wallShare>=0 && o.wallShare<1,"Require 0 <= wall-share < 1");
    }
    else if (key=="--cut-mm") o.cut=number(s);
    else if (key=="--mode") {
      if (s=="analog") o.mode=Mode::Analog;
      else if (s=="guided") o.mode=Mode::Guided;
      else if (s=="hybrid") o.mode=Mode::Hybrid;
      else throw std::runtime_error("Mode must be analog, guided or hybrid");
    } else throw std::runtime_error("Unknown argument "+key);
  }
  require(o.events<=2000000000/o.batches && o.seed<=2147483647-o.batches,
          "Batch count exceeds total event or seed range");
  require(o.high<0 || o.measurement.empty(),"Use either --roi or the ROI in --measurement");
  require(o.cut>0,"Require positive cut");
  return o;
}
} // namespace calib
