#include "Sampling.hh"
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

void check(bool ok,const char* what) {
  if (!ok) throw std::runtime_error(what);
}
int main() try {
  calib::Options opt;
  calib::Settings s(opt);
  check(s.m.inner()==30 && s.m.outer()==40 && s.m.pipeZ()==-910,"default geometry");
  check(s.m.planeZ()>s.m.centerZ()+s.m.crystals[5]+s.m.crystals[2]/2,"scoring plane");
  check(std::abs(s.response.fwhm(662)-13.24)<1e-10,"FWHM");
  opt.source="test-lines.txt";
  std::ofstream(opt.source)<<"\xEF\xBB\xBF# example\r\ngamma 100 1\r\ne- 200 3 # beta\n"
                           "e+ 511 0\n";
  calib::Settings mix(opt);
  check(mix.lines.size()==2 && mix.select(0)==0 && mix.select(0.25)==1 &&
        mix.lines[1].probability==0.75,"mixture normalization");
  for (const auto* bad:{"gamma 0 1","gamma 1 -1","gamma 1 0","gamma nan 1",
                        "proton 10 1","gamma 12 1 2","gamma 1",""}) {
    std::ofstream(opt.source)<<bad;
    bool rejected=false;
    try { calib::Settings invalid(opt); }
    catch (const std::runtime_error&) { rejected=true; }
    check(rejected,"invalid source accepted");
  }
  std::filesystem::remove(opt.source);
  double sum=0,second=0;
  for (int i=0;i<100000;++i) {
    const double x=calib::sampleX(1500,95,(i+0.5)/100000);
    const double w=calib::axialWeight(x,1500,95);
    sum+=w;
    second+=x*x*w;
  }
  check(std::abs(sum/100000-1)<1e-7 && std::abs(second/100000-750000)<1,
        "importance sampling of axial position");
  // Integrate the isotropic solid angle of a rectangular face and compare
  // against the closed form. Verify mixture likelihoods on and off the face.
  const double a=5,b=8,z=17;
  double p=0;
  for (int i=0;i<500;++i) for (int j=0;j<500;++j) {
    const double x=a*(i+0.5)/500,y=b*(j+0.5)/500;
    const double w=calib::areaWeight(4*a*b,z,std::sqrt(x*x+y*y+z*z));
    p+=w/250000;
    check(std::abs(calib::mixedWeight(0.3,w,true)*(0.3+0.7/w)-1)<1e-12,"angle density");
  }
  check(std::abs(p-std::atan(a*b/(z*std::sqrt(z*z+a*a+b*b)))/calib::piValue)<1e-8,
        "rectangle solid angle");
  check(calib::mixedWeight(0.25,1,false)==4,"off-axis support");
  std::cout<<"Configuration and sampling checks passed\n";
  return 0;
} catch (const std::exception& e) {
  std::cerr<<e.what()<<'\n';
  return 1;
}
