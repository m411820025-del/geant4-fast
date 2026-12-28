#pragma once
#include "Settings.hh"
#include <cmath>

namespace calib {
constexpr double piValue=3.14159265358979323846;
// Mixture with a uniform component keeps both ends of the pipe in support.
inline double sampleX(double half,double scale,double u) {
  if (u<0.25) return (8*u-1)*half;
  return scale*std::tan((2*(u-0.25)/0.75-1)*std::atan(half/scale));
}
inline double axialWeight(double x,double half,double scale) {
  const double q=half*scale/((scale*scale+x*x)*std::atan(half/scale));
  return 1/(0.25+0.75*q);
}
// Probability density of isotropic rays hitting dA, divided by the uniform
// area density on the detector entrance rectangle.
inline double areaWeight(double area,double dz,double distance) {
  return area*dz/(4*piValue*distance*distance*distance);
}
// Density of the forward cos^6 lobe relative to isotropic emission.
inline double lobeRatio(double cosine) {
  const double c2=cosine*cosine;
  return cosine>0 ? 14*c2*c2*c2 : 0;
}
inline double mixedWeight(double isotropic,double areaRatio,bool inside) {
  if (!inside || isotropic==1) return 1/isotropic;
  return areaRatio/(isotropic*areaRatio+1-isotropic);
}
} // namespace calib
