#pragma once
#include <array>
#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

namespace calib {
template<std::size_t N> using Row = std::array<double, N>;

struct Model {
  double diameter, wall, length, gap, insulation, nose, worldSide, margin;
  std::string insulationMaterial;
  bool closed, layer;
  double sourceLength, depth, inset;
  Row<5> box;
  std::array<Row<4>,7> rings;
  Row<7> shutter;
  Row<4> probe;
  double finThickness;
  std::array<Row<7>,5> slots;
  Row<3> cavity;
  Row<5> extension, pocket;
  std::array<Row<3>,3> lower;
  std::array<Row<6>,3> supports;
  Row<5> nylon;
  Row<3> fill;
  Row<6> crystals;
  Row<4> cztMix;
  Row<3> shieldMix;

  double inner() const { return diameter/2; }
  double outer() const { return inner()+wall; }
  double pipeZ() const { return nose+box[2]+gap+insulation+outer(); }
  double centerY() const { return nylon[3]+crystals[3]; }
  double centerZ() const { return nose-probe[1]/2+cavity[2]+nylon[4]; }
  // Plane in air halfway from the forward crystal face to the fill boundary.
  double planeZ() const { return centerZ()+(crystals[5]+crystals[2]/2+fill[2])/2; }
};
struct Line { std::string particle; double energy, probability, cdf; };
struct Response {
  double a,b,c;
  int bins;
  double maximum, window;
  double fwhm(double kev) const;
};
enum class Mode { Analog, Guided, Hybrid };
struct Measurement {
  double low=0,high=0,live=0,gross=0,bgLive=0,bg=0,yield=0,yieldError=0;
};
Measurement loadMeasurement(const std::filesystem::path&);
struct Options {
  std::filesystem::path measurement,from;
  double band=100,low=0,high=-1;
  std::filesystem::path model="config/model.txt", source="config/source.txt",
                        czt="config/czt.txt", out="results";
  int events=100000, threads=0, seed=12345;
  Mode mode=Mode::Hybrid;
  double reverse=-1, isotropic=-1, cut=0.01, wallShare=-1;
  int trials=-1, batches=1;
  bool check=false;
};
struct Settings {
  Options opt;
  Model m;
  std::vector<Line> lines;
  Response response;
  Measurement measurement;
  explicit Settings(Options);
  std::size_t select(double u) const;
};
Options parse(int argc, char** argv);
const char* modeName(Mode);
} // namespace calib
