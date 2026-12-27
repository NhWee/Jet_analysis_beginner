// Output file: <run name>.jets, native byte order. Per event
//   double weight; double eta, phi, id of the two outgoing partons of the hard process (6 values);
//   double number of particles n; then n x 6 float: pT, eta, phi, mass, charge, PDG id.
// Particle selection as in src/pythia_jets.py: final, no neutrinos, |eta| < 4, pT > 0.2 GeV.
#include "JetDump.h"
#include "ThePEG/EventRecord/Event.h"
#include "ThePEG/EventRecord/Particle.h"
#include "ThePEG/EventRecord/SubProcess.h"
#include "ThePEG/Repository/EventGenerator.h"
#include "ThePEG/Utilities/DescribeClass.h"
#include <cmath>
#include <stdexcept>
#include <vector>

using namespace ThePEG;
using namespace JetTools;

void JetDump::doinitrun() {
  AnalysisHandler::doinitrun();
  out_ = std::fopen((generator()->runName() + ".jets").c_str(), "wb");
  if (!out_) throw std::runtime_error("JetDump: cannot open the output file");
}

void JetDump::dofinish() {
  AnalysisHandler::dofinish();
  if (out_ && std::fclose(out_)) throw std::runtime_error("JetDump: error when closing the output file");
  out_ = nullptr;
}

void JetDump::analyze(tEventPtr event, long, int loop, int state) {
  if (loop > 0 || state != 0 || !event) return;
  const ParticleVector &hard = event->primarySubProcess()->outgoing();
  if (hard.size() != 2) throw std::runtime_error("JetDump: the hard process is not 2 -> 2");
  std::vector<double> head{event->weight()};
  for (const auto &p : hard) {
    head.push_back(p->momentum().eta());
    head.push_back(p->momentum().phi());
    head.push_back(double(p->id()));
  }
  std::vector<float> v;
  for (const auto &p : event->getFinalState()) {
    const long a = std::labs(p->id());
    if (a == 12 || a == 14 || a == 16) continue;
    const double pt = p->momentum().perp() / GeV;
    if (pt < 0.2) continue;
    const double eta = p->momentum().eta();
    if (std::abs(eta) > 4.0) continue;
    for (double x : std::initializer_list<double>{
                     pt, eta, p->momentum().phi(), p->momentum().m() / GeV,
                     double(p->data().iCharge()) / 3., double(p->id())})
      v.push_back(float(x));
  }
  head.push_back(double(v.size() / 6));
  if (std::fwrite(head.data(), sizeof(double), head.size(), out_) != head.size() ||
      std::fwrite(v.data(), sizeof(float), v.size(), out_) != v.size())
    throw std::runtime_error("JetDump: write error");
}

DescribeNoPIOClass<JetDump, AnalysisHandler> describeJetDump("JetTools::JetDump", "JetDump.so");
