// Writes the visible final state of each event in a compact binary form (read by src/herwig_jets.py).
#ifndef JETDUMP_H
#define JETDUMP_H
#include "ThePEG/Handlers/AnalysisHandler.h"
#include <cstdio>

namespace JetTools {
class JetDump : public ThePEG::AnalysisHandler {
public:
  void analyze(ThePEG::tEventPtr event, long ieve, int loop, int state) override;
  static void Init() {}

protected:
  ThePEG::IBPtr clone() const override { return new_ptr(*this); }
  ThePEG::IBPtr fullclone() const override { return new_ptr(*this); }
  void doinitrun() override;
  void dofinish() override;

private:
  std::FILE *out_ = nullptr;
};
}  // namespace JetTools
#endif
