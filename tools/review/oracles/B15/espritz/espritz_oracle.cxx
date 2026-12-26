// Throw-away driver for the BRNN 3.01 library (Pollastri; public source in Porter5 scripts/Predict_BRNN, CC BY-NC-SA).
// Usage: espritz_oracle model.trained  dataset.txt  [cycles=2]
// dataset.txt (Sequence.h format): "<nseq> <attributes> <classes>" then per sequence "<name> <length> <u...> <y...>".
// Prints, per sequence: ">name length" then one line per residue with the NY class outputs (17 digits).
#include <cstdio>
#include <fstream>
#include <sstream>
#include <iostream>
#include "MModel.h"
#include "Sequence.h"
int main(int argc, char** argv) {
  if (argc < 3) { std::cerr << "usage\n"; return 1; }
  int cycles = argc > 3 ? atoi(argv[3]) : 2;
  std::stringstream def; def << "1\n" << argv[1] << "\n";
  MModel* M = new MModel(def);
  std::ifstream ts(argv[2]);
  std::streambuf* old = std::cout.rdbuf();
  std::ostringstream sink; std::cout.rdbuf(sink.rdbuf());   // the library prints progress to cout
  DataSet T(ts);
  std::cout.rdbuf(old);
  int NY = M->getClasses();
  for (int p = 0; p < T.length; p++) {
    Sequence* s = T.seq[p];
    M->predict_probs(s, cycles);
    printf(">%s %d\n", s->name, s->length);
    for (int t = 1; t <= s->length; t++) {
      for (int c = 0; c < NY; c++) printf(c ? "\t%.17g" : "%.17g", s->y_pred_probs[NY * t + c]);
      printf("\n");
    }
  }
  return 0;
}
