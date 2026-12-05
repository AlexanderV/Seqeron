#include <vector>
#include <cstdio>
#include <iostream>
#include "kmer_coverage_model.hpp"
int main() {
    size_t n;
    while (std::cin >> n) {
        std::vector<size_t> h(n);
        for (size_t i = 0; i < n; i++) std::cin >> h[i];
        if (n <= 10) { printf("NOFIT\n"); continue; }
        coverage_model::KMerCoverageModel m(h, 0.05, 0.999);
        m.Fit();
        printf("%d %zu %zu %zu %.17g %.17g\n", (int)m.converged(), m.GetErrorThreshold(), m.GetLowThreshold(), m.GetGenomeSize(), m.GetMeanCoverage(), m.GetSdCoverage());
    }
}
