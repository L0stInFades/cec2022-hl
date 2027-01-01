#include <random>
#include "api.hpp"
#include "utils.h"
#include "optimizer.h"
extern std::mt19937 generator;
void cec22_test_func(double* x,double* value,int,int,int) { *value=evaluate(x); }
void solve(int dim,int maxFES,unsigned seed) {
    generator.seed(seed);
    // Disable internal early termination and output. The harness handles both,
    // stopping exactly on the first hit or the budget, also within a generation.
    int funNmbr=0;
    double fitAtOpt=0, FIT_ERROR=-1e100;
    std::vector<size_t> evalsToDump{size_t(maxFES+1)};
    #include "ide.inc"
}
