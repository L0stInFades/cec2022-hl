#pragma once
// One fresh process per optimization. All candidates, including model probes,
// must pass this function. The driver stops the run via an exception.
double evaluate(const double* x);
void solve(int dim, int budget, unsigned seed);
