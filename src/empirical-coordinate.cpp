#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>

// Exact cyclic group minimization conditional on the other loading paths.
// [[Rcpp::export(name = ".emp_coordinate", rng = false)]]
Rcpp::NumericMatrix emp_coordinate(Rcpp::List grams, Rcpp::NumericMatrix scores,
                                   Rcpp::NumericMatrix start, Rcpp::NumericVector penalty,
                                   int sweeps) {
    using namespace Rcpp;
    NumericMatrix path = clone(start), residual = clone(scores);
    const int n = path.nrow(), p = path.ncol();
    std::vector<NumericMatrix> G;
    for (int i=0; i<n; ++i) {
        G.emplace_back(as<NumericMatrix>(grams[i]));
        for (int j=0; j<p; ++j)
            for (int v=0; v<p; ++v) residual(i,j) -= G[i](j,v)*path(i,v);
    }
    std::vector<double> partial(n), diagonal(n);
    for (int sweep=0; sweep<sweeps; ++sweep) {
        if (sweep % 32 == 0) checkUserInterrupt();
        for (int v=0; v<p; ++v) {
            double norm2 = 0;
            for (int i=0; i<n; ++i) {
                diagonal[i] = G[i](v,v);
                partial[i] = residual(i,v) + diagonal[i]*path(i,v);
                norm2 += partial[i]*partial[i];
            }
            const double size = std::sqrt(norm2), amount = penalty[v];
            double ridge = 0;
            if (size > amount && amount > 0) {
                double lo = (size-amount) / *std::max_element(diagonal.begin(),diagonal.end());
                double hi = (size-amount) / *std::min_element(diagonal.begin(),diagonal.end());
                for (int j=0; j<45; ++j) {
                    double r = 0.5*(hi+lo), eq = 0;
                    for (int i=0; i<n; ++i) {
                        const double term = partial[i]/(diagonal[i]*r+amount);
                        eq += term*term;
                    }
                    if (eq>1) lo=r; else hi=r;
                }
                ridge = amount/(0.5*(hi+lo));
            }
            for (int i=0; i<n; ++i) {
                const double fitted = size > amount ? partial[i]/(diagonal[i]+ridge) : 0;
                const double change = fitted-path(i,v);
                if (change != 0) {
                    for (int j=0; j<p; ++j) residual(i,j) -= G[i](j,v)*change;
                    path(i,v) = fitted;
                }
            }
        }
    }
    return path;
}
