#include <Rcpp.h>
#include <cmath>

// Coordinate descent in whitened spline coordinates. The raw Gram matrix has
// only seven nonzero basis bands. Updating the raw residual score avoids
// expanding the full (p*K)-square whitened Gram matrix.
// [[Rcpp::export(name = ".ky_coefficients", rng = false)]]
Rcpp::NumericMatrix ky_coefficients(Rcpp::List bands, Rcpp::NumericMatrix score,
                                    Rcpp::List transforms, double penalty,
                                    double tau, int max_sweeps) {
    const int p = score.nrow(), k = score.ncol();
    Rcpp::NumericMatrix residual = Rcpp::clone(score);
    Rcpp::NumericMatrix eta(p,k), gamma(p,k);
    std::vector<Rcpp::NumericMatrix> gram, trans;
    for (int j=0; j<bands.size(); ++j) gram.emplace_back(bands[j]);
    for (int j=0; j<p; ++j) trans.emplace_back(transforms[j]);
    std::vector<double> z(k), change(k), weight(p, penalty);
    for (int dc=0; dc<30; ++dc) {
        double violation=0;
        for (int sweep=0; sweep<max_sweeps; ++sweep) {
            double largest=0, magnitude=0;
            if (sweep % 10 == 0) Rcpp::checkUserInterrupt();
            for (int j=0; j<p; ++j) {
                double norm2=0;
                for (int b=0; b<k; ++b) {
                    z[b]=eta(j,b);
                    for (int a=0; a<=b; ++a) z[b]+=trans[j](a,b)*residual(j,a);
                    norm2+=z[b]*z[b];
                }
                double factor=std::max(0.0,1-weight[j]/std::max(std::sqrt(norm2),1e-300));
                for (int b=0; b<k; ++b) {
                    double next=factor*z[b];
                    change[b]=next-eta(j,b);
                    eta(j,b)=next;
                    largest=std::max(largest,std::abs(change[b]));
                    magnitude=std::max(magnitude,std::abs(next));
                }
                for (int b=0; b<k; ++b) {
                    double delta=0;
                    for (int a=b; a<k; ++a) delta+=trans[j](b,a)*change[a];
                    if (delta == 0) continue;
                    gamma(j,b)+=delta;
                    for (int a=std::max(0,b-3); a<std::min(k,b+4); ++a) {
                        const Rcpp::NumericMatrix& block=gram[4*std::min(a,b)+std::abs(a-b)];
                        const double *column=block.begin()+j*p;
                        double *out=residual.begin()+a*p;
                        for (int i=0; i<p; ++i) out[i]-=column[i]*delta;
                    }
                }
            }
            if (largest>1e-7*(1+magnitude) && sweep+1<max_sweeps) continue;
            violation=0;
            for (int j=0; j<p; ++j) {
                double sq=0, norm2=0;
                for (int b=0; b<k; ++b) norm2+=eta(j,b)*eta(j,b);
                const double norm=std::sqrt(norm2);
                for (int b=0; b<k; ++b) {
                    double g=0;
                    for (int a=0; a<=b; ++a) g+=trans[j](a,b)*residual(j,a);
                    if (norm>1e-12) g-=weight[j]*eta(j,b)/norm;
                    sq+=g*g;
                }
                violation=std::max(violation,std::sqrt(sq)-(norm>1e-12 ? 0 : weight[j]));
            }
            if (violation<=1e-5) break;
        }
        if (violation>1e-5) Rcpp::stop("KY convex subproblem exceeded its KKT tolerance.");
        bool stable=true;
        for (int j=0; j<p; ++j) {
            double sq=0;
            for (int b=0; b<k; ++b) sq+=eta(j,b)*eta(j,b);
            double next=std::sqrt(sq)<=tau ? penalty : 0;
            stable=stable && next==weight[j]; weight[j]=next;
        }
        if (stable) {
            Rcpp::LogicalVector support(p);
            for (int j=0; j<p; ++j) {
                double norm2=0;
                for (int a=0; a<k; ++a) {
                    double value=0;
                    for (int b=a; b<k; ++b) value+=trans[j](a,b)*eta(j,b);
                    gamma(j,a)=value;
                    norm2+=eta(j,a)*eta(j,a);
                }
                support[j]=std::sqrt(norm2)>1e-10;
            }
            gamma.attr("support")=support;
            return gamma;
        }
    }
    Rcpp::stop("KY truncated group penalty failed to reach a stable active set.");
}
