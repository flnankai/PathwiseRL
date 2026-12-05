#include <Rcpp.h>
#include <cmath>

// Left-endpoint Euler updates over one chunk. The final state initializes
// the next chunk. Each observation contains five Euler increments.
// [[Rcpp::export(name = ".simulation_advance")]]
Rcpp::List simulation_advance(int start, double dt, Rcpp::List parameters,
                              Rcpp::List initial, Rcpp::NumericVector pulse,
                              Rcpp::NumericMatrix vol, Rcpp::NumericMatrix x_noise,
                              Rcpp::NumericMatrix beta_noise,
                              Rcpp::NumericVector z_vol, Rcpp::NumericVector z_noise) {
    using namespace Rcpp;
    const int size = vol.nrow(), p = vol.ncol(), s = beta_noise.ncol();
    const int observations = size / 5;
    const double root_dt = std::sqrt(dt);
    const NumericVector kx = parameters["kx"], tx = parameters["tx"];
    const NumericVector eta = parameters["eta"], mu = parameters["mu"];
    const NumericVector kb = parameters["kb"], tb = parameters["tb"];
    const NumericVector sig = parameters["sig"], rho = parameters["rho"];
    NumericVector vx = clone(as<NumericVector>(initial["vx"]));
    NumericVector beta = clone(as<NumericVector>(initial["beta"]));
    double vz = as<double>(initial["vz"]);
    NumericMatrix dx(observations, p), first(observations, s), second(observations, s);
    NumericVector dy(observations);
    NumericVector cumulative_x = clone(as<NumericVector>(initial["cumulative_x"]));
    NumericVector last_x = clone(cumulative_x);
    double cumulative_y = as<double>(initial["cumulative_y"]);
    double last_y = cumulative_y;
    NumericVector orthogonal(p);
    for (int j = 0; j < p; ++j) orthogonal[j] = std::sqrt(1.0 - rho[j] * rho[j]);
    const double pi = std::acos(-1.0);
    for (int i = 0; i < size; ++i) {
        const int row = i / 5;
        double signal = 0.0;
        for (int j = 0; j < p; ++j) {
            const double v = std::sqrt(std::abs(vx[j]));
            const double shock = rho[j] * vol(i, j) + orthogonal[j] * x_noise(i, j);
            const double increment = mu[j] * dt + v * root_dt * shock;
            cumulative_x[j] += increment;
            vx[j] += kx[j] * (tx[j] - vx[j]) * dt + eta[j] * v * root_dt * vol(i, j);
            if (j < s) {
                double b = beta[j];
                if (j == 3 && pulse.size() == 3) {
                    const double t = (start + i) * dt;
                    b = 0.0;
                    if (t >= pulse[0] && t <= pulse[1]) {
                        const double wave = std::sin(pi * (t - pulse[0]) / (pulse[1] - pulse[0]));
                        b = pulse[2] * wave * wave;
                    }
                }
                signal += b * increment;
                first(row, j) += b * dt;
                second(row, j) += b * b * dt;
                const double diffusion = j == 0 ? std::sqrt(std::abs(beta[j])) : 1.0;
                beta[j] += kb[j] * (tb[j] - beta[j]) * dt +
                           sig[j] * diffusion * root_dt * beta_noise(i, j);
            }
        }
        const double v = std::sqrt(std::abs(vz));
        cumulative_y += signal + v * root_dt * z_noise[i];
        vz += 4.0 * (0.04 - vz) * dt + 0.3 * v * root_dt * z_vol[i];
        if ((i + 1) % 5 == 0) {
            for (int j = 0; j < p; ++j) {
                dx(row, j) = cumulative_x[j] - last_x[j];
                last_x[j] = cumulative_x[j];
            }
            dy[row] = cumulative_y - last_y;
            last_y = cumulative_y;
        }
    }
    return List::create(_["dx"] = dx, _["dy"] = dy, _["first"] = first, _["second"] = second,
                        _["state"] = List::create(_["vx"] = vx, _["beta"] = beta, _["vz"] = vz,
                                                 _["cumulative_x"] = cumulative_x, _["cumulative_y"] = cumulative_y));
}
