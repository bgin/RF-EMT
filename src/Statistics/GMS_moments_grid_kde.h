#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

// Composite Simpson's 1/3 rule over uniform spacing dx
double simpson_uniform(const std::vector<double>& y, double dx) {
    const std::size_t n = y.size() - 1; // number of intervals (must be even)
    double sum = y[0] + y[n];

    for (std::size_t i = 1; i < n; i += 2) {
        sum += 4.0 * y[i];
    }
    for (std::size_t i = 2; i < n - 1; i += 2) {
        sum += 2.0 * y[i];
    }
    return sum * (dx / 3.0);
}

// Example: Epanechnikov kernel
inline double epanechnikov_kernel(double u) {
    return (std::abs(u) <= 1.0) ? 0.75 * (1.0 - u * u) : 0.0;
}

template <typename Func, typename Kernel>
MomentsResult g_moments_grid_kde(Func g, Kernel K, const std::vector<double>& data,
                                 double h, double a, double b, std::size_t n_intervals = 20000) {
    if (n_intervals % 2 != 0) ++n_intervals; // Simpson's rule requires even intervals
    const std::size_t n_pts = n_intervals + 1;
    const double dx = (b - a) / static_cast<double>(n_intervals);
    const double inv_nh = 1.0 / (static_cast<double>(data.size()) * h);

    std::vector<double> x(n_pts), pdf(n_pts, 0.0), g_vals(n_pts), integrand(n_pts);

    // 1. Evaluate KDE and g(x) across grid
    for (std::size_t j = 0; j < n_pts; ++j) {
        x[j] = a + j * dx;
        g_vals[j] = g(x[j]);

        double density = 0.0;
        for (double xi : data) {
            density += K((x[j] - xi) / h);
        }
        pdf[j] = density * inv_nh;
    }

    // 2. Normalize PDF so 0th moment = 1.0 (handles boundary truncation)
    double mass = simpson_uniform(pdf, dx);
    for (double& p : pdf) p /= mass;

    // 3. Pass 1: Mean
    for (std::size_t j = 0; j < n_pts; ++j) integrand[j] = g_vals[j] * pdf[j];
    double mean = simpson_uniform(integrand, dx);

    // 4. Pass 2: Central moments
    for (std::size_t j = 0; j < n_pts; ++j) {
        double d = g_vals[j] - mean;
        integrand[j] = (d * d) * pdf[j];
    }
    double m2 = simpson_uniform(integrand, dx);

    for (std::size_t j = 0; j < n_pts; ++j) {
        double d = g_vals[j] - mean;
        integrand[j] = (d * d * d) * pdf[j];
    }
    double m3 = simpson_uniform(integrand, dx);

    for (std::size_t j = 0; j < n_pts; ++j) {
        double d = g_vals[j] - mean;
        integrand[j] = (d * d * d * d) * pdf[j];
    }
    double m4 = simpson_uniform(integrand, dx);

    double std_dev = std::sqrt(m2);
    return {mean, m2, m3 / (std_dev * std_dev * std_dev), (m4 / (m2 * m2)) - 3.0};
}

int unit_test() {
    std::vector<double> data = {1.2, 2.5, 2.7, 3.1, 4.8, 5.2};
    double h = 0.8;

    auto [min_it, max_it] = std::minmax_element(data.begin(), data.end());
    double a = *min_it - 2.0 * h; // Epanechnikov has compact support [-1, 1]
    double b = *max_it + 2.0 * h;

    auto g = [](double x) { return std::max(0.0, x - 3.0) * std::max(0.0, x - 3.0); };
    MomentsResult res = g_moments_grid_kde(g, epanechnikov_kernel, data, h, a, b, 20000);

    std::cout << "Mean:            " << res.mean << "\n"
              << "Variance:        " << res.variance << "\n"
              << "Skewness:        " << res.skewness << "\n"
              << "Excess Kurtosis: " << res.excess_kurtosis << "\n";
    return 0;
}

