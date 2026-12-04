#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

struct MomentsResult {
    double mean;
    double variance;
    double skewness;
    double excess_kurtosis;
};

// Computes n-point Gauss-Hermite nodes and weights via Golub-Welsch algorithm
void gauss_hermite(int n, std::vector<double>& nodes, std::vector<double>& weights) {
    nodes.assign(n, 0.0);
    weights.assign(n, 0.0);
    std::vector<double> e(n, 0.0);

    // Subdiagonal of symmetric tridiagonal Jacobi matrix for Hermite polynomials
    for (int i = 0; i < n - 1; ++i) {
        e[i] = std::sqrt(0.5 * (i + 1));
    }
    weights[0] = 1.0;

    // Implicit QL algorithm to find eigenvalues (nodes) and first components of eigenvectors
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        int m = l;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = std::abs(nodes[m]) + std::abs(nodes[m + 1]);
                if (std::abs(e[m]) + dd == dd) break;
            }
            if (m != l) {
                if (++iter > 60) throw std::runtime_error("Gauss-Hermite QR failed to converge");
                double g = (nodes[l + 1] - nodes[l]) / (2.0 * e[l]);
                double r = std::hypot(g, 1.0);
                g = nodes[m] - nodes[l] + e[l] / (g + std::copysign(r, g));
                double s = 1.0, c = 1.0, p = 0.0;

                for (int i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    double b = c * e[i];
                    r = std::hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        nodes[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = nodes[i + 1] - p;
                    r = (nodes[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    nodes[i + 1] = g + p;
                    g = c * r - b;

                    double w_i = weights[i];
                    weights[i + 1] = s * w_i + c * weights[i + 1];
                    weights[i] = c * w_i - s * weights[i + 1];
                }
                if (r == 0.0 && m > l) continue;
                nodes[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }

    // Normalize weights so they sum to 1.0 (dividing out sqrt(pi))
    for (int i = 0; i < n; ++i) {
        weights[i] = weights[i] * weights[i];
    }
}

template <typename Func>
MomentsResult g_moments_gaussian_kde(Func g, const std::vector<double>& data, double h, int n_nodes = 40) {
    std::vector<double> nodes, weights;
    gauss_hermite(n_nodes, nodes, weights);

    const std::size_t n_data = data.size();
    const double scale = std::sqrt(2.0) * h;

    // Store g(x_i + sqrt(2)*h*z_j) to reuse across Pass 1 and Pass 2
    std::vector<double> g_vals(n_data * n_nodes);

    // Pass 1: Compute Mean E[g(X)]
    double mean = 0.0;
    for (std::size_t i = 0; i < n_data; ++i) {
        double local_sum = 0.0;
        for (int j = 0; j < n_nodes; ++j) {
            double x = data[i] + scale * nodes[j];
            double val = g(x);
            g_vals[i * n_nodes + j] = val;
            local_sum += val * weights[j];
        }
        mean += local_sum;
    }
    mean /= static_cast<double>(n_data);

    // Pass 2: Compute Central Moments (avoids catastrophic cancellation)
    double m2 = 0.0, m3 = 0.0, m4 = 0.0;
    for (std::size_t i = 0; i < n_data; ++i) {
        double s2 = 0.0, s3 = 0.0, s4 = 0.0;
        for (int j = 0; j < n_nodes; ++j) {
            double diff = g_vals[i * n_nodes + j] - mean;
            double diff2 = diff * diff;
            double w = weights[j];
            s2 += diff2 * w;
            s3 += (diff2 * diff) * w;
            s4 += (diff2 * diff2) * w;
        }
        m2 += s2;
        m3 += s3;
        m4 += s4;
    }

    const double inv_n = 1.0 / static_cast<double>(n_data);
    m2 *= inv_n;
    m3 *= inv_n;
    m4 *= inv_n;

    double std_dev = std::sqrt(m2);
    double skewness = m3 / (std_dev * std_dev * std_dev);
    double excess_kurtosis = (m4 / (m2 * m2)) - 3.0;

    return {mean, m2, skewness, excess_kurtosis};
}

int unit_test() {
    std::vector<double> data = {1.2, 2.5, 2.7, 3.1, 4.8, 5.2};
    double h = 0.4;

    auto g = [](double x) { return std::exp(0.3 * x); };
    MomentsResult res = g_moments_gaussian_kde(g, data, h, 40);

    std::cout << "Mean:            " << res.mean << "\n"
              << "Variance:        " << res.variance << "\n"
              << "Skewness:        " << res.skewness << "\n"
              << "Excess Kurtosis: " << res.excess_kurtosis << "\n";
    return 0;
}

