#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <type_traits>
#include <vector>

template <typename T>
constexpr T cos_estrin_scheme(T x) noexcept {
    static_assert(std::is_floating_point_v<T>, "T must be a floating-point type");

    // Handle NaN and Infinity cleanly
    if (!std::isfinite(x)) {
        return std::numeric_limits<T>::quiet_NaN();
    }

    // Cosine is an even function: cos(-x) == cos(x)
    x = std::abs(x);

    constexpr T INV_PI_2 = static_cast<T>(0.636619772367581343075535053490057448);
    constexpr T PI_2_HI  = static_cast<T>(1.570796326794896557998981734272092581);
    constexpr T PI_2_LO  = static_cast<T>(6.123233995736766035868820147291983023e-17);

    const T kf = std::rint(x * INV_PI_2);
    const auto k = static_cast<std::int64_t>(kf);

    T r = std::fma(-kf, PI_2_HI, x);
    r = std::fma(-kf, PI_2_LO, r);

    const T r2 = r * r;
    const T r4 = r2 * r2;
    const T r8 = r4 * r4;

    const bool use_sin = (k & 1) != 0;
    const bool negate  = ((k + 1) & 2) != 0;

    T poly{};

    if (!use_sin) {
        constexpr T c0 = static_cast<T>( 1.0);
        constexpr T c1 = static_cast<T>(-0.5);
        constexpr T c2 = static_cast<T>( 4.16666666666666666667e-02);  //  1 / 2! * ... -> 1/24
        constexpr T c3 = static_cast<T>(-1.38888888888888888889e-03);  // -1 / 720
        constexpr T c4 = static_cast<T>( 2.48015873015873015873e-05);  //  1 / 40320
        constexpr T c5 = static_cast<T>(-2.75573192239858906526e-07);  // -1 / 3628800
        constexpr T c6 = static_cast<T>( 2.08767569878680989792e-09);  //  1 / 479001600
        constexpr T c7 = static_cast<T>(-1.14707455977297247139e-11);  // -1 / 87178291200

        // Estrin's scheme parallel tree evaluation
        const T p01 = std::fma(c1, r2, c0);
        const T p23 = std::fma(c3, r2, c2);
        const T p45 = std::fma(c5, r2, c4);
        const T p67 = std::fma(c7, r2, c6);

        const T p03 = std::fma(p23, r4, p01);
        const T p47 = std::fma(p67, r4, p45);

        poly = std::fma(p47, r8, p03);
    } else {
        constexpr T s0 = static_cast<T>( 1.0);
        constexpr T s1 = static_cast<T>(-1.66666666666666666667e-01);  // -1 / 6
        constexpr T s2 = static_cast<T>( 8.33333333333333333333e-03);  //  1 / 120
        constexpr T s3 = static_cast<T>(-1.98412698412698412698e-04);  // -1 / 5040
        constexpr T s4 = static_cast<T>( 2.75573192239858906526e-06);  //  1 / 362880
        constexpr T s5 = static_cast<T>(-2.50521083854417187751e-08);  // -1 / 39916800
        constexpr T s6 = static_cast<T>( 1.60590438368216145994e-10);  //  1 / 6227020800
        constexpr T s7 = static_cast<T>(-7.64716373181981647590e-13);  // -1 / 1307674368000

        // Estrin's scheme parallel tree evaluation
        const T q01 = std::fma(s1, r2, s0);
        const T q23 = std::fma(s3, r2, s2);
        const T q45 = std::fma(s5, r2, s4);
        const T q67 = std::fma(s7, r2, s6);

        const T q03 = std::fma(q23, r4, q01);
        const T q47 = std::fma(q67, r4, q45);

        poly = r * std::fma(q47, r8, q03);
    }

    return negate ? -poly : poly;
}

template <typename T>
void run_tests(const std::string& type_name) {
    constexpr T PI = static_cast<T>(3.141592653589793238462643383279502884L);
    constexpr T PI_2 = PI / static_cast<T>(2.0);
    constexpr T PI_4 = PI / static_cast<T>(4.0);

    const std::vector<std::pair<std::string, T>> test_cases = {
        {"0.0",                     static_cast<T>(0.0)},
        {"-0.0",                    static_cast<T>(-0.0)},
        {"Subnormal (1e-38)",       static_cast<T>(1e-38)},
        {"Pi / 6",                  PI / static_cast<T>(6.0)},
        {"Pi / 4 (Boundary)",       PI_4},
        {"Pi / 2 - 1e-7",           PI_2 - static_cast<T>(1e-7)},
        {"Pi / 2 - eps",            std::nextafter(PI_2, static_cast<T>(0.0))},
        {"Pi / 2 (Exact double)",   PI_2},
        {"Pi / 2 + eps",            std::nextafter(PI_2, static_cast<T>(2.0))},
        {"Pi / 2 + 1e-7",           PI_2 + static_cast<T>(1e-7)},
        {"3 * Pi / 4",              static_cast<T>(3.0) * PI_4},
        {"Pi",                      PI},
        {"3 * Pi / 2",              static_cast<T>(3.0) * PI_2},
        {"2 * Pi",                  static_cast<T>(2.0) * PI},
        {"-Pi / 2",                 -PI_2},
        {"100 * Pi + Pi / 2",       static_cast<T>(100.0) * PI + PI_2}
    };

    std::cout << "=== Precision Test: " << type_name << " ===\n";
    std::cout << std::left << std::setw(24) << "Argument"
              << std::right << std::setw(24) << "estrin_cos(x)"
              << std::setw(24) << "std::cos(x)"
              << std::setw(16) << "Abs Error" << "\n";
    std::cout << std::string(88, '-') << "\n";

    std::cout << std::scientific << std::setprecision(15);
    for (const auto& [label, val] : test_cases) {
        const T approx = cos_estrin_scheme(val);
        const T exact  = std::cos(val);
        const T err    = std::abs(approx - exact);

        std::cout << std::left << std::setw(24) << label
                  << std::right << std::setw(24) << approx
                  << std::setw(24) << exact
                  << std::setw(16) << err << "\n";
    }
    std::cout << "\n";
}

int main() {
    run_tests<float>("float (32-bit)");
    run_tests<double>("double (64-bit)");
    return 0;
}
