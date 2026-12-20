// Numerical audit of the bounded, two-state encounter process.
// Read rows N, nu and solve at the critical point with raw amplitude 0.4,
// environmental persistence time 1. One unit of time is N encounters.
// Only positive-weight operations on expected times and return probabilities.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <cstdint>

template<class R> struct Pair {
    R g, b;
    R sum() const { return g + b; }
    R dot(Pair v) const { return g * v.g + b * v.b; }
    Pair normalized() const {
        R s = sum();
        return {g / s, b / s};
    }
};

template<class R> struct Matrix {
    Pair<R> g,b;
    Pair<R> act(Pair<R> y) const { return {g.dot(y), b.dot(y)}; }
    Pair<R> transpose_act(Pair<R> y) const {
        return {g.g*y.g + b.g*y.b, g.b*y.g + b.b*y.b};
    }
};

template<class R>
void solve(std::uint64_t size, R loss) {
    using V = Pair<R>;
    using M = Matrix<R>;
    if (size<2 || size>(1ull<<36) || !(loss>0 && loss<R(0.75)))
        throw std::invalid_argument("require 2 <= N <= 2^36 and 0 < nu < 0.75");
    const R N = R(size), q = 1 / N, stay = 1 - q;
    const R pB = 1 / (2-loss);
    const R pG = pB + R(1)/5;
    const R norm = 1 / (N*(N-1));
    M back{{1,0},{0,1}};          // sign on first return from the next higher count
    V time{0,0};                  // time of that return conditional on starting sign
    V full{R(.5),R(.5)}, half{R(.5),R(.5)};
    R t_full = 0, t_half = 0;
    R error = 0, scale = 0, unit = q;
    const R large = R(1e100L);
    const R log_large = std::log(large);
    for (auto i = size; i > 0; --i) {
        R n = R(i);
        R mixed = 2*n*(N-n)*norm;
        R same = n*(n-1)*norm;
        R up_g = (1-loss)*pG*mixed, up_b = (1-loss)*pB*mixed;
        R dn_g = (1-pG)*mixed + loss*same;
        R dn_b = (1-pB)*mixed + loss*same;
        M up{{stay*up_g, q*up_b},{q*up_g, stay*up_b}};
        M dn{{stay*dn_g, q*dn_b},{q*dn_g, stay*dn_b}};
        // Returning from above changes the sign with these probabilities.
        // Add immediate horizontal sign flips (switch before encounter).
        R gb = q*(1-up_b-dn_b) + up.g.g*back.g.b + up.g.b*back.b.b;
        R bg = q*(1-up_g-dn_g) + up.b.g*back.g.g + up.b.b*back.b.g;
        R dg = dn.g.sum(), db = dn.b.sum();
        R det = dg*db + dg*bg + db*gb;
        R inv = 1/det;
        M fundamental{{(db+bg)*inv,gb*inv},{bg*inv,(dg+gb)*inv}};
        V rhs = up.act(time);
        time = fundamental.act({rhs.g + unit, rhs.b + unit});
        V g = dn.transpose_act(fundamental.g);
        V b = dn.transpose_act(fundamental.b);
        error = std::max({error,std::abs(g.sum()-1),std::abs(b.sum()-1)});
        back = {g.normalized(),b.normalized()};
        t_full += full.dot(time);
        full = back.transpose_act(full).normalized();
        if (i<=size/2) {
            t_half += half.dot(time);
            half = back.transpose_act(half).normalized();
        }
        if (t_full>large || time.sum()>large) {
            t_full /= large;
            t_half /= large;
            time.g /= large;
            time.b /= large;
            // At most N new direct one-step sources per descent chain.
            // Tiny sources can round to zero under this common rescaling.
            // Check against extended exponent range on the same inputs.
            unit /= large;
            scale += log_large;
        }
    }
    if (!(std::isfinite(t_full) && std::isfinite(t_half) && t_half>0 && t_full>0
          && error < R(5e-13L))) throw std::runtime_error("descent computation failed");
    std::cout << size << ' ' << loss << ' ' << std::log(t_full)+scale << ' '
              << std::log(t_half)+scale << ' ' << error << ' ' << scale << '\n' << std::flush;
}

int main(int argc, char** argv) {
    try {
        bool extended = argc==2 && std::string(argv[1])=="--extended";
        if (argc>1 && !extended) throw std::invalid_argument("only --extended is accepted");
        std::uint64_t n;
        long double loss;
        std::cout << std::setprecision(19);
        while (std::cin>>n) {
            if (!(std::cin>>loss)) throw std::invalid_argument("missing loss probability");
            if (extended) solve<long double>(n,loss);
            else solve<double>(n,static_cast<double>(loss));
        }
        if (!std::cin.eof()) throw std::invalid_argument("invalid input");
    } catch (std::exception const& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
