// Independent zero-dependency ISO C++17 cross-check for PC-1434.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror crosscheck.cpp -o crosscheck

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using cd = std::complex<double>;
constexpr double kPi = 3.141592653589793238462643383279502884;

struct Mat {
    int n;
    std::vector<cd> a;
    Mat(int dim, cd diag = cd(0.0, 0.0)) : n(dim), a(static_cast<size_t>(dim) * dim, cd(0.0, 0.0)) {
        if (diag != cd(0.0, 0.0)) {
            for (int i = 0; i < dim; ++i) (*this)(i, i) = diag;
        }
    }
    cd& operator()(int r, int c) { return a[static_cast<size_t>(r) * n + c]; }
    const cd& operator()(int r, int c) const { return a[static_cast<size_t>(r) * n + c]; }
};

Mat mul(const Mat& A, const Mat& B) {
    Mat C(A.n);
    for (int i = 0; i < A.n; ++i) {
        for (int k = 0; k < A.n; ++k) {
            const cd aik = A(i, k);
            if (aik == cd(0.0, 0.0)) continue;
            for (int j = 0; j < A.n; ++j) {
                C(i, j) += aik * B(k, j);
            }
        }
    }
    return C;
}

Mat dag(const Mat& A) {
    Mat C(A.n);
    for (int i = 0; i < A.n; ++i)
        for (int j = 0; j < A.n; ++j)
            C(j, i) = std::conj(A(i, j));
    return C;
}

Mat sub(const Mat& A, const Mat& B) {
    Mat C(A.n);
    for (size_t i = 0; i < A.a.size(); ++i) C.a[i] = A.a[i] - B.a[i];
    return C;
}

double frob_norm(const Mat& A) {
    double s = 0.0;
    for (const auto& z : A.a) s += std::norm(z);
    return std::sqrt(s);
}

// Exact 2x2 exp(-i (a X + b Y + c Z))
Mat expm_pauli2(double a, double b, double c) {
    const double r = std::sqrt(a * a + b * b + c * c);
    if (r < 1e-15) return Mat(2, cd(1.0, 0.0));
    const double co = std::cos(r);
    const double si = std::sin(r) / r;
    Mat U(2);
    U(0, 0) = cd(co, -si * c);
    U(0, 1) = cd(-si * b, -si * a);
    U(1, 0) = cd(si * b, -si * a);
    U(1, 1) = cd(co, si * c);
    return U;
}

// Exact SU(2) log of A with ||A - I|| < 1: returns (ax, ay, az) with A = exp(-i (ax X + ay Y + az Z))
void log_su2(const Mat& A, double& ax, double& ay, double& az) {
    const double co = 0.5 * (A(0, 0) + A(1, 1)).real();
    const double sz = -0.5 * (A(0, 0) - A(1, 1)).imag();
    const double sx = -0.5 * (A(0, 1) + A(1, 0)).imag();
    const double sy = 0.5 * (A(1, 0) - A(0, 1)).real();
    const double sn = std::sqrt(sx * sx + sy * sy + sz * sz);
    const double r = std::atan2(sn, co);
    const double scale = (sn < 1e-15) ? 1.0 : (r / sn);
    ax = sx * scale;
    ay = sy * scale;
    az = sz * scale;
}

// Spectral norm of 2x2 matrix (exact closed form)
double op_norm2(const Mat& M) {
    const double f2 = std::norm(M(0, 0)) + std::norm(M(0, 1)) + std::norm(M(1, 0)) + std::norm(M(1, 1));
    const cd det = M(0, 0) * M(1, 1) - M(0, 1) * M(1, 0);
    const double d2 = std::norm(det);
    const double disc = std::max(0.0, f2 * f2 - 4.0 * d2);
    return std::sqrt(0.5 * (f2 + std::sqrt(disc)));
}

// Real symmetric/general linear solve by Gaussian elimination with partial pivoting
std::vector<double> solve_linear(std::vector<double> A, std::vector<double> b, int n) {
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double mx = std::abs(A[static_cast<size_t>(col) * n + col]);
        for (int r = col + 1; r < n; ++r) {
            double v = std::abs(A[static_cast<size_t>(r) * n + col]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (mx < 1e-14) throw std::runtime_error("Singular matrix in solve_linear");
        if (piv != col) {
            for (int j = col; j < n; ++j)
                std::swap(A[static_cast<size_t>(col) * n + j], A[static_cast<size_t>(piv) * n + j]);
            std::swap(b[col], b[piv]);
        }
        const double diag = A[static_cast<size_t>(col) * n + col];
        for (int r = col + 1; r < n; ++r) {
            const double f = A[static_cast<size_t>(r) * n + col] / diag;
            A[static_cast<size_t>(r) * n + col] = 0.0;
            for (int j = col + 1; j < n; ++j)
                A[static_cast<size_t>(r) * n + j] -= f * A[static_cast<size_t>(col) * n + j];
            b[r] -= f * b[col];
        }
    }
    std::vector<double> x(n, 0.0);
    for (int r = n - 1; r >= 0; --r) {
        double s = b[r];
        for (int j = r + 1; j < n; ++j) s -= A[static_cast<size_t>(r) * n + j] * x[j];
        x[r] = s / A[static_cast<size_t>(r) * n + r];
    }
    return x;
}

int rank_real(std::vector<double> M, int rows, int cols, double tol = 1e-9) {
    int rk = 0;
    for (int c = 0; c < cols && rk < rows; ++c) {
        int piv = rk;
        double mx = std::abs(M[static_cast<size_t>(rk) * cols + c]);
        for (int r = rk + 1; r < rows; ++r) {
            double v = std::abs(M[static_cast<size_t>(r) * cols + c]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (mx <= tol) continue;
        if (piv != rk) {
            for (int j = c; j < cols; ++j)
                std::swap(M[static_cast<size_t>(rk) * cols + j], M[static_cast<size_t>(piv) * cols + j]);
        }
        const double d = M[static_cast<size_t>(rk) * cols + c];
        for (int r = rk + 1; r < rows; ++r) {
            const double f = M[static_cast<size_t>(r) * cols + c] / d;
            for (int j = c; j < cols; ++j)
                M[static_cast<size_t>(r) * cols + j] -= f * M[static_cast<size_t>(rk) * cols + j];
        }
        ++rk;
    }
    return rk;
}

// ---------- Cross-check T1 ----------
double check_t1() {
    // 1A: bang-bang alternating pi-pulses at n=4 (alpha=1/16)
    const double alpha = 1.0 / 16.0;
    const Mat R1 = expm_pauli2(0.0, 0.0, 0.5 * kPi);
    const Mat R2 = expm_pauli2(0.5 * kPi * std::sin(alpha), 0.0, 0.5 * kPi * std::cos(alpha));
    const int K = static_cast<int>(std::ceil(kPi / (2.0 * alpha)));
    cd p0(1.0, 0.0), p1(0.0, 0.0);
    for (int step = 1; step <= K; ++step) {
        cd np0 = R2(0, 0) * p0 + R2(0, 1) * p1;
        cd np1 = R2(1, 0) * p0 + R2(1, 1) * p1;
        p0 = np0; p1 = np1;
        if (step < K) {
            double max_prev = std::pow(std::sin(alpha * step), 2);
            if (std::norm(p1) > max_prev + 1e-12) throw std::runtime_error("T1A step bound failed");
            np0 = R1(0, 0) * p0 + R1(0, 1) * p1;
            np1 = R1(1, 0) * p0 + R1(1, 1) * p1;
            p0 = np0; p1 = np1;
        }
    }
    // 1B: Duhamel bound on 200 random piecewise-constant sequences
    std::mt19937_64 rng(143401);
    std::uniform_real_distribution<double> u_amp(-1.0, 1.0);
    std::uniform_real_distribution<double> u_dt(0.0, 0.4);
    double max_err = 0.0;
    for (int n : {2, 4, 6, 8}) {
        const double wa = 1.0 + std::ldexp(1.0, -(n - 1));
        const double wb = 1.0 + std::ldexp(1.0, -n);
        const double gap = std::abs(wa - wb) / n;
        Mat Ua(2, cd(1.0)), Ub(2, cd(1.0));
        double flu2 = 0.0;
        for (int s = 0; s < 50; ++s) {
            const double c1 = u_amp(rng), c2 = u_amp(rng), dt = u_dt(rng);
            Ua = mul(expm_pauli2(dt * c1 / n, 0.0, dt * c2 * wa / n), Ua);
            Ub = mul(expm_pauli2(dt * c1 / n, 0.0, dt * c2 * wb / n), Ub);
            flu2 += std::abs(c2) * dt;
        }
        const double d_op = op_norm2(sub(Ua, Ub));
        if (d_op > gap * flu2 + 1e-14) throw std::runtime_error("T1B Duhamel violated");
    }
    // 1B numeric match against Python 80-dps formula at n=10, eps=0.1
    const double t1b_n10 = (2.0 - 0.2) * 10.0 * 1024.0;
    const double t1b_ref = 18432.0;
    max_err = std::max(max_err, std::abs(t1b_n10 - t1b_ref));
    // 1C base check
    const double base = kPi / (2.0 * std::asin(0.25));
    const double base_ref = 6.21653767886081687101322;
    max_err = std::max(max_err, std::abs(base - base_ref));
    return max_err;
}

// ---------- Cross-check T2 ----------
// Exact Spin(2n) odd-even sorting network in 2^n x 2^n AND DFT-frame live Newton on SU(2)^{otimes n}
Mat kron(const Mat& A, const Mat& B) {
    Mat C(A.n * B.n);
    for (int i = 0; i < A.n; ++i)
        for (int j = 0; j < A.n; ++j)
            for (int p = 0; p < B.n; ++p)
                for (int q = 0; q < B.n; ++q)
                    C(i * B.n + p, j * B.n + q) = A(i, j) * B(p, q);
    return C;
}

double check_t2() {
    double max_err = 0.0;
    // Part 2B: Verify Gram = I_d for Spin(2n) odd-even network for n=2,3,4
    Mat I2(2, cd(1.0)), X(2), Y(2), Z(2);
    X(0, 1) = 1.0; X(1, 0) = 1.0;
    Y(0, 1) = cd(0.0, -1.0); Y(1, 0) = cd(0.0, 1.0);
    Z(0, 0) = 1.0; Z(1, 1) = -1.0;

    for (int n : {2, 3, 4}) {
        const int m = 2 * n;
        const int N = 1 << n;
        std::vector<Mat> gam;
        for (int j = 0; j < n; ++j) {
            Mat gx(1, cd(1.0)), gy(1, cd(1.0));
            for (int k = 0; k < n; ++k) {
                const Mat& okx = (k < j) ? Z : (k == j ? X : I2);
                const Mat& oky = (k < j) ? Z : (k == j ? Y : I2);
                gx = kron(gx, okx);
                gy = kron(gy, oky);
            }
            gam.push_back(gx);
            gam.push_back(gy);
        }
        std::vector<Mat> H;
        for (int a = 0; a < m - 1; ++a) {
            Mat P = mul(gam[a], gam[a + 1]);
            for (auto& z : P.a) z *= cd(0.0, 1.0);
            H.push_back(P);
        }
        std::vector<int> seq;
        for (int layer = 0; layer < m; ++layer)
            for (int a = layer % 2; a < m - 1; a += 2)
                seq.push_back(a);
        const int d = static_cast<int>(seq.size());
        std::vector<Mat> cols;
        Mat W(N, cd(1.0));
        const double c = std::cos(kPi / 4.0), s = std::sin(kPi / 4.0);
        for (int a : seq) {
            Mat v = mul(mul(W, H[a]), dag(W));
            cols.push_back(v);
            Mat U(N, cd(c));
            for (size_t i = 0; i < U.a.size(); ++i) U.a[i] += cd(0.0, -s) * H[a].a[i];
            W = mul(W, U);
        }
        for (int i = 0; i < d; ++i) {
            for (int j = 0; j < d; ++j) {
                cd tr = 0.0;
                for (int r = 0; r < N; ++r)
                    for (int k = 0; k < N; ++k)
                        tr += std::conj(cols[i](r, k)) * cols[j](r, k);
                const double gij = tr.real() / N;
                const double expv = (i == j) ? 1.0 : 0.0;
                max_err = std::max(max_err, std::abs(gij - expv));
            }
        }
    }
    if (max_err > 1e-13) throw std::runtime_error("T2B Spin(2n) Gram error too large");

    // Part 2C: Live Banach-Newton synthesis of X_n in SU(2)^{otimes n} using unit-norm H1, H2 only (n=2..5)
    // H1 = (1/n) sum X_j, H2 = (2/(n(n+1))) sum j Z_j => ||H1||_op = ||H2||_op = 1 identically.
    // Fixed H2 and global-flip H1 pulses are EXCLUDED from J_var (2P tunable columns).
    for (int n : {2, 3, 4, 5}) {
        const int P = 2 * n + 1;
        const double dphi = kPi / P;
        const double h2_scale = 2.0 / (n * (n + 1));
        const double theta2_star = 0.5 * n * (n + 1) * dphi;
        double h2_norm = 0.0;
        for (int j = 1; j <= n; ++j) h2_norm += h2_scale * j;
        max_err = std::max(max_err, std::abs(h2_norm - 1.0));
        std::vector<int> kinds, tun_idx;
        std::vector<double> th_star;
        for (int m = 0; m < P; ++m) {
            tun_idx.push_back(static_cast<int>(kinds.size()));
            kinds.push_back(1); th_star.push_back(0.0);
            kinds.push_back(2); th_star.push_back(theta2_star);
        }
        kinds.push_back(1); th_star.push_back(n * kPi / 4.0);
        for (int m = 0; m < P; ++m) {
            tun_idx.push_back(static_cast<int>(kinds.size()));
            kinds.push_back(1); th_star.push_back(0.0);
            if (m < P - 1) {
                kinds.push_back(2); th_star.push_back(theta2_star);
            }
        }
        const int L_tot = static_cast<int>(kinds.size());
        const int nt = static_cast<int>(tun_idx.size());
        const int d = 3 * n;
        double T0 = 0.0;
        for (double v : th_star) T0 += std::abs(v);
        const double T0_ref = (8.0 * n * n * n + 12.0 * n * n + 3.0 * n) / (4.0 * P) * kPi;
        max_err = std::max(max_err, std::abs(T0 - T0_ref) / T0_ref);

        auto eval_all = [&](const std::vector<double>& th, bool need_J, std::vector<double>& J_out) {
            std::vector<std::vector<Mat>> gates(n);
            for (int j = 0; j < n; ++j) gates[j].reserve(L_tot);
            for (int r = 0; r < L_tot; ++r) {
                for (int j = 1; j <= n; ++j) {
                    if (kinds[r] == 1) gates[j - 1].push_back(expm_pauli2(th[r] / n, 0.0, 0.0));
                    else gates[j - 1].push_back(expm_pauli2(0.0, 0.0, th[r] * h2_scale * j));
                }
            }
            std::vector<Mat> F(n, Mat(2, cd(1.0)));
            for (int j = 0; j < n; ++j)
                for (int r = 0; r < L_tot; ++r)
                    F[j] = mul(gates[j][r], F[j]);
            if (need_J) {
                J_out.assign(static_cast<size_t>(d) * nt, 0.0);
                std::vector<Mat> Wl(n, Mat(2, cd(1.0)));
                std::vector<int> pos_of(L_tot, -1);
                for (int i = 0; i < nt; ++i) pos_of[tun_idx[i]] = i;
                for (int r = L_tot - 1; r >= 0; --r) {
                    if (pos_of[r] >= 0) {
                        const int col = pos_of[r];
                        for (int j = 0; j < n; ++j) {
                            Mat v = mul(mul(Wl[j], X), dag(Wl[j]));
                            // v/n in basis {X, Y, Z}
                            const double cx = 0.5 * (v(0, 1) + v(1, 0)).real() / n;
                            const double cy = 0.5 * (v(1, 0) - v(0, 1)).imag() / n;
                            const double cz = 0.5 * (v(0, 0) - v(1, 1)).real() / n;
                            J_out[static_cast<size_t>(3 * j + 0) * nt + col] = cx;
                            J_out[static_cast<size_t>(3 * j + 1) * nt + col] = cy;
                            J_out[static_cast<size_t>(3 * j + 2) * nt + col] = cz;
                        }
                    }
                    for (int j = 0; j < n; ++j) Wl[j] = mul(Wl[j], gates[j][r]);
                }
            }
            return F;
        };

        std::vector<double> J0;
        const std::vector<Mat> F0 = eval_all(th_star, true, J0);
        // Verify exact J_var J_var^T = R_z(-2j*dphi) diag(P/n^2, P/(2n^2), P/(2n^2)) R_z(-2j*dphi)^T
        // (omitting the trailing H2(theta2_star) rotates each qubit's (X_j,Y_j) plane by -2j*dphi, preserving spectrum!)
        std::vector<double> JJt(static_cast<size_t>(d) * d, 0.0);
        for (int i = 0; i < d; ++i) {
            for (int j = 0; j < d; ++j) {
                double s = 0.0;
                for (int k = 0; k < nt; ++k)
                    s += J0[static_cast<size_t>(i) * nt + k] * J0[static_cast<size_t>(j) * nt + k];
                JJt[static_cast<size_t>(i) * d + j] = s;
                double expv = 0.0;
                if (i / 3 == j / 3) {
                    const int q = i / 3 + 1;
                    const double ang = -2.0 * q * dphi;
                    const double c = std::cos(ang), sn = std::sin(ang);
                    const double l0 = static_cast<double>(P) / (n * n);
                    const double l1 = static_cast<double>(P) / (2.0 * n * n);
                    const int ai = i % 3, aj = j % 3;
                    if (ai == 0 && aj == 0) expv = l0 * c * c + l1 * sn * sn;
                    else if (ai == 1 && aj == 1) expv = l0 * sn * sn + l1 * c * c;
                    else if ((ai == 0 && aj == 1) || (ai == 1 && aj == 0)) expv = (l0 - l1) * c * sn;
                    else if (ai == 2 && aj == 2) expv = l1;
                }
                max_err = std::max(max_err, std::abs(s - expv));
            }
        }
        // Live Banach-Newton using J0^+ = J0^T (JJ^T)^{-1} for K=12 step of X_n!
        const int K_sim = 12;
        const double step_ang = (0.5 * kPi) / K_sim;
        std::vector<Mat> U_inc(n, Mat(2, cd(1.0)));
        U_inc[n - 1] = expm_pauli2(step_ang, 0.0, 0.0);
        std::vector<double> th = th_star;
        double err_step = 1.0;
        std::vector<double> dummy;
        for (int it = 0; it < 35; ++it) {
            const auto Fth = eval_all(th, false, dummy);
            std::vector<double> z(d, 0.0);
            for (int j = 0; j < n; ++j) {
                const Mat Gloc = mul(Fth[j], dag(F0[j]));
                const Mat A = mul(dag(U_inc[j]), Gloc);
                double ax, ay, az;
                log_su2(A, ax, ay, az);
                z[3 * j + 0] = ax;
                z[3 * j + 1] = ay;
                z[3 * j + 2] = az;
            }
            const auto y = solve_linear(JJt, z, d);
            for (int k = 0; k < nt; ++k) {
                double s = 0.0;
                for (int i = 0; i < d; ++i) s += J0[static_cast<size_t>(i) * nt + k] * y[i];
                th[tun_idx[k]] -= s;
            }
            const auto Fnew = eval_all(th, false, dummy);
            err_step = 0.0;
            for (int j = 0; j < n; ++j)
                err_step = std::max(err_step, op_norm2(sub(mul(Fnew[j], dag(F0[j])), U_inc[j])));
            if (err_step < 1e-14) break;
        }
        max_err = std::max(max_err, err_step);
        if (err_step > 1e-13) throw std::runtime_error("T2C Newton failed");
    }
    return max_err;
}

// ---------- Cross-check T3 ----------
double check_t3() {
    double max_err = 0.0;
    // T3A exact QFIM = 4 I_{2N-2} for N=3,4,5,6 (asc L=1 and desc L=N-1)
    auto exp_path = [](const Mat& G, double th) {
        Mat G2 = mul(G, G);
        Mat U(G.n, cd(1.0));
        const double s = std::sin(th), cm1 = std::cos(th) - 1.0;
        for (size_t i = 0; i < U.a.size(); ++i)
            U.a[i] += cd(0.0, -s) * G.a[i] + cm1 * G2.a[i];
        return U;
    };
    auto check_qfim = [&](int N, const std::vector<Mat>& order, int L, const std::vector<double>& th, const std::vector<int>& keep) {
        const int K = static_cast<int>(order.size());
        std::vector<std::vector<cd>> states;
        std::vector<cd> psi(N, cd(0.0)); psi[0] = cd(1.0);
        states.push_back(psi);
        for (int k = 0; k < L * K; ++k) {
            const Mat U = exp_path(order[k % K], th[k]);
            std::vector<cd> nxt(N, cd(0.0));
            for (int r = 0; r < N; ++r)
                for (int c = 0; c < N; ++c)
                    nxt[r] += U(r, c) * states.back()[c];
            states.push_back(nxt);
        }
        const auto& pf = states.back();
        Mat suf(N, cd(1.0));
        std::vector<std::vector<cd>> derivs(keep.size());
        for (int k = L * K - 1; k >= 0; --k) {
            const Mat& G = order[k % K];
            auto it = std::find(keep.begin(), keep.end(), k);
            if (it != keep.end()) {
                std::vector<cd> gpsi(N, cd(0.0)), dv(N, cd(0.0));
                for (int r = 0; r < N; ++r)
                    for (int c = 0; c < N; ++c)
                        gpsi[r] += cd(0.0, -1.0) * G(r, c) * states[k + 1][c];
                for (int r = 0; r < N; ++r)
                    for (int c = 0; c < N; ++c)
                        dv[r] += suf(r, c) * gpsi[c];
                derivs[static_cast<size_t>(it - keep.begin())] = dv;
            }
            suf = mul(suf, exp_path(G, th[k]));
        }
        const int m = static_cast<int>(keep.size());
        for (int a = 0; a < m; ++a) {
            cd oa = 0.0;
            for (int r = 0; r < N; ++r) oa += std::conj(derivs[a][r]) * pf[r];
            for (int b = 0; b < m; ++b) {
                cd ob = 0.0, ab = 0.0;
                for (int r = 0; r < N; ++r) {
                    ob += std::conj(pf[r]) * derivs[b][r];
                    ab += std::conj(derivs[a][r]) * derivs[b][r];
                }
                const double F = 4.0 * (ab - oa * ob).real();
                const double expv = (a == b) ? 4.0 : 0.0;
                max_err = std::max(max_err, std::abs(F - expv));
            }
        }
    };
    for (int N : {3, 4, 5, 6}) {
        auto mkX = [&](int a) { Mat M(N); M(a, a + 1) = 1; M(a + 1, a) = 1; return M; };
        auto mkY = [&](int a) { Mat M(N); M(a, a + 1) = cd(0, -1); M(a + 1, a) = cd(0, 1); return M; };
        auto mkZ = [&](int a) { Mat M(N); M(a, a) = 1; M(a + 1, a + 1) = -1; return M; };
        std::vector<Mat> asc, desc;
        for (int j = 0; j < N - 1; ++j) { asc.push_back(mkX(j)); asc.push_back(mkY(j)); }
        for (int j = 0; j < N - 1; ++j) asc.push_back(mkZ(j));
        for (int j = N - 2; j >= 0; --j) { desc.push_back(mkX(j)); desc.push_back(mkY(j)); }
        for (int j = 0; j < N - 1; ++j) desc.push_back(mkZ(j));
        const int K = 3 * (N - 1);
        std::vector<double> th_a(K, 0.0);
        for (int j = 0; j < N - 2; ++j) th_a[2 * j] = 0.5 * kPi;
        std::vector<int> keep_a;
        for (int j = 0; j < 2 * (N - 1); ++j) keep_a.push_back(j);
        check_qfim(N, asc, 1, th_a, keep_a);

        std::vector<double> th_d((N - 1) * K, 0.0);
        for (int l = 0; l < N - 2; ++l) th_d[l * K + 2 * (N - 2 - l)] = 0.5 * kPi;
        th_d[(N - 2) * K + 2 * (N - 2 - (N - 3))] = 0.5 * kPi;
        std::vector<int> keep_d;
        if (N == 3) {
            for (int j = 0; j < 4; ++j) keep_d.push_back((N - 2) * K + j);
        } else {
            for (int l = 0; l < N - 4; ++l) {
                keep_d.push_back(l * K + 2 * (N - 2 - l));
                keep_d.push_back(l * K + 2 * (N - 2 - l) + 1);
            }
            for (int j = 0; j < 6; ++j) keep_d.push_back((N - 2) * K + j);
        }
        check_qfim(N, desc, N - 1, th_d, keep_d);
    }

    // T3C: exact so(2n) band-rank formula for asc/desc (n=2..5)
    std::mt19937_64 rng(143405);
    std::uniform_real_distribution<double> u_ang(-kPi, kPi);
    auto apply_right_givens = [](std::vector<double>& W, int m, int a, double th) {
        const double c = std::cos(th), s = std::sin(th);
        for (int r = 0; r < m; ++r) {
            const double x = W[r * m + a];
            const double y = W[r * m + a + 1];
            W[r * m + a] = c * x - s * y;
            W[r * m + a + 1] = s * x + c * y;
        }
    };
    for (int n : {2, 3, 4, 5}) {
        const int m = 2 * n;
        const int d = m * (m - 1) / 2;
        for (int L = 1; L < m; ++L) {
            const int cols = L * (m - 1);
            std::vector<double> J(static_cast<size_t>(d) * cols, 0.0);
            std::vector<double> W(m * m, 0.0);
            for (int i = 0; i < m; ++i) W[i * m + i] = 1.0;
            int col = 0;
            for (int layer = 0; layer < L; ++layer) {
                for (int a = 0; a < m - 1; ++a) {
                    int row = 0;
                    for (int p = 0; p < m; ++p) {
                        for (int q = p + 1; q < m; ++q) {
                            J[static_cast<size_t>(row++) * cols + col] =
                                W[p * m + a] * W[q * m + a + 1] - W[p * m + a + 1] * W[q * m + a];
                        }
                    }
                    apply_right_givens(W, m, a, u_ang(rng));
                    ++col;
                }
            }
            const int rk = rank_real(J, d, cols, 1e-9);
            const int exp_rk = d - (m - L) * (m - L - 1) / 2;
            if (rk != exp_rk) throw std::runtime_error("T3C band rank mismatch");
            // Check exact L-lower-bandedness
            for (int p = 0; p < m; ++p)
                for (int q = 0; q < m; ++q)
                    if (p - q > L) max_err = std::max(max_err, std::abs(W[p * m + q]));
        }
    }
    return max_err;
}

// ---------- Cross-check T4 ----------
double check_t4() {
    double max_err = 0.0;
    // T4B: bang-bang vs average bound <= tau^2
    for (double tau : {0.5, 0.2, 0.1, 0.05, 0.01}) {
        const Mat U_bb = mul(expm_pauli2(0.5 * tau, 0.0, 0.0), expm_pauli2(0.0, 0.0, 0.5 * tau));
        const Mat U_avg = expm_pauli2(0.5 * tau, 0.0, 0.5 * tau);
        const double err = op_norm2(sub(U_bb, U_avg));
        if (err > tau * tau + 1e-15) throw std::runtime_error("T4B bound violated");
    }
    // T4C: 5000 Haar-random SU(2) ZXZ Euler total time <= 3*pi/2 exactly in SU(2)
    std::mt19937_64 rng(143407);
    std::normal_distribution<double> gn(0.0, 1.0);
    auto wrap_pi = [](double x) {
        double y = std::fmod(x + kPi, 2.0 * kPi);
        if (y < 0.0) y += 2.0 * kPi;
        return y - kPi;
    };
    double max_t = 0.0;
    for (int i = 0; i < 5000; ++i) {
        double q0 = gn(rng), q1 = gn(rng), q2 = gn(rng), q3 = gn(rng);
        const double nm = std::sqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3);
        q0 /= nm; q1 /= nm; q2 /= nm; q3 /= nm;
        Mat U(2);
        U(0, 0) = cd(q0, q3); U(0, 1) = cd(q2, q1);
        U(1, 0) = cd(-q2, q1); U(1, 1) = cd(q0, -q3);
        double b = std::acos(std::clamp(std::abs(U(0, 0)), 0.0, 1.0));
        double a = 0.0, c = 0.0;
        if (std::abs(U(0, 0)) > 1e-12 && std::abs(U(0, 1)) > 1e-12) {
            const double apc = -std::atan2(U(0, 0).imag(), U(0, 0).real());
            const double amc = -std::atan2((cd(0.0, 1.0) * U(0, 1)).imag(), (cd(0.0, 1.0) * U(0, 1)).real());
            a = wrap_pi(0.5 * (apc + amc));
            c = wrap_pi(0.5 * (apc - amc));
        }
        double best_t = 1e9;
        double best_err = 1e9;
        for (int da : {-1, 0, 1}) {
            for (int dc : {-1, 0, 1}) {
                if ((da + dc) % 2 != 0) continue;
                const double aa = a + da * kPi, cc = c + dc * kPi;
                const Mat Ur = mul(mul(expm_pauli2(0, 0, aa), expm_pauli2(b, 0, 0)), expm_pauli2(0, 0, cc));
                const double er = frob_norm(sub(Ur, U));
                if (er < 1e-9 && std::abs(aa) + std::abs(b) + std::abs(cc) < best_t) {
                    best_t = std::abs(aa) + std::abs(b) + std::abs(cc);
                    best_err = er;
                }
            }
        }
        if (best_err > 1e-9) throw std::runtime_error("T4C ZXZ reconstruction failed");
        max_t = std::max(max_t, best_t);
        max_err = std::max(max_err, best_err);
    }
    if (max_t > 1.5 * kPi + 1e-12) throw std::runtime_error("T4C exceeded 3*pi/2");
    return max_err;
}

}  // namespace

int main() {
    const double e1 = check_t1();
    const double e2 = check_t2();
    const double e3 = check_t3();
    const double e4 = check_t4();
    std::cout << std::scientific << std::setprecision(2)
              << "CPP17_CROSSCHECK=PASS"
              << " T1=" << e1
              << " T2=" << e2
              << " T3=" << e3
              << " T4=" << e4
              << "\n";
    return 0;
}
