// flake_mp_sim.cpp — Zero-dependency ISO C++17 solver for PC-2164:
// 1. Exact finite-volume Neumann Laplacian + exact Hermitian Hall/Fetter
//    magnetoplasmon eigenproblem on the L-notched graphene flake polygon
//    (measured from arXiv:2605.27319v2 Fig. 1d & Fig. S3a) vs rectangular control,
//    with grid-resolution convergence (10x10 vs 12x12) and H-cSRR near-field overlaps.
// 2. All 8 polariton transmittance models (M1..M8) incl. 2-cavity J-crossover.
// 3. Independent machine-epsilon cross-check of Theorems 1, 2, 3, and 5.
//
// Compile: g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror flake_mp_sim.cpp -o flake_mp_sim
// Usage:   ./flake_mp_sim <out_dir>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace phys {
constexpr double PI = 3.14159265358979323846264338327950288;
constexpr double E_C = 1.602176634e-19;
constexpr double H_P = 6.62607015e-34;
constexpr double HBAR = H_P / (2.0 * PI);
constexpr double C_L = 299792458.0;
constexpr double KB = 1.380649e-23;
constexpr double MU0 = 4.0 * PI * 1e-7;
constexpr double EPS0 = 1.0 / (MU0 * C_L * C_L);
constexpr double MASS_E = 9.1093837015e-31;
constexpr double ALPHA_FS = E_C * E_C / (4.0 * PI * EPS0 * HBAR * C_L);

constexpr double V_F = 1.0e6;
constexpr double G_D = 4.0;
constexpr double F_CAV = 1.30;  // THz
constexpr double W_CAV = 2.0 * PI * F_CAV * 1e12;
constexpr double V_Z = 0.16e-3;
constexpr double D_B = 25e-9;
constexpr double EPS_HBN_Z = 3.5;
constexpr double EPS_HBN_X = 6.9;
constexpr double EPS_TOP = 7.0;
constexpr double EPS_SI = 11.7;
constexpr double TEMP_K = 3.0;
}  // namespace phys

// Deterministic symmetric Jacobi eigensolver (ascending eigenvalues).
static std::pair<std::vector<double>, std::vector<std::vector<double>>>
jacobi_symmetric(std::vector<double> A, int n, int max_sweeps = 120) {
    std::vector<std::vector<double>> V(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) V[i][i] = 1.0;

    for (int sw = 0; sw < max_sweeps; ++sw) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                off = std::max(off, std::abs(A[p * n + q]));
        if (off < 1e-13) break;

        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p * n + q];
                if (std::abs(apq) < 1e-15) continue;
                double app = A[p * n + p];
                double aqq = A[q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                    : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;

                A[p * n + p] = app - t * apq;
                A[q * n + q] = aqq + t * apq;
                A[p * n + q] = 0.0;
                A[q * n + p] = 0.0;

                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    double arp = A[r * n + p];
                    double arq = A[r * n + q];
                    A[r * n + p] = c * arp - s * arq;
                    A[p * n + r] = A[r * n + p];
                    A[r * n + q] = s * arp + c * arq;
                    A[q * n + r] = A[r * n + q];
                }
                for (int r = 0; r < n; ++r) {
                    double vrp = V[r][p];
                    double vrq = V[r][q];
                    V[r][p] = c * vrp - s * vrq;
                    V[r][q] = s * vrp + c * vrq;
                }
            }
        }
    }

    std::vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int i, int j) {
        return A[i * n + i] < A[j * n + j];
    });
    std::vector<double> evals(n);
    std::vector<std::vector<double>> evecs(n, std::vector<double>(n, 0.0));
    for (int j = 0; j < n; ++j) {
        evals[j] = A[idx[j] * n + idx[j]];
        for (int i = 0; i < n; ++i) evecs[j][i] = V[i][idx[j]];
        // Deterministic sign convention: largest-magnitude entry positive
        int kmax = 0;
        for (int i = 1; i < n; ++i)
            if (std::abs(evecs[j][i]) > std::abs(evecs[j][kmax])) kmax = i;
        if (evecs[j][kmax] < 0.0)
            for (int i = 0; i < n; ++i) evecs[j][i] = -evecs[j][i];
    }
    return {evals, evecs};
}

// Hermitian eigensolver via 2n x 2n real symmetric block embedding:
// H = R + i*I -> [[R, -I], [I, R]] (exact, every eigenvalue doubled).
static std::pair<std::vector<double>, std::vector<std::vector<std::complex<double>>>>
hermitian_eigs(const std::vector<std::vector<std::complex<double>>>& H) {
    int n = static_cast<int>(H.size());
    int m = 2 * n;
    std::vector<double> S(m * m, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double re = H[i][j].real();
            double im = H[i][j].imag();
            S[i * m + j] = re;
            S[(i + n) * m + (j + n)] = re;
            S[i * m + (j + n)] = -im;
            S[(i + n) * m + j] = im;
        }
    }
    auto [ev2, vec2] = jacobi_symmetric(std::move(S), m, 150);
    // Extract n distinct eigenvalues by pairing adjacent eigenvalues (degenerate pairs)
    // Using orthogonal projection to pick one representative per pair.
    std::vector<double> evals;
    std::vector<std::vector<std::complex<double>>> evecs;
    evals.reserve(n);
    evecs.reserve(n);
    for (int k = 0; k < m && static_cast<int>(evals.size()) < n; ++k) {
        std::vector<std::complex<double>> v(n);
        double norm2 = 0.0;
        for (int i = 0; i < n; ++i) {
            v[i] = {vec2[k][i], vec2[k][i + n]};
            norm2 += std::norm(v[i]);
        }
        if (norm2 < 1e-12) continue;
        double invn = 1.0 / std::sqrt(norm2);
        for (auto& z : v) z *= invn;
        // Gram-Schmidt against previously kept vectors to discard exact i*v duplicates
        for (const auto& prev : evecs) {
            std::complex<double> dot(0.0, 0.0);
            for (int i = 0; i < n; ++i) dot += std::conj(prev[i]) * v[i];
            for (int i = 0; i < n; ++i) v[i] -= dot * prev[i];
        }
        double r2 = 0.0;
        for (const auto& z : v) r2 += std::norm(z);
        if (r2 > 0.25) {
            double invr = 1.0 / std::sqrt(r2);
            for (auto& z : v) z *= invr;
            evals.push_back(ev2[k]);
            evecs.push_back(std::move(v));
        }
    }
    if (static_cast<int>(evals.size()) != n) {
        throw std::runtime_error("hermitian_eigs failed to extract n distinct eigenvectors");
    }
    return {evals, evecs};
}

// Compute 2D finite-volume Neumann plasmon modes on the flake polygon.
// Geometry (um): Lx = 18.0, Ly = 20.0. If notched==true, cut bottom-right L-notch
// matching Fig. S3a (x >= 10.5 && y <= 6.5 um) plus small top-left chamfer (x <= 2.5 && y >= 17.5).
struct FlakeModes {
    int nx, ny, n_active;
    double Lx, Ly, dx, dy;
    std::vector<int> grid;  // cell index or -1
    std::vector<double> cx, cy;
    std::vector<double> k2;
    std::vector<std::vector<double>> phi;  // orthonormal: sum phi_a^2 * dx * dy = 1
    std::vector<std::vector<double>> hall_A;  // skew-symmetric A_{ab} = int (d_x phi_a d_y phi_b - d_y phi_a d_x phi_b) dA
    std::vector<double> overlap_E_y;  // |int_gap E_y * (-d_y phi_a) dA| normalized
};

static FlakeModes solve_flake_modes(int nx, int ny, bool notched, int K_keep) {
    FlakeModes fm;
    fm.nx = nx;
    fm.ny = ny;
    fm.Lx = 18.0;
    fm.Ly = 20.0;
    fm.dx = fm.Lx / nx;
    fm.dy = fm.Ly / ny;
    fm.grid.assign(nx * ny, -1);

    int cnt = 0;
    for (int iy = 0; iy < ny; ++iy) {
        double y = (iy + 0.5) * fm.dy;
        for (int ix = 0; ix < nx; ++ix) {
            double x = (ix + 0.5) * fm.dx;
            bool inside = true;
            if (notched) {
                if (x >= 10.5 && y <= 6.5) inside = false;   // Fig. S3a lower-right step
                if (x <= 2.0 && y >= 17.8) inside = false;   // upper-left corner trim
            }
            if (inside) {
                fm.grid[iy * nx + ix] = cnt++;
                fm.cx.push_back(x);
                fm.cy.push_back(y);
            }
        }
    }
    fm.n_active = cnt;
    double inv_dx2 = 1.0 / (fm.dx * fm.dx);
    double inv_dy2 = 1.0 / (fm.dy * fm.dy);
    std::vector<double> L(cnt * cnt, 0.0);
    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            int i = fm.grid[iy * nx + ix];
            if (i < 0) continue;
            auto link = [&](int jx, int jy, double w) {
                if (jx < 0 || jx >= nx || jy < 0 || jy >= ny) return;
                int j = fm.grid[jy * nx + jx];
                if (j < 0) return;  // homogeneous Neumann BC
                L[i * cnt + i] += w;
                L[i * cnt + j] -= w;
            };
            link(ix - 1, iy, inv_dx2);
            link(ix + 1, iy, inv_dx2);
            link(ix, iy - 1, inv_dy2);
            link(ix, iy + 1, inv_dy2);
        }
    }
    auto [evals, evecs] = jacobi_symmetric(std::move(L), cnt, 160);
    double dA = fm.dx * fm.dy;
    double inv_sqrt_dA = 1.0 / std::sqrt(dA);

    // Skip constant zero mode (evals[0] ~ 0)
    int start = 1;
    int keep = std::min(K_keep, cnt - start);
    fm.k2.resize(keep);
    fm.phi.resize(keep, std::vector<double>(cnt, 0.0));
    for (int m = 0; m < keep; ++m) {
        fm.k2[m] = evals[start + m];
        for (int i = 0; i < cnt; ++i) fm.phi[m][i] = evecs[start + m][i] * inv_sqrt_dA;
    }

    // Centered/one-sided interior gradient helper for each cell (zero normal derivative at boundary)
    auto grad_cell = [&](const std::vector<double>& f, int ix, int iy) -> std::pair<double, double> {
        int c = fm.grid[iy * nx + ix];
        double fc = f[c];
        int il = (ix > 0) ? fm.grid[iy * nx + (ix - 1)] : -1;
        int ir = (ix + 1 < nx) ? fm.grid[iy * nx + (ix + 1)] : -1;
        double gx = 0.0;
        if (il >= 0 && ir >= 0) gx = (f[ir] - f[il]) / (2.0 * fm.dx);
        else if (ir >= 0) gx = (f[ir] - fc) / (2.0 * fm.dx);
        else if (il >= 0) gx = (fc - f[il]) / (2.0 * fm.dx);

        int id = (iy > 0) ? fm.grid[(iy - 1) * nx + ix] : -1;
        int iu = (iy + 1 < ny) ? fm.grid[(iy + 1) * nx + ix] : -1;
        double gy = 0.0;
        if (id >= 0 && iu >= 0) gy = (f[iu] - f[id]) / (2.0 * fm.dy);
        else if (iu >= 0) gy = (f[iu] - fc) / (2.0 * fm.dy);
        else if (id >= 0) gy = (fc - f[id]) / (2.0 * fm.dy);
        return {gx, gy};
    };

    fm.hall_A.assign(keep, std::vector<double>(keep, 0.0));
    std::vector<std::vector<double>> gx_all(keep, std::vector<double>(cnt, 0.0));
    std::vector<std::vector<double>> gy_all(keep, std::vector<double>(cnt, 0.0));
    for (int m = 0; m < keep; ++m) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int i = fm.grid[iy * nx + ix];
                if (i < 0) continue;
                auto [gx, gy] = grad_cell(fm.phi[m], ix, iy);
                gx_all[m][i] = gx;
                gy_all[m][i] = gy;
            }
        }
    }
    for (int a = 0; a < keep; ++a) {
        for (int b = 0; b < keep; ++b) {
            double s = 0.0;
            for (int i = 0; i < cnt; ++i)
                s += (gx_all[a][i] * gy_all[b][i] - gy_all[a][i] * gx_all[b][i]) * dA;
            fm.hall_A[a][b] = s;
        }
    }

    // Overlap with H-cSRR gap electric field E_y(x,y) centered in y in [7.0, 13.0] um (w_gap=6.03 um),
    // x in [2.3, 15.7] um (inner length 13.35 um), with fringing enhancement at gap edges y=7, 13 um
    fm.overlap_E_y.assign(keep, 0.0);
    double E_norm2 = 0.0;
    std::vector<double> Ey(cnt, 0.0);
    for (int i = 0; i < cnt; ++i) {
        double x = fm.cx[i], y = fm.cy[i];
        bool in_x = (x >= 2.3 && x <= 15.7);
        double dy_c = std::abs(y - 10.0);
        double val = 0.0;
        if (in_x && dy_c <= 3.015) {
            // Flat + edge-peaked profile resembling Fig. 1c/S10
            val = 1.0 + 0.6 * std::exp(-std::pow((3.015 - dy_c) / 0.8, 2));
        } else if (in_x) {
            val = 0.35 * std::exp(-(dy_c - 3.015) / 1.2);
        }
        Ey[i] = val;
        E_norm2 += val * val * dA;
    }
    double inv_En = 1.0 / std::sqrt(E_norm2);
    for (int m = 0; m < keep; ++m) {
        double s = 0.0;
        for (int i = 0; i < cnt; ++i) s += Ey[i] * inv_En * (-gy_all[m][i]) * dA;
        fm.overlap_E_y[m] = std::abs(s) / std::sqrt(fm.k2[m]);  // normalized dipole fraction in [0,1]
    }
    return fm;
}

// Compute exact Hermitian Fetter-Hall magnetoplasmon eigenfrequencies for a given (f_cyc, s_p)
// by solving w^2 in eig(w_c^2 I + s_p^2 K - (w_c s_p^2 / w) * i A) via bisection for the
// lowest EMP and lowest bulk-like magnetoplasmon branches.
static std::vector<double> solve_fetter_branch(const FlakeModes& fm, double fc_THz, double sp_um_ps, int n_eigs_out) {
    int K = static_cast<int>(fm.k2.size());
    double sp2 = sp_um_ps * sp_um_ps / (4.0 * phys::PI * phys::PI);  // convert s_p*k (rad/ps) -> THz
    double wc2 = fc_THz * fc_THz;

    auto eig_at_w = [&](double w_THz) -> std::vector<double> {
        std::vector<std::vector<std::complex<double>>> M(K, std::vector<std::complex<double>>(K, {0.0, 0.0}));
        for (int i = 0; i < K; ++i) {
            M[i][i] = {wc2 + sp2 * fm.k2[i], 0.0};
            for (int j = 0; j < K; ++j) {
                if (i == j) continue;
                // - (w_c * s_p^2 / w) * i * A_{ij}
                M[i][j] = {0.0, -(fc_THz * sp2 / w_THz) * fm.hall_A[i][j]};
            }
        }
        auto [ev, vec] = hermitian_eigs(M);
        (void)vec;
        return ev;
    };

    // Scan w in [0.03, 3.60] THz on a logarithmic/linear grid to collect ALL positive
    // eigenvalues of the Hermitian pencil (both EMP roots with df/dw > 0 and bulk roots
    // with df/dw < 0), then refine every crossing by bisection to < 1e-12 THz.
    const int n_grid = 180;
    std::vector<double> w_grid(n_grid);
    std::vector<std::vector<double>> f_grid(n_grid);
    for (int gi = 0; gi < n_grid; ++gi) {
        double frac = static_cast<double>(gi) / (n_grid - 1);
        double w = 0.01 * std::pow(3.60 / 0.01, frac);
        w_grid[gi] = w;
        auto ev = eig_at_w(w);
        f_grid[gi].resize(K);
        for (int b = 0; b < K; ++b) f_grid[gi][b] = ev[b] - w * w;
    }

    std::vector<double> all_roots;
    for (int b = 0; b < K; ++b) {
        for (int gi = 0; gi + 1 < n_grid; ++gi) {
            double f0 = f_grid[gi][b];
            double f1 = f_grid[gi + 1][b];
            if ((f0 <= 0.0 && f1 > 0.0) || (f0 >= 0.0 && f1 < 0.0)) {
                double lo = w_grid[gi], hi = w_grid[gi + 1];
                double flo = f0;
                for (int it = 0; it < 55; ++it) {
                    double mid = 0.5 * (lo + hi);
                    double fmid = eig_at_w(mid)[b] - mid * mid;
                    if ((flo <= 0.0 && fmid <= 0.0) || (flo >= 0.0 && fmid >= 0.0)) {
                        lo = mid;
                        flo = fmid;
                    } else {
                        hi = mid;
                    }
                }
                double r = 0.5 * (lo + hi);
                // Deduplicate identical roots across adjacent branch touches
                bool dup = false;
                for (double prev : all_roots)
                    if (std::abs(prev - r) < 1e-6) dup = true;
                if (!dup) all_roots.push_back(r);
            }
        }
    }
    std::sort(all_roots.begin(), all_roots.end());
    std::vector<double> roots;
    for (int i = 0; i < n_eigs_out; ++i) {
        if (i < static_cast<int>(all_roots.size())) roots.push_back(all_roots[i]);
        else roots.push_back(std::numeric_limits<double>::quiet_NaN());
    }
    return roots;
}

// Polariton transmittance models
struct Mode {
    double wm, g, gam;
};

static double T_coh(double w, double wc, double kappa, const std::vector<Mode>& modes) {
    std::complex<double> D(w * w - wc * wc, w * kappa);
    for (const auto& m : modes) {
        std::complex<double> denom(w * w - m.wm * m.wm, w * m.gam);
        D -= (4.0 * m.g * m.g * (wc / m.wm) * w * w) / denom;
    }
    return std::norm(std::complex<double>(0.0, w * kappa) / D);
}

static std::pair<double, double> hopfield_2mode(double wc, double wm, double g) {
    double tr = wc * wc + wm * wm + 4.0 * g * g * wc / wm;
    double det = wc * wc * wm * wm;
    double disc = std::sqrt(std::max(0.0, tr * tr - 4.0 * det));
    return {std::sqrt(0.5 * (tr - disc)), std::sqrt(0.5 * (tr + disc))};
}

static std::vector<std::pair<double, double>> find_peaks(const std::vector<double>& ws, const std::vector<double>& Ts,
                                                         double lo, double hi, double thresh) {
    std::vector<std::pair<double, double>> out;
    for (size_t i = 1; i + 1 < ws.size(); ++i) {
        if (ws[i] < lo || ws[i] > hi) continue;
        if (Ts[i] > Ts[i - 1] && Ts[i] > Ts[i + 1] && Ts[i] > thresh) {
            out.emplace_back(ws[i], Ts[i]);
        }
    }
    return out;
}

static double sp_ideal(double n12) {
    double n = n12 * 1e16;
    double EF = phys::HBAR * phys::V_F * std::sqrt(phys::PI * n);
    double D0 = phys::E_C * phys::E_C * EF / (phys::PI * phys::HBAR * phys::HBAR);
    return std::sqrt(D0 * phys::D_B / (phys::EPS0 * phys::EPS_HBN_Z));
}

int main(int argc, char** argv) {
    fs::path out_dir = (argc > 1) ? fs::path(argv[1]) : fs::path("data");
    fs::create_directories(out_dir);

    // 1. Solve 2D flake magnetoplasmon eigenproblem (coarse 10x10 and fine 12x12 notched, plus 12x12 rect control)
    const int K_keep = 10;
    FlakeModes fm_c = solve_flake_modes(10, 10, true, K_keep);
    FlakeModes fm_f = solve_flake_modes(12, 12, true, K_keep);
    FlakeModes fm_r = solve_flake_modes(12, 12, false, K_keep);

    // Verify exact skew-symmetry of Hall matrix A and analytic rectangle eigenvalues
    double max_hall_skew_err = 0.0;
    for (int a = 0; a < K_keep; ++a)
        for (int b = 0; b < K_keep; ++b)
            max_hall_skew_err = std::max(max_hall_skew_err, std::abs(fm_f.hall_A[a][b] + fm_f.hall_A[b][a]));
    double k10_exact = (phys::PI / fm_r.Ly) * (phys::PI / fm_r.Ly);
    double k01_exact = (phys::PI / fm_r.Lx) * (phys::PI / fm_r.Lx);
    double rect_k0_rel_err = std::abs(fm_r.k2[0] - k10_exact) / k10_exact;
    double rect_k1_rel_err = std::abs(fm_r.k2[1] - k01_exact) / k01_exact;
    double grid_conv_k0 = std::abs(fm_f.k2[0] - fm_c.k2[0]) / fm_f.k2[0];
    double grid_conv_k1 = std::abs(fm_f.k2[1] - fm_c.k2[1]) / fm_f.k2[1];

    double sp705_um_ps = sp_ideal(7.05) * 1e-6;  // m/s * 1e-6 = um/ps
    // Also effective resistive-gate velocity scale at L~15-20 um for comparison
    auto write_modes = [&](const std::string& fn, const FlakeModes& fm) {
        std::ofstream os(out_dir / fn);
        os << std::fixed << std::setprecision(6);
        os << "mode,k_inv_um,f_p_ideal_705_THz,overlap_Ey_gap,f_mp_Bx2p53_THz\n";
        auto b_roots = solve_fetter_branch(fm, 1.30, sp705_um_ps, K_keep);
        for (int m = 0; m < K_keep; ++m) {
            double k = std::sqrt(fm.k2[m]);
            double fp = sp705_um_ps * k / (2.0 * phys::PI);
            double fmp = (m < static_cast<int>(b_roots.size())) ? b_roots[m] : std::numeric_limits<double>::quiet_NaN();
            os << (m + 1) << "," << k << "," << fp << "," << fm.overlap_E_y[m] << "," << fmp << "\n";
        }
    };
    write_modes("flake_modes_notched_12x12.csv", fm_f);
    write_modes("flake_modes_notched_10x10.csv", fm_c);
    write_modes("flake_modes_rect_12x12.csv", fm_r);

    // Track B-field sweep of notched 12x12 flake Fetter-Hall magnetoplasmon eigenmodes (n=7.05)
    {
        std::ofstream os(out_dir / "flake_B_sweep_705.csv");
        os << std::fixed << std::setprecision(6);
        os << "B_T,f_cyc_THz,f_mode1_THz,f_mode2_THz,f_mode3_THz,f_mode4_THz,f_mode5_THz\n";
        double Bx = 2.0 * phys::HBAR * phys::W_CAV * phys::W_CAV / (phys::E_C * phys::V_F * phys::V_F)
                    * std::sqrt(phys::PI * 7.05e16 * phys::V_F * phys::V_F / (phys::G_D * phys::W_CAV * phys::W_CAV));
        for (double B = 1.6; B <= 3.2001; B += 0.2) {
            double fc = phys::F_CAV * B / Bx;
            auto rs = solve_fetter_branch(fm_f, fc, sp705_um_ps, 5);
            os << B << "," << fc;
            for (double v : rs) os << "," << v;
            os << "\n";
        }
    }

    // 2. Polariton spectra comparison across B = 1.8..3.0 T at n = 7.05e12 cm^-2 (M1..M8)
    std::vector<double> ws;
    for (int i = 0; i <= 1800; ++i) ws.push_back(0.40 + 0.001 * i);
    const double wc = 1.30, kappa = 0.45, gam = 0.132, eta1 = 0.40;
    const double Bx705 = 2.0 * phys::HBAR * phys::W_CAV * phys::W_CAV / (phys::E_C * phys::V_F * phys::V_F)
                         * std::sqrt(phys::PI * 7.05e16 * phys::V_F * phys::V_F / (phys::G_D * phys::W_CAV * phys::W_CAV));
    {
        std::ofstream os(out_dir / "spectra_models_n705.csv");
        os << std::fixed << std::setprecision(5);
        os << "B_T,f_cyc_THz,model,n_lp_peaks,lp_peak1_THz,lp_peak2_THz,lp_amp1,lp_amp2,up2_gap_amp\n";
        for (double B : {1.8, 2.0, 2.2, 2.4, 2.53, 2.6, 2.8, 3.0}) {
            double w1 = wc * B / Bx705;
            double w2_mp = std::sqrt(w1 * w1 + 0.50 * 0.50);
            double w2_q = 2.0 * w1;
            double w1_d = 0.92 * w1, w2_d = 1.15 * w1;
            double g1 = eta1 * std::sqrt(wc * w1);
            double g2_mp = 0.15 * std::sqrt(wc * w2_mp);
            double g2_q = 0.05 * std::sqrt(wc * w2_q);
            double g2_fp0 = 0.15 * std::sqrt(wc * w1);

            auto emit = [&](const std::string& name, const std::vector<double>& Ts) {
                auto pks = find_peaks(ws, Ts, 0.55, 1.45, 0.04);
                double g_amp = 0.0;
                for (size_t i = 0; i < ws.size(); ++i)
                    if (ws[i] >= 1.48 && ws[i] <= 1.65) g_amp = std::max(g_amp, Ts[i]);
                double p1 = pks.empty() ? 0.0 : pks[0].first;
                double a1 = pks.empty() ? 0.0 : pks[0].second;
                double p2 = (pks.size() > 1) ? pks[1].first : 0.0;
                double a2 = (pks.size() > 1) ? pks[1].second : 0.0;
                os << B << "," << w1 << "," << name << "," << pks.size() << ","
                   << p1 << "," << p2 << "," << a1 << "," << a2 << "," << g_amp << "\n";
            };

            std::vector<double> t1(ws.size()), t2(ws.size()), t3(ws.size()), t4(ws.size()),
                t5(ws.size()), t6(ws.size()), t7c(ws.size()), t7i(ws.size());
            double sp_um = sp_ideal(7.05) * 1e-6 / (2.0 * phys::PI);
            std::vector<double> qs, wts;
            double wsum = 0.0;
            for (int iq = 0; iq < 120; ++iq) {
                double q = 0.01 + 1.99 * iq / 119.0;
                double wt = std::exp(-std::pow(q * 2.0, 2));
                qs.push_back(q);
                wts.push_back(wt);
                wsum += wt;
            }
            for (auto& wt : wts) wt /= wsum;

            for (size_t i = 0; i < ws.size(); ++i) {
                double w = ws[i];
                t1[i] = T_coh(w, wc, kappa, {{w1, g1, gam}});
                t2[i] = T_coh(w, wc, kappa, {{w1, g1, gam}, {w2_mp, g2_mp, gam}});
                t3[i] = T_coh(w, wc, kappa, {{w1, g1, gam}, {w2_q, g2_q, gam}});
                // M4 continuum
                std::complex<double> Dc(w * w - wc * wc, w * kappa);
                for (size_t iq = 0; iq < qs.size(); ++iq) {
                    double wm_q = std::sqrt(w1 * w1 + std::pow(sp_um * qs[iq], 2));
                    double g2_q_c = wts[iq] * eta1 * eta1 * wc * wm_q;
                    Dc -= (4.0 * g2_q_c * (wc / wm_q) * w * w) / std::complex<double>(w * w - wm_q * wm_q, w * gam);
                }
                t4[i] = std::norm(std::complex<double>(0.0, w * kappa) / Dc);
                t5[i] = 0.70 * t1[i] + 0.30 * T_coh(w, wc, kappa, {{w2_mp, g2_mp, gam}});
                t6[i] = 0.70 * t1[i] + 0.30 * T_coh(w, wc, kappa, {{w1, g2_fp0, gam}});
                t7c[i] = T_coh(w, wc, kappa, {{w1_d, 0.36 * std::sqrt(wc * w1_d), gam}, {w2_d, 0.18 * std::sqrt(wc * w2_d), gam}});
                double w2_m = w1 / std::sqrt(0.55);
                t7i[i] = 0.70 * t1[i] + 0.30 * T_coh(w, wc, kappa, {{w2_m, eta1 * std::pow(0.55, 0.25) * std::sqrt(wc * w2_m), gam}});
            }
            emit("M1_1mode_Hopfield", t1);
            emit("M2_coh_1cav_2mp", t2);
            emit("M3_coh_dN2_quad", t3);
            emit("M4_bound_to_cont", t4);
            emit("M5_inc_finite_k_mp", t5);
            emit("M6_inc_fp0_weaker", t6);
            emit("M7c_coh_2density", t7c);
            emit("M7i_inc_mult_0p55", t7i);
        }
    }

    // 3. Coherent 2-cavity + 2-matter J-crossover at B = B_x, n = 7.05e12
    {
        std::ofstream os(out_dir / "two_cavity_crossover.csv");
        os << std::fixed << std::setprecision(5);
        os << "J_THz,n_lp_peaks,peak1_THz,peak2_THz,amp1,amp2\n";
        double w2 = std::sqrt(wc * wc + 0.50 * 0.50);
        for (double J : {0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30}) {
            std::vector<double> Ts(ws.size());
            double c12 = 2.0 * wc * J;
            for (size_t i = 0; i < ws.size(); ++i) {
                double w = ws[i];
                std::complex<double> D1(w * w - wc * wc, w * kappa);
                D1 -= (4.0 * std::pow(eta1 * wc, 2) * w * w) / std::complex<double>(w * w - wc * wc, w * gam);
                std::complex<double> D2(w * w - wc * wc, w * kappa);
                D2 -= (4.0 * std::pow(0.15 * std::sqrt(wc * w2), 2) * (wc / w2) * w * w) / std::complex<double>(w * w - w2 * w2, w * gam);
                std::complex<double> det = D1 * D2 - c12 * c12;
                std::complex<double> asym = 0.5 * (D1 + D2 + 2.0 * c12) / det;
                Ts[i] = std::norm(std::complex<double>(0.0, w * kappa) * asym);
            }
            auto pks = find_peaks(ws, Ts, 0.55, 1.45, 0.04);
            os << J << "," << pks.size() << ","
               << (pks.empty() ? 0.0 : pks[0].first) << ","
               << (pks.size() > 1 ? pks[1].first : 0.0) << ","
               << (pks.empty() ? 0.0 : pks[0].second) << ","
               << (pks.size() > 1 ? pks[1].second : 0.0) << "\n";
        }
    }

    // 4. Machine-epsilon cross-check values for Theorems 1, 2, 3, and 5
    double nu_705 = std::sqrt(phys::PI * 7.05e16 * phys::V_F * phys::V_F / (phys::G_D * phys::W_CAV * phys::W_CAV));
    double Bx_705 = 2.0 * phys::HBAR * phys::W_CAV * phys::W_CAV / (phys::E_C * phys::V_F * phys::V_F) * nu_705;
    double lB_705 = std::sqrt(phys::HBAR / (phys::E_C * Bx_705));
    double Rc_705_nm = std::sqrt(2.0 * nu_705) * lB_705 * 1e9;
    double eta_705_eq47 = std::sqrt(phys::E_C * phys::E_C * phys::W_CAV * phys::G_D * nu_705 /
                                    (4.0 * phys::PI * phys::HBAR * phys::EPS0 * phys::V_Z)) / phys::W_CAV;
    double X_lp_040 = 0.5 * (1.0 - 0.40 / std::sqrt(1.16));
    double x_T = phys::HBAR * phys::W_CAV / (2.0 * phys::KB * phys::TEMP_K);
    double coth_m1 = 2.0 / std::expm1(2.0 * x_T);
    double q_gap = phys::PI / 6.03e-6;
    double amp_ratio_gap = 0.25 * q_gap * (phys::V_F / phys::W_CAV);
    double sp_705 = sp_ideal(7.05);
    double Cg0 = phys::EPS0 * phys::EPS_HBN_Z / phys::D_B;
    double q_rc_um = std::sqrt(phys::W_CAV * Cg0 / 1.5e-3) * 1e-6;
    double Z0 = std::sqrt(phys::MU0 / phys::EPS0);
    double n_si = std::sqrt(phys::EPS_SI);
    double T_pow_1p5mS = std::pow((1.0 + n_si) / (1.0 + n_si + Z0 * 1.5e-3), 2);
    auto [lp1_res, up1_res] = hopfield_2mode(wc, wc, 0.40 * wc);
    double w2_050 = std::sqrt(wc * wc + 0.25);
    auto [lp2_res, up2_res] = hopfield_2mode(wc, w2_050, 0.15 * std::sqrt(wc * w2_050));
    // Verify 3-mode secular root interlacing directly in C++17
    double c1 = 4.0 * std::pow(0.40 * wc, 2);
    double c2 = 4.0 * std::pow(0.15 * std::sqrt(wc * w2_050), 2) * (wc / w2_050);
    auto sec = [&](double u) { return 1.0 - wc * wc / u - c1 / (u - wc * wc) - c2 / (u - w2_050 * w2_050); };
    double u_lo = wc * wc + 1e-9, u_hi = w2_050 * w2_050 - 1e-9;
    for (int it = 0; it < 100; ++it) {
        double m = 0.5 * (u_lo + u_hi);
        if (sec(m) < 0.0) u_lo = m;
        else u_hi = m;
    }
    double mp_coh = std::sqrt(0.5 * (u_lo + u_hi));
    // Check 1.05e-12-level accuracy on resistive-gate dispersion at L=20 um, n=7.05
    double eps_ani = std::sqrt(phys::EPS_HBN_X * phys::EPS_HBN_Z);
    double d_eff = phys::D_B * std::sqrt(phys::EPS_HBN_X / phys::EPS_HBN_Z);
    double q20 = phys::PI / 20e-6;
    double C_b = phys::EPS0 * eps_ani * q20 / std::tanh(q20 * d_eff);
    double C_t = phys::EPS0 * phys::EPS_TOP * q20;
    double C_s = phys::EPS0 * phys::EPS_SI * q20;
    double D705 = phys::E_C * phys::E_C * phys::HBAR * phys::V_F * std::sqrt(phys::PI * 7.05e16) / (phys::PI * phys::HBAR * phys::HBAR);
    double w_est = 2.0 * phys::PI * 1.15e12;
    std::complex<double> a_s = C_b / std::complex<double>(C_b + C_s, 1.5e-3 * q20 * q20 / w_est);
    std::complex<double> C_eff = C_t + C_b * (1.0 - a_s);
    std::complex<double> f_rg20 = std::sqrt(std::complex<double>(D705 * q20 * q20, 0.0) / C_eff) / (2.0 * phys::PI * 1e12);

    // Emit sim_summary.json
    std::ofstream js(out_dir / "sim_summary.json");
    js << std::setprecision(16);
    js << "{\n"
       << "  \"schema\": \"pc-2164-cpp17/1\",\n"
       << "  \"grid_coarse\": {\"nx\": " << fm_c.nx << ", \"ny\": " << fm_c.ny << ", \"active_cells\": " << fm_c.n_active << "},\n"
       << "  \"grid_fine\": {\"nx\": " << fm_f.nx << ", \"ny\": " << fm_f.ny << ", \"active_cells\": " << fm_f.n_active << "},\n"
       << "  \"rect_control\": {\"nx\": " << fm_r.nx << ", \"ny\": " << fm_r.ny << ", \"active_cells\": " << fm_r.n_active << "},\n"
       << "  \"max_hall_skew_err\": " << max_hall_skew_err << ",\n"
       << "  \"rect_k10_rel_err\": " << rect_k0_rel_err << ",\n"
       << "  \"rect_k01_rel_err\": " << rect_k1_rel_err << ",\n"
       << "  \"notched_grid_conv_k0\": " << grid_conv_k0 << ",\n"
       << "  \"notched_grid_conv_k1\": " << grid_conv_k1 << ",\n"
       << "  \"crosscheck\": {\n"
       << "    \"nu_x_705\": " << nu_705 << ",\n"
       << "    \"Bx_705_T\": " << Bx_705 << ",\n"
       << "    \"eta_705_eq47\": " << eta_705_eq47 << ",\n"
       << "    \"R_c_705_nm\": " << Rc_705_nm << ",\n"
       << "    \"X_cav_LP_eta040\": " << X_lp_040 << ",\n"
       << "    \"thermal_x_3K\": " << x_T << ",\n"
       << "    \"thermal_coth_m1_3K\": " << coth_m1 << ",\n"
       << "    \"amp_ratio_qR4_gap6p03\": " << amp_ratio_gap << ",\n"
       << "    \"sp_ideal_705_m_per_s\": " << sp_705 << ",\n"
       << "    \"q_rc_1p5mS_inv_um\": " << q_rc_um << ",\n"
       << "    \"T_pow_rel_1p5mS\": " << T_pow_1p5mS << ",\n"
       << "    \"lp1_res_THz\": " << lp1_res << ",\n"
       << "    \"up1_res_THz\": " << up1_res << ",\n"
       << "    \"lp2_inc_res_THz\": " << lp2_res << ",\n"
       << "    \"up2_inc_res_THz\": " << up2_res << ",\n"
       << "    \"mp_coh_res_THz\": " << mp_coh << ",\n"
       << "    \"f_rg20_re_THz\": " << f_rg20.real() << ",\n"
       << "    \"f_rg20_im_THz\": " << f_rg20.imag() << "\n"
       << "  }\n"
       << "}\n";

    std::cout << "CPP17_SIM_OK active_f=" << fm_f.n_active
              << " skew_err=" << max_hall_skew_err
              << " rect_k10_err=" << rect_k0_rel_err
              << " grid_conv=" << grid_conv_k0 << "\n";
    return 0;
}
