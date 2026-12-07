#include "LBM.h"
#include <cmath>
#include <iostream>
#include <iomanip>
#include <algorithm>

LBM::ConfigD2Q9 LBM::configurarCavity(int Nx, int Ny, double Re, double u_lid, TipoTampa tipo, double tempos_rampa, int max_iter, double tol) {
    ConfigD2Q9 cfg{};
    cfg.Nx = Nx;
    cfg.Ny = Ny;
    cfg.Re = Re;
    cfg.u_lid = u_lid;
    cfg.tipo_tampa = tipo;
    cfg.max_iter = max_iter;
    cfg.tol = tol;

    double L = static_cast<double>(Ny);
    cfg.nu = (u_lid * L) / Re;
    cfg.tau = 3.0 * cfg.nu + 0.5;
    cfg.passos_rampa = (tipo == TipoTampa::ACELERADA) ? static_cast<int>(tempos_rampa * (L / u_lid)) : 0;
    return cfg;
}

LBM::DadosGhia LBM::obterDadosGhia(double Re) {
    DadosGhia g;
    g.y = {0.0000, 0.0547, 0.0625, 0.0703, 0.1016, 0.1719, 0.2813, 0.4531, 0.5000,
           0.6172, 0.7344, 0.8516, 0.9531, 0.9609, 0.9688, 0.9766, 1.0000};
    g.x = {0.0000, 0.0625, 0.0703, 0.0781, 0.0938, 0.1563, 0.2266, 0.2344, 0.5000,
           0.8047, 0.8594, 0.9063, 0.9453, 0.9531, 0.9609, 0.9688, 1.0000};

    if (std::abs(Re - 100.0) < 1e-3) {
        g.u = {0.0000, -0.03717, -0.04192, -0.04775, -0.06434, -0.10150, -0.15662, -0.21090, -0.20581,
               -0.13641, 0.00332, 0.23151, 0.68717, 0.73722, 0.78871, 0.84123, 1.0000};
        g.v = {0.0000, 0.09233, 0.10091, 0.10890, 0.12317, 0.16077, 0.17507, 0.17527, 0.05454,
               -0.24533, -0.22445, -0.16914, -0.10313, -0.08864, -0.07391, -0.05906, 0.0000};
    } else if (std::abs(Re - 400.0) < 1e-3) {
        g.u = {0.0000, -0.08186, -0.09266, -0.10338, -0.14612, -0.24299, -0.32726, -0.17119, -0.11477,
               0.02135, 0.16256, 0.29093, 0.55892, 0.61756, 0.68439, 0.75837, 1.0000};
        g.v = {0.0000, 0.18360, 0.19713, 0.20920, 0.22965, 0.28124, 0.30203, 0.30174, 0.05186,
               -0.38598, -0.44993, -0.23827, -0.22847, -0.19254, -0.15663, -0.12146, 0.0000};
    } else if (std::abs(Re - 1000.0) < 1e-3) {
        g.u = {0.0000, -0.18109, -0.20196, -0.22220, -0.29730, -0.38289, -0.27805, -0.10648, -0.06080,
               0.05702, 0.18719, 0.33304, 0.46604, 0.51117, 0.57492, 0.65928, 1.0000};
        g.v = {0.0000, 0.27485, 0.29012, 0.30353, 0.32627, 0.37095, 0.33075, 0.32235, 0.02526,
               -0.31966, -0.42665, -0.51550, -0.39188, -0.33714, -0.27669, -0.21388, 0.0000};
    } else if (std::abs(Re - 3200.0) < 1e-3) {
        g.u = {0.0000, -0.32407, -0.35344, -0.37827, -0.41933, -0.34323, -0.24427, -0.086636, -0.04272,
               0.07156, 0.19791, 0.34682, 0.46101, 0.46547, 0.48296, 0.53236, 1.0000};
        g.v = {0.0000, 0.39560, 0.40917, 0.41906, 0.42768, 0.37119, 0.29030, 0.28188, 0.00999,
               -0.31184, -0.37401, -0.44307, -0.54053, -0.52357, -0.47425, -0.39017, 0.0000};
    } else if (std::abs(Re - 5000.0) < 1e-3) {
        g.u = {0.0000, -0.41165, -0.42901, -0.43643, -0.40435, -0.33050, -0.22855, -0.07404, -0.03039,
               0.08183, 0.20087, 0.33556, 0.46036, 0.45992, 0.46120, 0.48223, 1.0000};
        g.v = {0.0000, 0.42447, 0.43329, 0.43648, 0.42951, 0.35368, 0.28066, 0.27280, 0.00945,
               -0.30018, -0.36214, -0.41442, -0.52876, -0.55408, -0.55069, -0.49774, 0.0000};
    } else if (std::abs(Re - 7500.0) < 1e-3) {
        g.u = {0.0000, -0.43590, -0.43648, -0.43154, -0.40435, -0.33050, -0.22855, -0.07404, -0.03039,
               0.08183, 0.20087, 0.33556, 0.46036, 0.45992, 0.46120, 0.48223, 1.0000};
        g.v = {0.0000, 0.43983, 0.43733, 0.43124, 0.41487, 0.35070, 0.28003, 0.27224, 0.00831,
               -0.30719, -0.36737, -0.41496, -0.52987, -0.54302, -0.52347, -0.44236, 0.0000};
    } else if (std::abs(Re - 10000.0) < 1e-3) {
        g.u = {0.0000, -0.42735, -0.42537, -0.41657, -0.38000, -0.32709, -0.23186, -0.07540, -0.03111,
               0.08344, 0.20673, 0.34635, 0.47804, 0.48070, 0.47783, 0.47221, 1.0000};
        g.v = {0.0000, 0.43983, 0.43733, 0.43124, 0.41487, 0.35070, 0.28003, 0.27224, 0.00831,
               -0.30719, -0.36737, -0.41496, -0.52987, -0.54302, -0.52347, -0.44236, 0.0000};
    } else {
        g.y.clear(); g.x.clear();
    }
    return g;
}

static double interpolarLinear(const std::vector<double>& xs, const std::vector<double>& ys, double x_alvo) {
    if (x_alvo <= xs.front()) return ys.front();
    if (x_alvo >= xs.back()) return ys.back();
    auto it = std::lower_bound(xs.begin(), xs.end(), x_alvo);
    size_t idx = std::distance(xs.begin(), it);
    double x0 = xs[idx - 1], x1 = xs[idx];
    double y0 = ys[idx - 1], y1 = ys[idx];
    return y0 + (y1 - y0) * ((x_alvo - x0) / (x1 - x0));
}

LBM::ResultadoSimulacao LBM::simularLidDrivenCavity(const ConfigD2Q9& cfg) {
    ResultadoSimulacao res{};
    res.cfg = cfg;
    res.estavel = true;
    res.erro_L2_ghia_u = -1.0;

    const int Nx = cfg.Nx;
    const int Ny = cfg.Ny;
    const size_t total_nos = static_cast<size_t>(Nx) * Ny;

    // Vetores D2Q9: 0:(0,0), 1:(1,0), 2:(0,1), 3:(-1,0), 4:(0,-1), 5:(1,1), 6:(-1,1), 7:(-1,-1), 8:(1,-1)
    const int cx[9]  = {0, 1, 0, -1, 0, 1, -1, -1, 1};
    const int cy[9]  = {0, 0, 1, 0, -1, 1, 1, -1, -1};
    const int opp[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};
    const double w[9] = {4.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0};

    std::vector<double> f(total_nos * 9, 0.0);
    std::vector<double> f_new(total_nos * 9, 0.0);
    std::vector<double> u_old(total_nos, 0.0);
    std::vector<double> v_old(total_nos, 0.0);

    // Inicializacao em repouso (rho = 1, u = 0, v = 0)
    for (size_t idx = 0; idx < total_nos; ++idx) {
        for (int q = 0; q < 9; ++q) {
            f[idx * 9 + q] = w[q];
        }
    }

    const double omega = 1.0 / cfg.tau;
    const int check_interval = 500;

    for (int iter = 1; iter <= cfg.max_iter; ++iter) {
        // Velocidade instantanea da tampa (impulsiva ou rampa linear)
        double u_tampa = cfg.u_lid;
        if (cfg.tipo_tampa == TipoTampa::ACELERADA && iter < cfg.passos_rampa) {
            u_tampa = cfg.u_lid * (static_cast<double>(iter) / static_cast<double>(cfg.passos_rampa));
        }

        // 1. Colisao BGK + Streaming com Half-Way Bounce-Back
        for (int y = 0; y < Ny; ++y) {
            for (int x = 0; x < Nx; ++x) {
                size_t idx = static_cast<size_t>(y) * Nx + x;
                const double* fq = &f[idx * 9];

                double rho = fq[0] + fq[1] + fq[2] + fq[3] + fq[4] + fq[5] + fq[6] + fq[7] + fq[8];
                double ux  = (fq[1] + fq[5] + fq[8] - (fq[3] + fq[6] + fq[7])) / rho;
                double uy  = (fq[2] + fq[5] + fq[6] - (fq[4] + fq[7] + fq[8])) / rho;
                double u2  = ux * ux + uy * uy;

                for (int q = 0; q < 9; ++q) {
                    double cu = cx[q] * ux + cy[q] * uy;
                    double feq = w[q] * rho * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u2);
                    double f_post = fq[q] - omega * (fq[q] - feq);

                    int xn = x + cx[q];
                    int yn = y + cy[q];

                    // Half-Way Bounce-Back nas 4 paredes
                    if (xn < 0 || xn >= Nx || yn < 0 || yn >= Ny) {
                        double termo_parede = 0.0;
                        if (yn >= Ny) {
                            // Parede superior movel (tampa com velocidade u_tampa)
                            termo_parede = 6.0 * w[q] * rho * (cx[q] * u_tampa);
                        }
                        f_new[idx * 9 + opp[q]] = f_post - termo_parede;
                    } else {
                        size_t idx_n = static_cast<size_t>(yn) * Nx + xn;
                        f_new[idx_n * 9 + q] = f_post;
                    }
                }
            }
        }

        f.swap(f_new);

        // 2. Verificacao de convergencia e estabilidade a cada check_interval
        if (iter % check_interval == 0 || iter == cfg.max_iter) {
            double num = 0.0, den = 0.0;
            bool divergiu = false;

            for (size_t idx = 0; idx < total_nos; ++idx) {
                const double* fq = &f[idx * 9];
                double rho = fq[0] + fq[1] + fq[2] + fq[3] + fq[4] + fq[5] + fq[6] + fq[7] + fq[8];
                if (std::isnan(rho) || std::isinf(rho) || rho <= 0.0) {
                    divergiu = true;
                    break;
                }
                double ux = (fq[1] + fq[5] + fq[8] - (fq[3] + fq[6] + fq[7])) / rho;
                double uy = (fq[2] + fq[5] + fq[6] - (fq[4] + fq[7] + fq[8])) / rho;

                double du = ux - u_old[idx];
                double dv = uy - v_old[idx];
                num += du * du + dv * dv;
                den += ux * ux + uy * uy;
                u_old[idx] = ux;
                v_old[idx] = uy;
            }

            if (divergiu) {
                res.estavel = false;
                res.iteracoes_executadas = iter;
                res.residuo_final = -1.0;
                std::cout << "  [INSTAVEL] " << cfg.Nx << "x" << cfg.Ny << " Re=" << cfg.Re << " divergiu na iter " << iter << "\n";
                return res;
            }

            double residuo = (den > 1e-14) ? std::sqrt(num / den) : 1.0;
            res.hist_iter.push_back(iter);
            res.hist_residuo.push_back(residuo);
            res.iteracoes_executadas = iter;
            res.residuo_final = residuo;

            // So permite parar por convergencia depois que a rampa de aceleracao ja terminou
            if (iter > cfg.passos_rampa + check_interval && residuo < cfg.tol) {
                break;
            }
        }
    }

    // 3. Extracao dos perfis centrais normalizados (Half-Way: nos em (i + 0.5)/N)
    int x_mid = Nx / 2;
    int y_mid = Ny / 2;

    res.perfil_y.reserve(Ny + 2);
    res.perfil_u.reserve(Ny + 2);
    res.perfil_y.push_back(0.0);
    res.perfil_u.push_back(0.0); // Parede inferior y=0
    for (int y = 0; y < Ny; ++y) {
        size_t idx = static_cast<size_t>(y) * Nx + x_mid;
        res.perfil_y.push_back((y + 0.5) / static_cast<double>(Ny));
        res.perfil_u.push_back(u_old[idx] / cfg.u_lid);
    }
    res.perfil_y.push_back(1.0);
    res.perfil_u.push_back(1.0); // Tampa superior y=1

    res.perfil_x.reserve(Nx + 2);
    res.perfil_v.reserve(Nx + 2);
    res.perfil_x.push_back(0.0);
    res.perfil_v.push_back(0.0);
    for (int x = 0; x < Nx; ++x) {
        size_t idx = static_cast<size_t>(y_mid) * Nx + x;
        res.perfil_x.push_back((x + 0.5) / static_cast<double>(Nx));
        res.perfil_v.push_back(v_old[idx] / cfg.u_lid);
    }
    res.perfil_x.push_back(1.0);
    res.perfil_v.push_back(0.0);

    // Velocidade no centro geometrico (0.5, 0.5) para estudo de convergencia de malha
    res.u_centro = interpolarLinear(res.perfil_y, res.perfil_u, 0.5);

    // 4. Comparacao automatica com Ghia et al. (1982)
    DadosGhia ghia = obterDadosGhia(cfg.Re);
    if (!ghia.y.empty()) {
        double soma_err2 = 0.0, soma_ref2 = 0.0;
for (size_t i = 0; i < ghia.y.size(); ++i) {
double u_interp = interpolarLinear(res.perfil_y, res.perfil_u, ghia.y[i]);
double diff = u_interp - ghia.u[i];
soma_err2 += diff * diff;
soma_ref2 += ghia.u[i] * ghia.u[i];
}
res.erro_L2_ghia_u = 100.0 * std::sqrt(soma_err2 / soma_ref2);
}
std::cout << "  [OK] " << cfg.Nx << "x" << cfg.Ny << " Re=" << cfg.Re
<< " (" << (cfg.tipo_tampa == TipoTampa::IMPULSIVA ? "Impulsiva" : "Acelerada") << ")"
<< " | iter=" << res.iteracoes_executadas
<< " | res=" << std::scientific << std::setprecision(2) << res.residuo_final;
if (res.erro_L2_ghia_u >= 0.0) {
std::cout << " | Erro L2 Ghia=" << std::fixed << std::setprecision(2) << res.erro_L2_ghia_u << "%";
}
std::cout << "\n";
return res;
}