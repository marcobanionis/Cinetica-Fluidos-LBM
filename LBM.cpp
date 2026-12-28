#include "LBM.h"
#include <cmath>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <fstream>
#include <sstream>

LBM::ConfigD2Q9 LBM::configurarCavity(int Nx, int Ny, double Re, double u_lid, TipoTampa tipo, double tempos_rampa, int max_iter, double tol, bool exportar_vtk, const std::string& arquivo_vtk) {
    ConfigD2Q9 cfg{};
    cfg.Nx = Nx;
    cfg.Ny = Ny;
    cfg.Re = Re;
    cfg.u_lid = u_lid;
    cfg.tipo_tampa = tipo;
    cfg.max_iter = max_iter;
    cfg.tol = tol;
    cfg.exportar_vtk = exportar_vtk;
    cfg.arquivo_vtk = arquivo_vtk;

    double L = static_cast<double>(Ny);
    cfg.tau = 0.575;
    cfg.nu = (cfg.tau - 0.5) / 3.0;
    cfg.u_lid = (Re * cfg.nu) / L;
    cfg.passos_rampa = (tipo == TipoTampa::ACELERADA) ? static_cast<int>(tempos_rampa * (L / cfg.u_lid)) : 0;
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
            f[q * total_nos + idx] = w[q];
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
                double fq[9];
                for (int q = 0; q < 9; ++q) fq[q] = f[q * total_nos + idx];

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
                        f_new[opp[q] * total_nos + idx] = f_post - termo_parede;
                    } else {
                        size_t idx_n = static_cast<size_t>(yn) * Nx + xn;
                        f_new[q * total_nos + idx_n] = f_post;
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
                double fq[9];
                for (int q = 0; q < 9; ++q) fq[q] = f[q * total_nos + idx];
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

if (cfg.exportar_vtk && !cfg.arquivo_vtk.empty()) {
    std::ofstream vtk(cfg.arquivo_vtk);
    vtk << "# vtk DataFile Version 3.0\nLid-Driven Cavity 2D LBM\nASCII\nDATASET STRUCTURED_POINTS\n";
    vtk << "DIMENSIONS " << Nx << " " << Ny << " 1\nORIGIN 0.5 0.5 0.0\nSPACING 1.0 1.0 1.0\n";
    vtk << "POINT_DATA " << total_nos << "\nVECTORS velocidade float\n";
    for (size_t idx = 0; idx < total_nos; ++idx) {
        vtk << (u_old[idx] / cfg.u_lid) << " " << (v_old[idx] / cfg.u_lid) << " 0.0\n";
    }
    vtk.close();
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

LBM::AnaliseMalha LBM::calcularConvergenciaMalha(const std::vector<ResultadoSimulacao>& resultados) {
    AnaliseMalha am;
    std::vector<const ResultadoSimulacao*> validos;
    for (const auto& r : resultados) {
        if (r.estavel) {
            validos.push_back(&r);
            am.N_lista.push_back(r.cfg.Nx);
            am.u_centro_lista.push_back(r.u_centro);
        }
    }
    am.erro_relativo_pct.resize(validos.size(), -1.0);
    am.ordem_p.resize(validos.size(), -1.0);

    std::vector<double> diff_L2(validos.size(), 0.0);
    for (size_t i = 1; i < validos.size(); ++i) {
        double soma_diff2 = 0.0, soma_ref2 = 0.0;
        for (int k = 1; k < 100; ++k) {
            double y_eval = k / 100.0;
            double u_grosso = interpolarLinear(validos[i - 1]->perfil_y, validos[i - 1]->perfil_u, y_eval);
            double u_fino   = interpolarLinear(validos[i]->perfil_y, validos[i]->perfil_u, y_eval);
            double d = u_fino - u_grosso;
            soma_diff2 += d * d;
            soma_ref2  += u_fino * u_fino;
        }
        diff_L2[i] = std::sqrt(soma_diff2 / 99.0);
        am.erro_relativo_pct[i] = 100.0 * std::sqrt(soma_diff2 / soma_ref2);

        if (i >= 2 && diff_L2[i] > 1e-14 && diff_L2[i - 1] > 1e-14) {
            am.ordem_p[i] = std::log(diff_L2[i - 1] / diff_L2[i]) / std::log(2.0);
        }
    }
    return am;
}

// ============================================================================
// PERSISTENCIA AUTOMATICA EM CSV (CAPITULO 1)
// ============================================================================
void LBM::salvarCap1CSV(const std::string& prefixo, const std::vector<ResultadoSimulacao>& resultados) {
    std::ofstream f_res(prefixo + "_resumo.csv");
    std::ofstream f_prf(prefixo + "_perfis.csv");
    std::ofstream f_hist(prefixo + "_residuos.csv");

    f_res << "Nx,Ny,Re,u_lid,tau,tipo,estavel,iter,u_centro,erro_L2\n";
    for (size_t idx = 0; idx < resultados.size(); ++idx) {
        const auto& r = resultados[idx];
        f_res << r.cfg.Nx << "," << r.cfg.Ny << "," << r.cfg.Re << "," << r.cfg.u_lid << ","
              << r.cfg.tau << "," << (r.cfg.tipo_tampa == TipoTampa::IMPULSIVA ? 0 : 1) << ","
              << (r.estavel ? 1 : 0) << "," << r.iteracoes_executadas << ","
              << std::setprecision(12) << r.u_centro << "," << r.erro_L2_ghia_u << "\n";

        for (size_t j = 0; j < r.perfil_y.size(); ++j) {
            f_prf << idx << "," << std::setprecision(10) << r.perfil_y[j] << "," << r.perfil_u[j] << "\n";
        }
        for (size_t j = 0; j < r.hist_iter.size(); ++j) {
            f_hist << idx << "," << r.hist_iter[j] << "," << std::setprecision(10) << r.hist_residuo[j] << "\n";
        }
    }
}

std::vector<LBM::ResultadoSimulacao> LBM::carregarCap1CSV(const std::string& prefixo) {
    std::vector<ResultadoSimulacao> resultados;
    std::ifstream f_res(prefixo + "_resumo.csv");
    if (!f_res.is_open()) return resultados;

    std::string linha;
    std::getline(f_res, linha); // Pula cabecalho
    while (std::getline(f_res, linha)) {
        if (linha.empty()) continue;
        std::stringstream ss(linha);
        std::string item;
        std::vector<double> v;
        while (std::getline(ss, item, ',')) v.push_back(std::stod(item));
        if (v.size() < 10) continue;

        ResultadoSimulacao r{};
        r.cfg.Nx = static_cast<int>(v[0]);
        r.cfg.Ny = static_cast<int>(v[1]);
        r.cfg.Re = v[2];
        r.cfg.u_lid = v[3];
        r.cfg.tau = v[4];
        r.cfg.nu = (r.cfg.tau - 0.5) / 3.0;
        r.cfg.tipo_tampa = (static_cast<int>(v[5]) == 0) ? TipoTampa::IMPULSIVA : TipoTampa::ACELERADA;
        r.estavel = (static_cast<int>(v[6]) == 1);
        r.iteracoes_executadas = static_cast<int>(v[7]);
        r.u_centro = v[8];
        r.erro_L2_ghia_u = v[9];
        resultados.push_back(r);
    }

    std::ifstream f_prf(prefixo + "_perfis.csv");
    while (std::getline(f_prf, linha)) {
        if (linha.empty()) continue;
        std::stringstream ss(linha);
        std::string s_id, s_y, s_u;
        std::getline(ss, s_id, ','); std::getline(ss, s_y, ','); std::getline(ss, s_u, ',');
        size_t id = std::stoul(s_id);
        if (id < resultados.size()) {
            resultados[id].perfil_y.push_back(std::stod(s_y));
            resultados[id].perfil_u.push_back(std::stod(s_u));
        }
    }

    std::ifstream f_hist(prefixo + "_residuos.csv");
    while (std::getline(f_hist, linha)) {
        if (linha.empty()) continue;
        std::stringstream ss(linha);
        std::string s_id, s_it, s_res;
        std::getline(ss, s_id, ','); std::getline(ss, s_it, ','); std::getline(ss, s_res, ',');
        size_t id = std::stoul(s_id);
        if (id < resultados.size()) {
            resultados[id].hist_iter.push_back(std::stoi(s_it));
            resultados[id].hist_residuo.push_back(std::stod(s_res));
        }
    }
    return resultados;
}

// ============================================================================
// CAPITULO 2: ESCOAMENTO EM DUTO 2D (POISEUILLE - PERIODICO + GUO FORCING)
// ============================================================================
LBM::ConfigDuto2D LBM::configurarDuto(int Nx, int Ny, double Re, double u_max, double tau, int max_iter, double tol, const std::string& grupo) {
    ConfigDuto2D cfg{};
    cfg.Nx = Nx;
    cfg.Ny = Ny;
    cfg.Re = Re;
    cfg.u_max = u_max;
    cfg.tau = tau;
    cfg.nu = (tau - 0.5) / 3.0;
    double H = static_cast<double>(Ny);
    // Relacao analitica de Poiseuille plano: u_max = (gx * H^2) / (8 * nu)
    cfg.gx = (8.0 * cfg.nu * u_max) / (H * H);
    cfg.max_iter = max_iter;
    cfg.tol = tol;
    cfg.grupo = grupo;
    return cfg;
}

LBM::ResultadoDuto2D LBM::simularDutoPoiseuille(const ConfigDuto2D& cfg) {
    ResultadoDuto2D res{};
    res.cfg = cfg;

    const int Nx = cfg.Nx;
    const int Ny = cfg.Ny;
    const size_t total_nos = static_cast<size_t>(Nx) * Ny;

    const int cx[9]  = {0, 1, 0, -1, 0, 1, -1, -1, 1};
    const int cy[9]  = {0, 0, 1, 0, -1, 1, 1, -1, -1};
    const int opp[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};
    const double w[9] = {4.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0};

    // Layout SoA para vetorizacao SIMD
    std::vector<double> f(total_nos * 9, 0.0);
    std::vector<double> f_new(total_nos * 9, 0.0);
    std::vector<double> u_old(total_nos, 0.0);

    for (size_t idx = 0; idx < total_nos; ++idx) {
        for (int q = 0; q < 9; ++q) f[q * total_nos + idx] = w[q];
    }

    const double omega = 1.0 / cfg.tau;
    const double coef_guo = 1.0 - 0.5 * omega;
    const int check_interval = 500;

    for (int iter = 1; iter <= cfg.max_iter; ++iter) {
        for (int y = 0; y < Ny; ++y) {
            for (int x = 0; x < Nx; ++x) {
                size_t idx = static_cast<size_t>(y) * Nx + x;
                double fq[9];
                for (int q = 0; q < 9; ++q) fq[q] = f[q * total_nos + idx];

                double rho = fq[0] + fq[1] + fq[2] + fq[3] + fq[4] + fq[5] + fq[6] + fq[7] + fq[8];
                double Fx = rho * cfg.gx;
                // Velocidade fisica corrigida de Guo et al. (2002): u* = (sum f_q c_q + 0.5*F) / rho
                double ux = (fq[1] + fq[5] + fq[8] - (fq[3] + fq[6] + fq[7]) + 0.5 * Fx) / rho;
                double uy = (fq[2] + fq[5] + fq[6] - (fq[4] + fq[7] + fq[8])) / rho;
                double u2 = ux * ux + uy * uy;

                for (int q = 0; q < 9; ++q) {
                    double cu = cx[q] * ux + cy[q] * uy;
                    double feq = w[q] * rho * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u2);
                    // Termo fonte discreto de Guo et al. (2002) na direcao x
                    double Sq = coef_guo * w[q] * (3.0 * (cx[q] - ux) + 9.0 * cu * cx[q]) * Fx;
                    double f_post = fq[q] - omega * (fq[q] - feq) + Sq;

                    // Periodicidade exata em x; Half-Way Bounce-Back em y=0 e y=Ny-1
                    int xn = (x + cx[q] + Nx) % Nx;
                    int yn = y + cy[q];

                    if (yn < 0 || yn >= Ny) {
                        f_new[opp[q] * total_nos + idx] = f_post;
                    } else {
                        size_t idx_n = static_cast<size_t>(yn) * Nx + xn;
                        f_new[q * total_nos + idx_n] = f_post;
                    }
                }
            }
        }
        f.swap(f_new);

        if (iter % check_interval == 0 || iter == cfg.max_iter) {
            double num = 0.0, den = 0.0;
            for (size_t idx = 0; idx < total_nos; ++idx) {
                double rho = 0.0;
                for (int q = 0; q < 9; ++q) rho += f[q * total_nos + idx];
                double Fx = rho * cfg.gx;
                double ux = (f[1*total_nos+idx] + f[5*total_nos+idx] + f[8*total_nos+idx]
                          - (f[3*total_nos+idx] + f[6*total_nos+idx] + f[7*total_nos+idx]) + 0.5 * Fx) / rho;
                double du = ux - u_old[idx];
                num += du * du;
                den += ux * ux;
                u_old[idx] = ux;
            }
            double residuo = (den > 1e-14) ? std::sqrt(num / den) : 1.0;
            res.iteracoes_executadas = iter;
            res.residuo_final = residuo;
            if (residuo < cfg.tol) break;
        }
    }

    // Extracao do perfil transversal u(y)/u_max e comparacao com a parabola analitica
    int x_mid = Nx / 2;
    double H = static_cast<double>(Ny);
    double soma_err2 = 0.0, soma_ref2 = 0.0;

    res.perfil_y.reserve(Ny);
    res.perfil_u_num.reserve(Ny);
    res.perfil_u_exato.reserve(Ny);

    for (int y = 0; y < Ny; ++y) {
        double y_norm = (y + 0.5) / H;
        size_t idx = static_cast<size_t>(y) * Nx + x_mid;
        double u_num_norm = u_old[idx] / cfg.u_max;
        double u_ex_norm  = 4.0 * y_norm * (1.0 - y_norm);

        res.perfil_y.push_back(y_norm);
        res.perfil_u_num.push_back(u_num_norm);
        res.perfil_u_exato.push_back(u_ex_norm);

        double diff = u_num_norm - u_ex_norm;
        soma_err2 += diff * diff;
        soma_ref2 += u_ex_norm * u_ex_norm;
    }

    res.erro_L2_analitico_pct = 100.0 * std::sqrt(soma_err2 / soma_ref2);
    res.u_centro_num = interpolarLinear(res.perfil_y, res.perfil_u_num, 0.5);

    std::cout << "  [DUTO OK] " << Nx << "x" << Ny << " tau=" << std::fixed << std::setprecision(4) << cfg.tau
              << " | iter=" << res.iteracoes_executadas
              << " | u_centro=" << std::setprecision(5) << res.u_centro_num
              << " | Erro L2 Analitico=" << std::scientific << std::setprecision(2) << res.erro_L2_analitico_pct << "%\n";
    return res;
}

LBM::AnaliseMalhaDuto LBM::calcularConvergenciaDuto(const std::vector<ResultadoDuto2D>& resultados) {
    AnaliseMalhaDuto amd;
    for (const auto& r : resultados) {
        if (r.cfg.grupo == "MALHA") {
            amd.Ny_lista.push_back(r.cfg.Ny);
            amd.erro_L2_pct.push_back(r.erro_L2_analitico_pct);
        }
    }
    amd.ordem_p.resize(amd.Ny_lista.size(), -1.0);
    for (size_t i = 1; i < amd.Ny_lista.size(); ++i) {
        if (amd.erro_L2_pct[i] > 1e-14 && amd.erro_L2_pct[i - 1] > 1e-14) {
            amd.ordem_p[i] = std::log(amd.erro_L2_pct[i - 1] / amd.erro_L2_pct[i]) / std::log(2.0);
        }
    }
    return amd;
}

// ============================================================================
// PERSISTENCIA AUTOMATICA EM CSV (CAPITULO 2)
// ============================================================================
void LBM::salvarCap2CSV(const std::string& prefixo, const std::vector<ResultadoDuto2D>& resultados) {
    std::ofstream f_res(prefixo + "_resumo.csv");
    std::ofstream f_prf(prefixo + "_perfis.csv");

    f_res << "Nx,Ny,Re,u_max,tau,nu,gx,iter,u_centro,erro_L2,grupo\n";
    for (size_t idx = 0; idx < resultados.size(); ++idx) {
        const auto& r = resultados[idx];
        f_res << r.cfg.Nx << "," << r.cfg.Ny << "," << r.cfg.Re << "," << r.cfg.u_max << ","
              << r.cfg.tau << "," << r.cfg.nu << "," << std::setprecision(12) << r.cfg.gx << ","
              << r.iteracoes_executadas << "," << r.u_centro_num << "," << r.erro_L2_analitico_pct << ","
              << r.cfg.grupo << "\n";

        for (size_t j = 0; j < r.perfil_y.size(); ++j) {
            f_prf << idx << "," << std::setprecision(10) << r.perfil_y[j] << "," << r.perfil_u_num[j] << "\n";
        }
    }
}

std::vector<LBM::ResultadoDuto2D> LBM::carregarCap2CSV(const std::string& prefixo) {
    std::vector<ResultadoDuto2D> resultados;
    std::ifstream f_res(prefixo + "_resumo.csv");
    if (!f_res.is_open()) return resultados;

    std::string linha;
    std::getline(f_res, linha);
    while (std::getline(f_res, linha)) {
        if (linha.empty()) continue;
        std::stringstream ss(linha);
        std::string item;
        std::vector<std::string> cols;
        while (std::getline(ss, item, ',')) cols.push_back(item);
        if (cols.size() < 11) continue;

        ResultadoDuto2D r{};
        r.cfg.Nx = std::stoi(cols[0]);
        r.cfg.Ny = std::stoi(cols[1]);
        r.cfg.Re = std::stod(cols[2]);
        r.cfg.u_max = std::stod(cols[3]);
        r.cfg.tau = std::stod(cols[4]);
        r.cfg.nu = std::stod(cols[5]);
        r.cfg.gx = std::stod(cols[6]);
        r.iteracoes_executadas = std::stoi(cols[7]);
        r.u_centro_num = std::stod(cols[8]);
        r.erro_L2_analitico_pct = std::stod(cols[9]);
        r.cfg.grupo = cols[10];
        resultados.push_back(r);
    }

    std::ifstream f_prf(prefixo + "_perfis.csv");
    while (std::getline(f_prf, linha)) {
        if (linha.empty()) continue;
        std::stringstream ss(linha);
        std::string s_id, s_y, s_u;
        std::getline(ss, s_id, ','); std::getline(ss, s_y, ','); std::getline(ss, s_u, ',');
        size_t id = std::stoul(s_id);
        if (id < resultados.size()) {
            resultados[id].perfil_y.push_back(std::stod(s_y));
            resultados[id].perfil_u_num.push_back(std::stod(s_u));
        }
    }
    return resultados;
}

// ============================================================================
// CAPITULO 3: FRONTEIRA IMERSA 2D (IBM-LBM - CILINDRO CIRCULAR ESTACIONARIO)
// ============================================================================
static inline double deltaPeskin4(double r) {
    double ar = std::abs(r);
    if (ar >= 2.0) return 0.0;
    if (ar >= 1.0) return 0.125 * (5.0 - 2.0 * ar - std::sqrt(-7.0 + 12.0 * ar - 4.0 * ar * ar));
    return 0.125 * (3.0 - 2.0 * ar + std::sqrt(1.0 + 4.0 * ar - 4.0 * ar * ar));
}

LBM::ConfigIBM2D LBM::configurarIBM(int Nx, int Ny, double xc, double yc, double D, double Re, double u_inf, int max_iter, bool exportar_vtk, const std::string& arquivo_vtk) {
    ConfigIBM2D cfg{};
    cfg.Nx = Nx;
    cfg.Ny = Ny;
    cfg.xc = xc;
    cfg.yc = yc;
    cfg.D = D;
    cfg.Re = Re;
    cfg.u_inf = u_inf;
    cfg.nu = (u_inf * D) / Re;
    cfg.tau = 3.0 * cfg.nu + 0.5;
    cfg.max_iter = max_iter;
    cfg.exportar_vtk = exportar_vtk;
    cfg.arquivo_vtk = arquivo_vtk;
    return cfg;
}

LBM::ResultadoIBM2D LBM::simularCilindroIBM(const ConfigIBM2D& cfg) {
    ResultadoIBM2D res{};
    res.cfg = cfg;
    res.Lw_sobre_D = -1.0;
    res.Strouhal = -1.0;

    const int Nx = cfg.Nx;
    const int Ny = cfg.Ny;
    const size_t total_nos = static_cast<size_t>(Nx) * Ny;

    const int cx[9]  = {0, 1, 0, -1, 0, 1, -1, -1, 1};
    const int cy[9]  = {0, 0, 1, 0, -1, 1, 1, -1, -1};
    const int opp[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};
    const double w[9] = {4.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0};

    // Marcadores Lagrangianos ao redor do cilindro (espacamento ds ~ 0.98 dx)
    const double PI = 3.14159265358979323846;
    const int M = static_cast<int>(std::round(PI * cfg.D));
    const double ds = (PI * cfg.D) / M;
    std::vector<double> Xk(M), Yk(M);
    for (int k = 0; k < M; ++k) {
        double theta = (2.0 * PI * k) / M;
        Xk[k] = cfg.xc + 0.5 * cfg.D * std::cos(theta);
        Yk[k] = cfg.yc + 0.5 * cfg.D * std::sin(theta);
    }

    // Layout SoA
    std::vector<double> f(total_nos * 9, 0.0);
    std::vector<double> f_new(total_nos * 9, 0.0);
    std::vector<double> rho_arr(total_nos, 1.0);
    std::vector<double> ux_arr(total_nos, cfg.u_inf);
    std::vector<double> uy_arr(total_nos, 0.0);
    std::vector<double> fx_arr(total_nos, 0.0);
    std::vector<double> fy_arr(total_nos, 0.0);

    // Inicializacao com escoamento uniforme U_inf (pequena perturbacao para disparar von Karman em Re=100)
    for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
            size_t idx = static_cast<size_t>(y) * Nx + x;
            double uy0 = (cfg.Re > 60.0) ? 0.01 * cfg.u_inf * std::sin(2.0 * PI * y / Ny) : 0.0;
            ux_arr[idx] = cfg.u_inf;
            uy_arr[idx] = uy0;
            double u2 = cfg.u_inf * cfg.u_inf + uy0 * uy0;
            for (int q = 0; q < 9; ++q) {
                double cu = cx[q] * cfg.u_inf + cy[q] * uy0;
                f[q * total_nos + idx] = w[q] * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u2);
            }
        }
    }

    const double omega = 1.0 / cfg.tau;
    const double coef_guo = 1.0 - 0.5 * omega;
    const int n_mdf = 4; // Sub-iteracoes Multi-Direct Forcing (Wu & Shu, 2009)
    const int sample_interval = 50;

    for (int iter = 1; iter <= cfg.max_iter; ++iter) {
        // 1. Calculo das grandezas macroscopicas nao-forcadas
        for (size_t idx = 0; idx < total_nos; ++idx) {
            double fq[9];
            for (int q = 0; q < 9; ++q) fq[q] = f[q * total_nos + idx];
            double rho = fq[0] + fq[1] + fq[2] + fq[3] + fq[4] + fq[5] + fq[6] + fq[7] + fq[8];
            rho_arr[idx] = rho;
            ux_arr[idx]  = (fq[1] + fq[5] + fq[8] - (fq[3] + fq[6] + fq[7])) / rho;
            uy_arr[idx]  = (fq[2] + fq[5] + fq[6] - (fq[4] + fq[7] + fq[8])) / rho;
            fx_arr[idx]  = 0.0;
            fy_arr[idx]  = 0.0;
        }

        // 2. Multi-Direct Forcing IBM (Interpolacao -> Forca Lagrangiana -> Espalhamento)
        double Fx_total_cil = 0.0, Fy_total_cil = 0.0;
        for (int s = 0; s < n_mdf; ++s) {
            for (int k = 0; k < M; ++k) {
                int i_min = std::max(0, static_cast<int>(std::floor(Xk[k] - 2.0)));
                int i_max = std::min(Nx - 1, static_cast<int>(std::ceil(Xk[k] + 2.0)));
                int j_min = std::max(0, static_cast<int>(std::floor(Yk[k] - 2.0)));
                int j_max = std::min(Ny - 1, static_cast<int>(std::ceil(Yk[k] + 2.0)));

                double Uk = 0.0, Vk = 0.0;
                for (int j = j_min; j <= j_max; ++j) {
                    double wy = deltaPeskin4(Yk[k] - j);
                    if (wy == 0.0) continue;
                    for (int i = i_min; i <= i_max; ++i) {
                        double wx = deltaPeskin4(Xk[k] - i);
                        if (wx == 0.0) continue;
                        size_t idx = static_cast<size_t>(j) * Nx + i;
                        double w_ij = wx * wy;
                        Uk += ux_arr[idx] * w_ij;
                        Vk += uy_arr[idx] * w_ij;
                    }
                }

                // Cilindro estacionario (U_desejado = 0, V_desejado = 0)
                double Fxk = -1.0 * Uk;
                double Fyk = -1.0 * Vk;

                Fx_total_cil += (-Fxk) * ds; // Forca exercida pelo fluido sobre o cilindro
                Fy_total_cil += (-Fyk) * ds;

                for (int j = j_min; j <= j_max; ++j) {
                    double wy = deltaPeskin4(Yk[k] - j);
                    if (wy == 0.0) continue;
                    for (int i = i_min; i <= i_max; ++i) {
                        double wx = deltaPeskin4(Xk[k] - i);
                        if (wx == 0.0) continue;
                        size_t idx = static_cast<size_t>(j) * Nx + i;
                        double w_ij = wx * wy * ds;
                        fx_arr[idx] += Fxk * w_ij;
                        fy_arr[idx] += Fyk * w_ij;
                        ux_arr[idx] += 0.5 * Fxk * w_ij / rho_arr[idx];
                        uy_arr[idx] += 0.5 * Fyk * w_ij / rho_arr[idx];
                    }
                }
            }
        }

        // 3. Colisao BGK + Termo Fonte de Guo + Streaming
        for (int y = 0; y < Ny; ++y) {
            for (int x = 0; x < Nx; ++x) {
                size_t idx = static_cast<size_t>(y) * Nx + x;
                double rho = rho_arr[idx];
                double ux = ux_arr[idx];
                double uy = uy_arr[idx];
                double Fx = fx_arr[idx];
                double Fy = fy_arr[idx];
                double u2 = ux * ux + uy * uy;

                for (int q = 0; q < 9; ++q) {
                    double cu = cx[q] * ux + cy[q] * uy;
                    double feq = w[q] * rho * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u2);
                    double Sq = coef_guo * w[q] * ((3.0 * (cx[q] - ux) + 9.0 * cu * cx[q]) * Fx
                                                 + (3.0 * (cy[q] - uy) + 9.0 * cu * cy[q]) * Fy);
                    double f_post = f[q * total_nos + idx] - omega * (f[q * total_nos + idx] - feq) + Sq;

                    int xn = x + cx[q];
                    int yn = y + cy[q];

// Paredes superior e inferior: Free-Slip (reflexao especular)
if (yn < 0 || yn >= Ny) {
int q_spec = (q == 2) ? 4 : ((q == 4) ? 2 : ((q == 5) ? 8 : ((q == 8) ? 5 : ((q == 6) ? 7 : 6))));
int xs = std::min(Nx - 1, std::max(0, x + cx[q_spec]));
f_new[q_spec * total_nos + (static_cast<size_t>(y) * Nx + xs)] = f_post;
} else if (xn >= 0 && xn < Nx) {
f_new[q * total_nos + (static_cast<size_t>(yn) * Nx + xn)] = f_post;
}
}
}
}
f.swap(f_new);

        // 4. Condicoes de contorno de Zou & He na Entrada (x=0) e Saida (x=Nx-1)
        for (int y = 0; y < Ny; ++y) {
            // Entrada x=0: u = U_inf, v = 0
            size_t in_idx = static_cast<size_t>(y) * Nx;
            double f0 = f[0 * total_nos + in_idx], f2 = f[2 * total_nos + in_idx], f4 = f[4 * total_nos + in_idx];
            double f3 = f[3 * total_nos + in_idx], f6 = f[6 * total_nos + in_idx], f7 = f[7 * total_nos + in_idx];
            double rho_in = (f0 + f2 + f4 + 2.0 * (f3 + f6 + f7)) / (1.0 - cfg.u_inf);
            f[1 * total_nos + in_idx] = f3 + (2.0 / 3.0) * rho_in * cfg.u_inf;
            f[5 * total_nos + in_idx] = f7 - 0.5 * (f2 - f4) + (1.0 / 6.0) * rho_in * cfg.u_inf;
            f[8 * total_nos + in_idx] = f6 + 0.5 * (f2 - f4) + (1.0 / 6.0) * rho_in * cfg.u_inf;

            // Saida x=Nx-1: rho_out = 1.0
            size_t out_idx = static_cast<size_t>(y) * Nx + (Nx - 1);
            double of0 = f[0 * total_nos + out_idx], of2 = f[2 * total_nos + out_idx], of4 = f[4 * total_nos + out_idx];
            double of1 = f[1 * total_nos + out_idx], of5 = f[5 * total_nos + out_idx], of8 = f[8 * total_nos + out_idx];
            double u_out = -1.0 + (of0 + of2 + of4 + 2.0 * (of1 + of5 + of8));
            f[3 * total_nos + out_idx] = of1 - (2.0 / 3.0) * u_out;
            f[7 * total_nos + out_idx] = of5 + 0.5 * (of2 - of4) - (1.0 / 6.0) * u_out;
            f[6 * total_nos + out_idx] = of8 - 0.5 * (of2 - of4) - (1.0 / 6.0) * u_out;
        }

        if (iter % sample_interval == 0) {
            double dyn_p = 0.5 * 1.0 * cfg.u_inf * cfg.u_inf * cfg.D;
            res.hist_tempo.push_back(iter * cfg.u_inf / cfg.D);
            res.hist_Cd.push_back(Fx_total_cil / dyn_p);
            res.hist_Cl.push_back(Fy_total_cil / dyn_p);
            res.iteracoes_executadas = iter;
        }
    }

    // Pos-processamento na segunda metade da simulacao (regime desenvolvido)
    size_t n_tot = res.hist_Cd.size();
    size_t n_ini = n_tot / 2;
    double sum_cd = 0.0, sum_cl2 = 0.0;
    for (size_t i = n_ini; i < n_tot; ++i) {
        sum_cd += res.hist_Cd[i];
        sum_cl2 += res.hist_Cl[i] * res.hist_Cl[i];
    }
    res.Cd_medio = sum_cd / (n_tot - n_ini);
    res.Cl_rms   = std::sqrt(sum_cl2 / (n_tot - n_ini));

    if (cfg.Re <= 50.0) {
        // Medicao do comprimento de recirculacao Lw/D atras do cilindro (onde ux volta a > 0)
        int yc_int = static_cast<int>(std::round(cfg.yc));
        int x_start = static_cast<int>(std::round(cfg.xc + 0.5 * cfg.D)) + 1;
        for (int x = x_start; x < Nx - 5; ++x) {
            size_t idx = static_cast<size_t>(yc_int) * Nx + x;
            if (ux_arr[idx] > 0.0) {
                double x_stag = x - ux_arr[idx] / (ux_arr[idx] - ux_arr[idx - 1]);
                res.Lw_sobre_D = (x_stag - (cfg.xc + 0.5 * cfg.D)) / cfg.D;
                break;
            }
        }
    } else {
        // Calculo do numero de Strouhal St = f * D / U_inf via cruzamentos ascendentes por zero de Cl(t)
        std::vector<double> t_zeros;


for (size_t i = n_ini + 1; i < n_tot; ++i) {
if (res.hist_Cl[i - 1] < 0.0 && res.hist_Cl[i] >= 0.0) {
double frac = -res.hist_Cl[i - 1] / (res.hist_Cl[i] - res.hist_Cl[i - 1]);
t_zeros.push_back(res.hist_tempo[i - 1] + frac * (res.hist_tempo[i] - res.hist_tempo[i - 1]));
}
}
if (t_zeros.size() >= 2) {
double periodo_adim = (t_zeros.back() - t_zeros.front()) / (t_zeros.size() - 1);
res.Strouhal = 1.0 / periodo_adim;
}
}
if (cfg.exportar_vtk && !cfg.arquivo_vtk.empty()) {
std::ofstream vtk(cfg.arquivo_vtk);
vtk << "# vtk DataFile Version 3.0\nCilindro 2D IBM-LBM\nASCII\nDATASET STRUCTURED_POINTS\n";
vtk << "DIMENSIONS " << Nx << " " << Ny << " 1\nORIGIN 0.0 0.0 0.0\nSPACING 1.0 1.0 1.0\n";
vtk << "POINT_DATA " << total_nos << "\nVECTORS velocidade float\n";
for (size_t idx = 0; idx < total_nos; ++idx) {
vtk << (ux_arr[idx] / cfg.u_inf) << " " << (uy_arr[idx] / cfg.u_inf) << " 0.0\n";
}
vtk << "SCALARS vorticidade float 1\nLOOKUP_TABLE default\n";
for (int y = 0; y < Ny; ++y) {
for (int x = 0; x < Nx; ++x) {
int xp = std::min(Nx - 1, x + 1), xm = std::max(0, x - 1);
int yp = std::min(Ny - 1, y + 1), ym = std::max(0, y - 1);
double dvdx = (uy_arr[y * Nx + xp] - uy_arr[y * Nx + xm]) / (xp - xm);
double dudy = (ux_arr[yp * Nx + x] - ux_arr[ym * Nx + x]) / (yp - ym);
vtk << (dvdx - dudy) * (cfg.D / cfg.u_inf) << "\n";
}
}
vtk.close();
}
std::cout << "  [IBM OK] Re=" << std::fixed << std::setprecision(0) << cfg.Re
<< " | Cd=" << std::setprecision(3) << res.Cd_medio
<< " | Cl_rms=" << res.Cl_rms;
if (res.Lw_sobre_D > 0) std::cout << " | Lw/D=" << std::setprecision(2) << res.Lw_sobre_D;
if (res.Strouhal > 0)   std::cout << " | St=" << std::setprecision(3) << res.Strouhal;
std::cout << "\n";
return res;
}

// ============================================================================
// PERSISTENCIA AUTOMATICA EM CSV (CAPITULO 3)
// ============================================================================
void LBM::salvarCap3CSV(const std::string& prefixo, const std::vector<ResultadoIBM2D>& resultados) {
    std::ofstream f_res(prefixo + "_resumo.csv");
    std::ofstream f_hist(prefixo + "_historico.csv");

    f_res << "Nx,Ny,xc,yc,D,Re,u_inf,tau,iter,Cd,Cl_rms,Lw_D,St\n";
    for (size_t idx = 0; idx < resultados.size(); ++idx) {
        const auto& r = resultados[idx];
        f_res << r.cfg.Nx << "," << r.cfg.Ny << "," << r.cfg.xc << "," << r.cfg.yc << ","
              << r.cfg.D << "," << r.cfg.Re << "," << r.cfg.u_inf << "," << r.cfg.tau << ","
              << r.iteracoes_executadas << "," << std::setprecision(10) << r.Cd_medio << ","
              << r.Cl_rms << "," << r.Lw_sobre_D << "," << r.Strouhal << "\n";

        for (size_t j = 0; j < r.hist_tempo.size(); ++j) {
            f_hist << idx << "," << std::setprecision(8) << r.hist_tempo[j] << ","
                   << r.hist_Cd[j] << "," << r.hist_Cl[j] << "\n";
        }
    }
}

std::vector<LBM::ResultadoIBM2D> LBM::carregarCap3CSV(const std::string& prefixo) {
    std::vector<ResultadoIBM2D> resultados;
    std::ifstream f_res(prefixo + "_resumo.csv");
    if (!f_res.is_open()) return resultados;

    std::string linha;
    std::getline(f_res, linha);
    while (std::getline(f_res, linha)) {
        if (linha.empty()) continue;
        std::stringstream ss(linha);
        std::string item;
        std::vector<double> v;
        while (std::getline(ss, item, ',')) v.push_back(std::stod(item));
        if (v.size() < 13) continue;

        ResultadoIBM2D r{};
        r.cfg.Nx = static_cast<int>(v[0]);
        r.cfg.Ny = static_cast<int>(v[1]);
        r.cfg.xc = v[2];
        r.cfg.yc = v[3];
        r.cfg.D = v[4];
        r.cfg.Re = v[5];
        r.cfg.u_inf = v[6];
        r.cfg.tau = v[7];
        r.cfg.nu = (r.cfg.tau - 0.5) / 3.0;
        r.iteracoes_executadas = static_cast<int>(v[8]);
        r.Cd_medio = v[9];
        r.Cl_rms = v[10];
        r.Lw_sobre_D = v[11];
        r.Strouhal = v[12];
        resultados.push_back(r);
    }

    std::ifstream f_hist(prefixo + "_historico.csv");
    while (std::getline(f_hist, linha)) {
        if (linha.empty()) continue;
        std::stringstream ss(linha);
        std::string s_id, s_t, s_cd, s_cl;
        std::getline(ss, s_id, ','); std::getline(ss, s_t, ',');
        std::getline(ss, s_cd, ','); std::getline(ss, s_cl, ',');
        size_t id = std::stoul(s_id);
        if (id < resultados.size()) {
            resultados[id].hist_tempo.push_back(std::stod(s_t));
            resultados[id].hist_Cd.push_back(std::stod(s_cd));
            resultados[id].hist_Cl.push_back(std::stod(s_cl));
        }
    }
    return resultados;
}