#ifndef LBM_H
#define LBM_H

#include <vector>
#include <string>

class LBM {
public:
    enum class TipoTampa {
        IMPULSIVA,
        ACELERADA
    };

    struct ConfigD2Q9 {
        int Nx;
        int Ny;
        double Re;
        double u_lid;
        double tau;
        double nu;
        TipoTampa tipo_tampa;
        int passos_rampa;
        int max_iter;
        double tol;
    };

    struct DadosGhia {
        std::vector<double> y;
        std::vector<double> u;
        std::vector<double> x;
        std::vector<double> v;
    };

    struct ResultadoSimulacao {
        std::string nome_caso;
        ConfigD2Q9 cfg;
        bool estavel;
        int iteracoes_executadas;
        double residuo_final;
        double erro_L2_ghia_u; // Erro relativo L2 (%) vs Ghia (quando disponivel)
        double u_centro;       // Velocidade u no centro geometrico (0.5, 0.5) para erro de malha
        std::vector<double> perfil_y; // Coordenadas normalizadas y/L [0..1]
        std::vector<double> perfil_u; // Velocidade adimensional u/U_lid em x=0.5
        std::vector<double> perfil_x; // Coordenadas normalizadas x/L [0..1]
        std::vector<double> perfil_v; // Velocidade adimensional v/U_lid em y=0.5
        std::vector<int> hist_iter;
        std::vector<double> hist_residuo;
    };

    static ConfigD2Q9 configurarCavity(int Nx, int Ny, double Re, double u_lid, TipoTampa tipo, double tempos_rampa, int max_iter, double tol);
    static ResultadoSimulacao simularLidDrivenCavity(const ConfigD2Q9& cfg);
    static DadosGhia obterDadosGhia(double Re);
};

#endif // LBM_H