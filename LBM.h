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
        bool exportar_vtk;
        std::string arquivo_vtk;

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

    struct AnaliseMalha {
    std::vector<int> N_lista;
    std::vector<double> u_centro_lista;
    std::vector<double> erro_relativo_pct; // e_k = |(u_2N - u_N)/u_2N| * 100
    std::vector<double> ordem_p;           // p = ln((u_2N - u_N)/(u_4N - u_2N)) / ln(2)
    };

    static ConfigD2Q9 configurarCavity(int Nx, int Ny, double Re, double u_lid, TipoTampa tipo, double tempos_rampa, int max_iter, double tol, bool exportar_vtk = false, const std::string& arquivo_vtk = "");
    static AnaliseMalha calcularConvergenciaMalha(const std::vector<ResultadoSimulacao>& resultados);
    static ResultadoSimulacao simularLidDrivenCavity(const ConfigD2Q9& cfg);
    static DadosGhia obterDadosGhia(double Re);

    // --- PERSISTENCIA AUTOMATICA EM CSV (CAPITULO 1) ---
    static void salvarCap1CSV(const std::string& prefixo, const std::vector<ResultadoSimulacao>& resultados);
    static std::vector<ResultadoSimulacao> carregarCap1CSV(const std::string& prefixo);

    // --- ESTRUTURAS E METODOS DO CAPITULO 2: ESCOAMENTO EM DUTO 2D (POISEUILLE) ---
    struct ConfigDuto2D {
        int Nx;
        int Ny;
        double Re;
        double u_max;
        double tau;
        double nu;
        double gx;          // Aceleracao de corpo uniforme (Guo et al., 2002)
        int max_iter;
        double tol;
        std::string grupo;  // "MALHA" (refinamento Ny) ou "TAU" (efeito do tempo de relaxacao)
    };

    struct ResultadoDuto2D {
        ConfigDuto2D cfg;
        int iteracoes_executadas;
        double residuo_final;
        double u_centro_num;
        double erro_L2_analitico_pct;
        std::vector<double> perfil_y;
        std::vector<double> perfil_u_num;
        std::vector<double> perfil_u_exato;
    };

    struct AnaliseMalhaDuto {
        std::vector<int> Ny_lista;
        std::vector<double> erro_L2_pct;
        std::vector<double> ordem_p;
    };

    static ConfigDuto2D configurarDuto(int Nx, int Ny, double Re, double u_max, double tau, int max_iter, double tol, const std::string& grupo);
    static ResultadoDuto2D simularDutoPoiseuille(const ConfigDuto2D& cfg);
    static AnaliseMalhaDuto calcularConvergenciaDuto(const std::vector<ResultadoDuto2D>& resultados);

    // --- PERSISTENCIA AUTOMATICA EM CSV (CAPITULO 2) ---
    static void salvarCap2CSV(const std::string& prefixo, const std::vector<ResultadoDuto2D>& resultados);
    static std::vector<ResultadoDuto2D> carregarCap2CSV(const std::string& prefixo);

    // --- ESTRUTURAS E METODOS DO CAPITULO 3: FRONTEIRA IMERSA 2D (IBM-LBM) ---
    struct ConfigIBM2D {
        int Nx;
        int Ny;
        double xc;
        double yc;
        double D;
        double Re;
        double u_inf;
        double tau;
        double nu;
        int max_iter;
        bool exportar_vtk;
        std::string arquivo_vtk;
    };

    struct ResultadoIBM2D {
        ConfigIBM2D cfg;
        int iteracoes_executadas;
        double Cd_medio;
        double Cl_rms;
        double Lw_sobre_D;   // Comprimento adimensional da esteira estacionaria (Re <= 40)
        double Strouhal;     // Numero de Strouhal St = f*D/U_inf (Re = 100)
        std::vector<double> hist_tempo; // Tempo adimensional t* = t * U_inf / D
        std::vector<double> hist_Cd;
        std::vector<double> hist_Cl;
    };

    static ConfigIBM2D configurarIBM(int Nx, int Ny, double xc, double yc, double D, double Re, double u_inf, int max_iter, bool exportar_vtk = false, const std::string& arquivo_vtk = "");
    static ResultadoIBM2D simularCilindroIBM(const ConfigIBM2D& cfg);

    // --- PERSISTENCIA AUTOMATICA EM CSV (CAPITULO 3) ---
    
    static void salvarCap3CSV(const std::string& prefixo, const std::vector<ResultadoIBM2D>& resultados);
    static std::vector<ResultadoIBM2D> carregarCap3CSV(const std::string& prefixo);


};

#endif // LBM_H