#include <iostream>
#include <vector>
#include "LBM.h"
#include "relatorio.h"

int main() {
    // Chaves de controle independente por capitulo
    // (Deixe rodar_cap1 = true UMA vez para salvar dados/cap1_*.csv; depois use false para carregar em 0.001s)
    const bool rodar_cap1 = false;
    const bool rodar_cap2 = false;
    const bool rodar_cap3 = false;

    std::vector<LBM::ResultadoSimulacao> resultadosCavity;
    if (rodar_cap1) {
        std::vector<int> malhas = {100, 200, 400};
        const double Re_oficial = 400.0;
        std::cout << "=== CAPITULO 1: LID-DRIVEN CAVITY (Re=400, ESCALONAMENTO DIFUSIVO) ===\n";

        for (size_t i = 0; i < malhas.size(); ++i) {
            int N = malhas[i];
            int max_iter = (N == 100) ? 60000 : ((N == 200) ? 180000 : 550000);
            bool is_mais_fina = (i == malhas.size() - 1);

            auto cfg = LBM::configurarCavity(
                N, N, Re_oficial, 0.1, LBM::TipoTampa::ACELERADA, 10.0, max_iter, 1e-6,
                is_mais_fina, "dados/cavity_Re400_fina.vtk"
            );
            resultadosCavity.push_back(LBM::simularLidDrivenCavity(cfg));
        }
        LBM::salvarCap1CSV("dados/cap1", resultadosCavity);
    } else {
        std::cout << "=== CAPITULO 1: CARREGANDO RESULTADOS SALVOS EM dados/cap1_*.csv ===\n";
        resultadosCavity = LBM::carregarCap1CSV("dados/cap1");
    }

    LBM::AnaliseMalha analiseMalha = LBM::calcularConvergenciaMalha(resultadosCavity);

    // --- CAPITULO 2: ESCOAMENTO EM DUTO 2D (POISEUILLE - GUO FORCING + BOUNCE-BACK) ---
    std::vector<LBM::ResultadoDuto2D> resultadosDuto;
    if (rodar_cap2) {
        std::cout << "\n=== CAPITULO 2: ESCOAMENTO EM DUTO 2D (POISEUILLE) ===\n";
        const double Re_duto = 50.0;
        const double u_max_alvo = 0.05; // Ma = 0.0866 (regime rigorosamente incompressivel)

        // Bloco A: Estudo de refinamento de malha em Ny (25 -> 50 -> 100) com tau = 0.80 fixo
        std::vector<int> alturas_Ny = {25, 50, 100};
        for (int Ny : alturas_Ny) {
            auto cfg = LBM::configurarDuto(20, Ny, Re_duto, u_max_alvo, 0.80, 150000, 1e-9, "MALHA");
            resultadosDuto.push_back(LBM::simularDutoPoiseuille(cfg));
        }

        // Bloco B: Efeito do tempo de relaxacao tau e "tau magico" (0.5 + sqrt(3)/4 = 0.933013)
        std::vector<double> taus_teste = {0.65, 0.9330127, 1.25};
        for (double tau_val : taus_teste) {
            auto cfg = LBM::configurarDuto(20, 50, Re_duto, u_max_alvo, tau_val, 150000, 1e-9, "TAU");
            resultadosDuto.push_back(LBM::simularDutoPoiseuille(cfg));
        }

            LBM::salvarCap2CSV("dados/cap2", resultadosDuto);
    } else {
        std::cout << "\n=== CAPITULO 2: CARREGANDO RESULTADOS SALVOS EM dados/cap2_*.csv ===\n";
        resultadosDuto = LBM::carregarCap2CSV("dados/cap2");
    }

    LBM::AnaliseMalhaDuto analiseDuto = LBM::calcularConvergenciaDuto(resultadosDuto);

        // --- CAPITULO 3: FRONTEIRA IMERSA 2D (IBM-LBM - CILINDRO CIRCULAR) ---
    
    std::vector<LBM::ResultadoIBM2D> resultadosIBM;
    if (rodar_cap3) {
        std::cout << "\n=== CAPITULO 3: FRONTEIRA IMERSA 2D (IBM-LBM - CILINDRO) ===\n";
        resultadosIBM.push_back(LBM::simularCilindroIBM(LBM::configurarIBM(450, 200, 110.0, 100.0, 30.0, 20.0, 0.06, 30000)));
        resultadosIBM.push_back(LBM::simularCilindroIBM(LBM::configurarIBM(450, 200, 110.0, 100.0, 30.0, 40.0, 0.06, 35000)));
        resultadosIBM.push_back(LBM::simularCilindroIBM(LBM::configurarIBM(450, 200, 110.0, 100.0, 30.0, 100.0, 0.06, 65000, true, "dados/cilindro_Re100.vtk")));
        LBM::salvarCap3CSV("dados/cap3", resultadosIBM);
    } else {
        std::cout << "\n=== CAPITULO 3: CARREGANDO RESULTADOS SALVOS EM dados/cap3_*.csv ===\n";
        resultadosIBM = LBM::carregarCap3CSV("dados/cap3");
    }

    ReportGeneratorLBM::generatePDF("LBM", resultadosCavity, analiseMalha, resultadosDuto, analiseDuto, resultadosIBM);

    return 0;
}