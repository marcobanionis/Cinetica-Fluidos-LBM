#include <iostream>
#include <vector>
#include "LBM.h"
#include "relatorio.h"

int main() {
    // Mude para true para rodar todos os 42 experimentos (3 malhas x 2 tampas x 7 Reynolds)
    const bool rodar_bateria_completa = true;

    std::vector<int> malhas = rodar_bateria_completa ? std::vector<int>{100, 200, 400}
                                                     : std::vector<int>{100};
    std::vector<double> reynolds_list = rodar_bateria_completa
        ? std::vector<double>{100.0, 400.0, 1000.0, 3200.0, 5000.0, 7500.0, 10000.0}
        : std::vector<double>{100.0, 400.0};
    std::vector<LBM::TipoTampa> tampas = {LBM::TipoTampa::IMPULSIVA, LBM::TipoTampa::ACELERADA};

    std::vector<LBM::ResultadoSimulacao> resultadosCavity;
    std::cout << "=== INICIANDO SIMULACOES: LID-DRIVEN CAVITY 2D (D2Q9-BGK) ===\n";

    for (int N : malhas) {
        int max_iter = (N == 100) ? 40000 : ((N == 200) ? 80000 : 140000);
        for (LBM::TipoTampa tipo : tampas) {
            for (double Re : reynolds_list) {
                auto cfg = LBM::configurarCavity(N, N, Re, 0.1, tipo, 10.0, max_iter, 1e-6);
                resultadosCavity.push_back(LBM::simularLidDrivenCavity(cfg));
            }
        }
    }

    // Configuracao inicial dos Capitulos 2 e 3 (serao implementados nas proximas etapas)
    LBM::ResultadoSimulacao resDuto{};
    resDuto.cfg = LBM::configurarCavity(200, 50, 50.0, 0.05, LBM::TipoTampa::IMPULSIVA, 0.0, 20000, 1e-6);

    LBM::ResultadoSimulacao resIBM{};
    resIBM.cfg = LBM::configurarCavity(300, 100, 40.0, 0.05, LBM::TipoTampa::IMPULSIVA, 0.0, 20000, 1e-6);

    ReportGeneratorLBM::generatePDF("LBM", resultadosCavity, resDuto, resIBM);

    return 0;
}