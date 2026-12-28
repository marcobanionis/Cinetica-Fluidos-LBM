#ifndef RELATORIO_H
#define RELATORIO_H

#include <string>
#include <vector>
#include "LBM.h"

class ReportGeneratorLBM {
public:
    static void generatePDF(
        const std::string& baseFilename,
        const std::vector<LBM::ResultadoSimulacao>& resultadosCavity,
        const LBM::AnaliseMalha& analiseMalha,
        const std::vector<LBM::ResultadoDuto2D>& resultadosDuto,
        const LBM::AnaliseMalhaDuto& analiseDuto,
        const std::vector<LBM::ResultadoIBM2D>& resultadosIBM
    );
};

#endif