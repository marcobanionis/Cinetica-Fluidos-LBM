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
        const LBM::ResultadoSimulacao& resDuto,
        const LBM::ResultadoSimulacao& resIBM
    );
};

#endif // RELATORIO_H