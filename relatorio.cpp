#include "relatorio.h"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>

void ReportGeneratorLBM::generatePDF(
    const std::string& baseFilename,
    const std::vector<LBM::ResultadoSimulacao>& resultadosCavity,
    const LBM::ResultadoSimulacao& resDuto,
    const LBM::ResultadoSimulacao& resIBM
) {
    std::string texFilename = baseFilename + ".tex";
    std::ofstream tex(texFilename);

    if (!tex.is_open()) {
        std::cerr << "Erro ao criar arquivo " << texFilename << "\n";
        return;
    }

    // Preambulo LaTeX limpo (com suporte completo a UTF-8, graficos e codigos)
    tex << R"TEX(\documentclass[11pt,a4paper]{report}
\usepackage[brazilian]{babel}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{amsmath,amssymb,bm}
\usepackage{graphicx}
\graphicspath{{/Users/marcobanionis/Documents/Pos_Graduacao/Recursos_LaTeX/}}
\usepackage{booktabs}
\usepackage{float}
\usepackage{geometry}
\geometry{left=2.5cm, right=2.5cm, top=2.5cm, bottom=2.5cm}
\usepackage{pgfplots}
\pgfplotsset{compat=1.18}
\usepackage[colorlinks=true, allcolors=black]{hyperref}

\begin{document}

\begin{titlepage}
    \centering
    
    % --- CABEÇALHO COM OS 2 LOGOS ALINHADOS ---
    \noindent
    \begin{minipage}[c]{0.45\textwidth}
        \raggedright
        \includegraphics[height=2.2cm, keepaspectratio]{logo_instituicao.png}
    \end{minipage}
    \hfill
    \begin{minipage}[c]{0.45\textwidth}
        \raggedleft
        \includegraphics[height=2.2cm, keepaspectratio]{logo_capes.png}
    \end{minipage}
    
    \vspace{1.0cm}
    
    % --- IDENTIFICAÇÃO INSTITUCIONAL ---
    {\LARGE \textbf{PONTIFÍCIA UNIVERSIDADE CATÓLICA DO PARANÁ}\par}\vspace{2.5cm}
    {\normalsize Programa de Pós-Graduação em Engenharia Mecânica (Mestrado)}\\[2.5cm]
    
    % --- DISCIPLINA E TÍTULO DO RELATÓRIO ---
    {\large Disciplina: Métodos Cinéticos em Mecânica dos Fluidos}\\[0.5cm]
    {\LARGE \textbf{Simulações LBM}\par}\vspace{2.5cm}
    
    % --- DADOS DO DISCENTE E DOCENTE ---
    \begin{flushright}
    \begin{minipage}{0.52\textwidth}
        \textbf{Aluno:} Marco Aurélio Banionis \\
        \textbf{Matrícula:} 40142637 \\
        \textbf{Professor:} Prof. Dr. Paulo César Philippi
    \end{minipage}
\end{flushright}
    
    \vfill
    
    % --- LOCAL E ANO ---
    {\normalsize Curitiba -- PR \\ 2026}
\end{titlepage}

\pagenumbering{roman}
\tableofcontents
\newpage
\pagenumbering{arabic}

% ================================================================================================================
% CAPITULO 1: LID-DRIVEN CAVITY (2D)
% ================================================================================================================
\chapter{Simulação 2D: \textit{Lid-Driven Cavity} (BGK e \textit{Bounce-Back})}

\section{Formulação D2Q9-BGK Numérica e Half-way Bounceback}

\section{Formulação D2Q9-BGK e \textit{Half-Way Bounce-Back}}
A evolução das funções de distribuição de partículas $f_q(\mathbf{x}, t)$ na rede bidimensional D2Q9 ($q = 0, \dots, 8$) com operador de colisão BGK (\textit{Bhatnagar-Gross-Krook}) é dada por:
\[
f_q(\mathbf{x} + \mathbf{c}_q \Delta t, t + \Delta t) = f_q(\mathbf{x}, t) - \frac{1}{\tau}\left[f_q(\mathbf{x}, t) - f_q^{\text{eq}}(\rho, \mathbf{u})\right]
\]
onde a viscosidade cinemática na rede relaciona-se ao tempo de relaxamento por $\nu = c_s^2(\tau - 0{,}5)$ com $c_s^2 = 1/3$. Nas fronteiras sólidas aplica-se o esquema \textit{Half-Way Bounce-Back}, e na tampa móvel superior ($y = L$) adiciona-se o termo de transferência de momento $6 w_q \rho (\mathbf{c}_q \cdot \mathbf{u}_{\text{tampa}})$. Para avaliar o efeito acústico inicial da partida, testaram-se duas condições de tampa: \textbf{impulsiva} ($u_{\text{tampa}}(t) = U_0$) e \textbf{acelerada linearmente} ($u_{\text{tampa}}(t) = U_0 \min(1, t / T_{\text{rampa}})$ com $T_{\text{rampa}} = 10\,L/U_0$).

\section{Perguntas 1: Matriz de Experimentos, Estabilidade e Erro de Malha}
\begin{table}[H]
\centering
\resizebox{\textwidth}{!}{%
\begin{tabular}{c c c c c c c c}
\toprule
\textbf{Malha} & \textbf{Tampa} & \textbf{$Re$} & \textbf{$\tau$} & \textbf{Status} & \textbf{Itera\c{c}\~{o}es} & \textbf{$u(0{,}5;\,0{,}5)/U_0$} & \textbf{Erro $L_2$ Ghia (\%)} \\
\midrule
)TEX";

    for (const auto& r : resultadosCavity) {
        tex << "$" << r.cfg.Nx << " \\times " << r.cfg.Ny << "$ & "
            << (r.cfg.tipo_tampa == LBM::TipoTampa::IMPULSIVA ? "Impulsiva" : "Acelerada") << " & "
            << std::fixed << std::setprecision(0) << r.cfg.Re << " & "
            << std::setprecision(4) << r.cfg.tau << " & ";
        if (!r.estavel) {
            tex << "\\textbf{Inst\\'{a}vel} & " << r.iteracoes_executadas << " & --- & --- \\\\\n";
        } else {
            tex << "Convergiu & " << r.iteracoes_executadas << " & "
                << std::setprecision(5) << r.u_centro << " & ";
            if (r.erro_L2_ghia_u >= 0.0)
                tex << std::setprecision(2) << r.erro_L2_ghia_u << "\\% \\\\\n";
            else
                tex << "--- \\\\\n";
        }
    }

        tex << R"TEX(\bottomrule
\end{tabular}}
\caption{Resumo dos casos simulados na cavidade 2D, estabilidade BGK, velocidade no ponto central $(0{,}5;\,0{,}5)$ e erro $L_2$ em rela\c{c}\~{a}o a Ghia et al. (1982).}
\end{table}

\section{Pergunta 1}

Pesquisa sobre os artigos envolvendo a lid-driven cavity simulation (relação número vs. ano e métodos utlizados).

What is currently being done in lid-driven cavity simulations?

How does the choice of lid velocity and Mach number affect compressibility errors in lattice Boltzmann lid-driven cavity simulations?

\section{Pergunta 2}
\textbf{Como inserir o a aceleração na tampa?}

\section{Pergunta 3}
\textbf{Refinamento de malha e cálculo de erro.}

\section{Pergunta 4}
\textbf{Estudo da convergência.}

\section{Validação dos Perfis Centrais com Ghia et al. (1982)}
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=13cm, height=6.5cm,
    xlabel={Velocidade Adimensional $u / U_{\text{lid}}$},
    ylabel={Posi\c{c}\~{a}o Vertical Normalizada $y / L$},
    title={Valida\c{c}\~{a}o do Perfil Vertical Central $u(0{,}5;\,y)$ contra Ghia et al. (1982)},
    grid=major, xmin=-0.5, xmax=1.05, ymin=0, ymax=1,
    legend pos=south east, legend style={font=\footnotesize}
]
)TEX";

    // Plota pontos de Ghia para Re=100 e Re=400 e as curvas LBM correspondentes
    LBM::DadosGhia g100 = LBM::obterDadosGhia(100.0);
    tex << "\\addplot[only marks, mark=square*, black, mark size=2pt] coordinates {\n";
    for (size_t i = 0; i < g100.y.size(); ++i) tex << "(" << g100.u[i] << "," << g100.y[i] << ") ";
    tex << "};\n\\addlegendentry{Ghia et al. (1982) -- $Re = 100$}\n";

    LBM::DadosGhia g400 = LBM::obterDadosGhia(400.0);
    tex << "\\addplot[only marks, mark=triangle*, red, mark size=2.3pt] coordinates {\n";
    for (size_t i = 0; i < g400.y.size(); ++i) tex << "(" << g400.u[i] << "," << g400.y[i] << ") ";
    tex << "};\n\\addlegendentry{Ghia et al. (1982) -- $Re = 400$}\n";

    for (const auto& r : resultadosCavity) {
        if (r.estavel && r.cfg.tipo_tampa == LBM::TipoTampa::IMPULSIVA &&
            (std::abs(r.cfg.Re - 100.0) < 1e-3 || std::abs(r.cfg.Re - 400.0) < 1e-3)) {
            std::string cor = (std::abs(r.cfg.Re - 100.0) < 1e-3) ? "blue" : "red!80!black";
            tex << "\\addplot[thick, " << cor << "] coordinates {\n";
            for (size_t i = 0; i < r.perfil_y.size(); ++i)
                tex << "(" << std::fixed << std::setprecision(5) << r.perfil_u[i] << "," << r.perfil_y[i] << ") ";
            tex << "};\n\\addlegendentry{LBM (" << r.cfg.Nx << "$\\times$" << r.cfg.Ny << ", $Re=" << static_cast<int>(r.cfg.Re) << "$)}\n";
        }
    }

    tex << R"TEX(\end{axis}
\end{tikzpicture}
\caption{Comparação entre os perfis de velocidade horizontal obtidos via LBM-BGK-\textit{Bounce-Back} e os dados de referência de Ghia et al. (1982).}
\end{figure}

\section{Efeito da Aceleração da Tampa na Convergência}
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{semilogyaxis}[
    width=13cm, height=6.0cm,
    xlabel={Itera\c{c}\~{o}es na Rede},
    ylabel={Res\'{\i}duo Relativo $\|\Delta \mathbf{u}\|_2 / \|\mathbf{u}\|_2$},
    title={Hist\'{o}rico de Converg\^{e}ncia: Tampa Impulsiva vs. Tampa Acelerada ($Re = 100$)},
    grid=major, legend pos=north east, legend style={font=\footnotesize}
]
)TEX";

    for (const auto& r : resultadosCavity) {
        if (r.estavel && std::abs(r.cfg.Re - 100.0) < 1e-3 && r.cfg.Nx == 100) {
            bool imp = (r.cfg.tipo_tampa == LBM::TipoTampa::IMPULSIVA);
            tex << "\\addplot[thick, " << (imp ? "blue" : "teal") << "] coordinates {\n";
            for (size_t i = 0; i < r.hist_iter.size(); ++i)
                tex << "(" << r.hist_iter[i] << "," << std::scientific << std::setprecision(4) << r.hist_residuo[i] << ") ";
            tex << "};\n\\addlegendentry{" << (imp ? "Tampa Impulsiva (100x100)" : "Tampa Acelerada (100x100)") << "}\n";
        }
    }

    tex << R"TEX(\end{semilogyaxis}
\end{tikzpicture}
\caption{Comparativo do decaimento do resíduo entre partida impulsiva e rampa linear de aceleração.}
\end{figure}

% ================================================================================================================
% CAPITULO 2: ESCOAMENTO EM DUTO (2D)
% ================================================================================================================
\chapter{Simulação 2D: Escoamento em Duto (BGK e \textit{Bounce-Back})}

\section{Formulação Numérica e Parâmetros da Malha}
)TEX";

    tex << "Configuração inicial da malha D2Q9: $N_x \\times N_y = "
        << resDuto.cfg.Nx << " \\times " << resDuto.cfg.Ny
        << "$, n\'{u}mero de Reynolds $Re = " << std::fixed << std::setprecision(1) << resDuto.cfg.Re
        << "$, viscosidade na rede $\\nu = " << std::setprecision(5) << resDuto.cfg.nu
        << "$ e tempo de relaxamento BGK $\\tau = " << std::setprecision(4) << resDuto.cfg.tau << "$.\n";

    tex << R"TEX(
\section{Pergunta 1}
\textbf{Inserir a análise para para obter o perfil parabólico ideal.}

% ================================================================================================================
% CAPITULO 3: ESCOAMENTO PELO METODO DA FRONTEIRA IMERSA (2D)
% ================================================================================================================
\chapter{Simulação 2D: Método da Fronteira Imersa (IBM-LBM)}

\section{Formulação Numérica e Parâmetros da Malha}
)TEX";

    tex << "Configuração inicial da malha D2Q9: $N_x \\times N_y = "
        << resIBM.cfg.Nx << " \\times " << resIBM.cfg.Ny
        << "$, n\'{u}mero de Reynolds $Re = " << std::fixed << std::setprecision(1) << resIBM.cfg.Re
        << "$, viscosidade na rede $\\nu = " << std::setprecision(5) << resIBM.cfg.nu
        << "$ e tempo de relaxamento BGK $\\tau = " << std::setprecision(4) << resIBM.cfg.tau << "$.\n";

    tex << R"TEX(

\section{Pergunta 1}
\textbf{Qual a geometria que será utilizada?}


% ================================================================================================================
% CAPITULO 4: ULTIMA LISTA DE EXERCICIOS
% ================================================================================================================
\chapter{Lista de Exercícios 8 -- Cinética de Fluidos}


\end{document}
)TEX";

    tex.close();

    // Compilacao automatica em duas passagens para atualizar o sumario
    std::string cmd = "/Library/TeX/texbin/pdflatex -interaction=nonstopmode " + texFilename + " > /dev/null && "
                      "/Library/TeX/texbin/pdflatex -interaction=nonstopmode " + texFilename + " > /dev/null";
    std::system(cmd.c_str());
    std::cout << "Relatorio LBM gerado com sucesso: " << baseFilename << ".pdf\n";
}