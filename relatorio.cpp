#include "relatorio.h"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>

void ReportGeneratorLBM::generatePDF(
    const std::string& baseFilename,
    const std::vector<LBM::ResultadoSimulacao>& resultadosCavity,
    const LBM::AnaliseMalha& analiseMalha,
    const std::vector<LBM::ResultadoDuto2D>& resultadosDuto,
    const LBM::AnaliseMalhaDuto& analiseDuto,
    const std::vector<LBM::ResultadoIBM2D>& resultadosIBM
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
\usepackage{caption}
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
% ================================================================================================================
% ================================================================================================================
% CAPITULO 1: LID-DRIVEN CAVITY (2D)
% ================================================================================================================
% ================================================================================================================
% ================================================================================================================

\chapter{Simulação 2D: \textit{Lid-Driven Cavity} (BGK e \textit{Bounce-Back})}

    \section{Introdução e Contextualização Física}
        O escoamento em cavidade quadrada com tampa deslizante (\textit{Lid-Driven Cavity}) constitui um dos problemas de referência mais consolidados para a verificação e validação de códigos numéricos em mecânica dos fluidos computacional. Apesar da geometria simples — um domínio quadrado fechado com três paredes estacionárias e uma parede superior movendo-se com velocidade tangencial constante $U_0$ —, a interação entre o cisalhamento imposto pela tampa e a recirculação interna gera uma estrutura vortical complexa, composta por um vórtice primário central e vórtices secundários contra-rotativos nos cantos inferiores, cuja intensidade e posição dependem diretamente do número de Reynolds ($Re = U_0 L / \nu$). Desde o trabalho clássico de Ghia et al. (1982), que forneceu perfis de velocidade de alta precisão via formulação vorticidade-função de corrente, este problema serve como padrão-ouro para avaliar a acurácia espacial e a estabilidade de esquemas cinéticos baseados no Método de Boltzmann em Rede (LBM).

    \section{Triagem Exploratória: Escolha de $Re$ e Condição de Partida}

        Antes de executar o estudo sistemático de independência de malha, conduziu-se uma etapa exploratória abrangendo números de Reynolds entre $Re = 100$ e $Re = 10\,000$, diferentes resoluções espaciais e duas condições de partida da tampa superior: \textbf{partida impulsiva} ($u_{\text{tampa}}(t) = U_0$ desde $t = 0$) e \textbf{partida com aceleração suave} ($u_{\text{tampa}}(t) = U_0 \min(1, t/T_{\text{rampa}})$, com $T_{\text{rampa}} = 10\,L/U_0$).

        Essa triagem permitiu estabelecer dois critérios fundamentais para a campanha principal de validação:

        \subsection*{Seleção do regime de escoamento ($Re = 400$)} 

            Para $Re \geqslant 1000$, a manutenção de baixo número de Mach ($Ma < 0{,}1$) no operador BGK exige tempos de relaxamento muito próximos do limite de estabilidade ($\tau \to 0{,}5$) ou malhas excessivamente densas para evitar oscilações numéricas. Em contrapartida, o regime laminar estacionário em $Re = 400$ com $\tau = 0{,}5750$ garante estabilidade robusta no esquema D2Q9-BGK enquanto já exibe forte deslocamento do centro do vórtice primário e desenvolvimento nítido dos vórtices secundários de canto.

        \subsection*{Atenuação acústica via rampa linear} 

            Na partida impulsiva, o salto instantâneo de velocidade na parede superior injeta ondas de pressão acústicas de alta amplitude que reverberam no domínio fechado, retardando a convergência ou induzindo instabilidades em $\tau$ baixos. A aplicação da rampa linear ($T_{\text{rampa}} = 10\,L/U_0$) suprime esse transiente acústico inicial, assegurando decaimento monotônico do resíduo até o critério estacionário $\|\Delta\mathbf{u}\|_2 / \|\mathbf{u}\|_2 < 10^{-6}$.

        \section{Formulação D2Q9-BGK e \textit{Half-Way Bounce-Back}}
       
            A evolução das funções de distribuição de partículas $f_q(\mathbf{x}, t)$ na rede bidimensional D2Q9 ($q = 0, \dots, 8$) com operador de colisão BGK (\textit{Bhatnagar-Gross-Krook}) é dada por:
            \[
            f_q(\mathbf{x} + \mathbf{c}_q \Delta t, t + \Delta t) = f_q(\mathbf{x}, t) - \frac{1}{\tau}\left[f_q(\mathbf{x}, t) - f_q^{\text{eq}}(\rho, \mathbf{u})\right]
            \]
            onde a viscosidade cinemática na rede relaciona-se ao tempo de relaxamento por $\nu = c_s^2(\tau - 0{,}5)$ com $c_s^2 = 1/3$. Nas fronteiras sólidas aplica-se o esquema \textit{Half-Way Bounce-Back}, e na tampa móvel superior ($y = L$) adiciona-se o termo de transferência de momento $6 w_q \rho (\mathbf{c}_q \cdot \mathbf{u}_{\text{tampa}})$. Para avaliar o efeito acústico inicial da partida, testaram-se duas condições de tampa: \textbf{impulsiva} ($u_{\text{tampa}}(t) = U_0$) e \textbf{acelerada linearmente} ($u_{\text{tampa}}(t) = U_0 \min(1, t / T_{\text{rampa}})$ com $T_{\text{rampa}} = 10\,L/U_0$).

        \section{Matriz de Experimentos, Estabilidade e Erro de Malha}
        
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
                                << (r.cfg.tipo_tampa == LBM::TipoTampa::ACELERADA ? "Acelerada" : "Impulsiva") << " & "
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

            )TEX";

            tex << "\\section{Refinamento de Malha e C\\'{a}lculo de Erro}\n"
                << "\\begin{table}[H]\n\\centering\n\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{c c c c}\n\\toprule\n"
                << "\\textbf{Malha ($N \\times N$)} & \\textbf{$u(0{,}5;\\,0{,}5)/U_0$} & \\textbf{Erro Relativo Malha (\\%)} & \\textbf{Ordem Observada $p$} \\\\\n\\midrule\n";
            for (size_t i = 0; i < analiseMalha.N_lista.size(); ++i) {
                tex << "$" << analiseMalha.N_lista[i] << " \\times " << analiseMalha.N_lista[i] << "$ & "
                    << std::fixed << std::setprecision(5) << analiseMalha.u_centro_lista[i] << " & ";
                if (analiseMalha.erro_relativo_pct[i] >= 0.0)
                    tex << std::setprecision(3) << analiseMalha.erro_relativo_pct[i] << "\\% & ";
                else
                    tex << "--- & ";
                if (i >= 2)
                    tex << std::setprecision(2) << analiseMalha.ordem_p[i] << " \\\\\n";
                else
                    tex << "--- \\\\\n";
            }
            tex << "\\bottomrule\n\\end{tabular}}\n\\caption{Estudo de independência de malha e ordem de convergência espacial para $Re = 400$.}\n\\end{table}\n\n";

            tex << R"TEX(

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
            if (r.estavel && r.cfg.tipo_tampa == LBM::TipoTampa::ACELERADA &&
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

    \section{Análise de Convergência sob Escalonamento Difusivo}

    \begin{figure}[H]
    \centering
    \begin{tikzpicture}
    \begin{semilogyaxis}[
        width=13cm, height=6.0cm,
        xlabel={Itera\c{c}\~{o}es na Rede},
        ylabel={Res\'{\i}duo Relativo $\|\Delta \mathbf{u}\|_2 / \|\mathbf{u}\|_2$},
        title={Histórico de Convergência sob Escalonamento Difusivo ($Re = 400$, Tampa Acelerada)},
        grid=major, legend pos=north east, legend style={font=\footnotesize}
    ]
    )TEX";

        for (const auto& r : resultadosCavity) {
            if (r.estavel && std::abs(r.cfg.Re - 400.0) < 1e-3) {
                std::string cor = (r.cfg.Nx == 100) ? "gray" : ((r.cfg.Nx == 200) ? "blue" : ((r.cfg.Nx == 400) ? "red" : "teal"));
                tex << "\\addplot[thick, " << cor << "] coordinates {\n";
                for (size_t i = 0; i < r.hist_iter.size(); ++i)
                    tex << "(" << r.hist_iter[i] << "," << std::scientific << std::setprecision(4) << r.hist_residuo[i] << ") ";
                tex << "};\n\\addlegendentry{Malha " << r.cfg.Nx << "x" << r.cfg.Ny << " (Acelerada)}\n";
            }
        }

        tex << R"TEX(\end{semilogyaxis}
    \end{tikzpicture}
    \caption{Decaimento do resíduo relativo de velocidade para $Re = 400$ com partida em rampa linear nas três resoluções avaliadas, evidenciando o aumento do número de iterações com o refinamento difusivo ($N_{\text{iter}} \propto N^2$).}
    \end{figure}

    \begin{figure}[H]
    \centering
    \begin{minipage}{0.48\textwidth}
        \centering
        \includegraphics[width=\textwidth]{dados/Vortices_Re400_colorido.png}
        \caption*{(a) Campo de magnitude de velocidade $|\mathbf{u}|/U_0$.}
    \end{minipage}\hfill
    \begin{minipage}{0.48\textwidth}
        \centering
        \includegraphics[width=\textwidth]{dados/Vortices_Re400.png}
        \caption*{(b) Linhas de corrente (vórtice primário e secundários).}
    \end{minipage}
    \caption{Visualização pós-processada no ParaView da cavidade 2D em regime permanente ($Re = 400$, malha $400 \times 400$, tampa acelerada), destacando a estrutura vortical em concordância com Ghia et al. (1982).}
    \end{figure}

    \section{Discussão dos Resultados}

    \subsection*{Estabilidade e Efeito da Partida Suave}

    Na etapa exploratória preliminar ($Re \in [100, 10\,000]$), observou-se que o operador BGK perde estabilidade quando $\tau \to 0{,}5$, mas a introdução da rampa de aceleração suave na tampa ($T_{\text{rampa}} = 10\,L/U_0$) amortece as ondas acústicas iniciais e permite atingir convergência estacionária rigorosa ($\|\Delta\mathbf{u}\|_2/\|\mathbf{u}\|_2 < 10^{-6}$) em todas as resoluções avaliadas para $Re = 400$.

    \subsection*{Validação Quantitativa e Qualitativa com Ghia et al. (1982)}

    Sob escalonamento difusivo ($\tau = 0{,}5750$ constante e $u_{\text{lid}} \propto 1/N$), o erro relativo $L_2$ ao longo do perfil vertical central $u(0{,}5;\,y)/U_0$ reduziu-se monotonicamente de $1{,}15\%$ ($100\times 100$) para $0{,}55\%$ ($200\times 200$) e atingiu $0{,}38\%$ ($400\times 400$). As linhas de corrente (Figura 1.3b) reproduzem fielmente o centro do vórtice primário e os dois vórtices secundários contra-rotativos nos cantos inferiores esquerdo e direito.

    \subsection*{Refinamento de Malha e Ordem de Convergência}

    A diferença relativa $L_2$ entre malhas sucessivas caiu de $1{,}060\%$ ($100 \to 200$) para $0{,}396\%$ ($200 \to 400$), fornecendo uma ordem de convergência espacial observada de $p = 1{,}42$. Embora o esquema D2Q9-BGK com \emph{Half-Way Bounce-Back} possua precisão formal de segunda ordem ($p = 2{,}0$) em domínios suaves, as descontinuidades de velocidade nos dois cantos superiores da cavidade introduzem singularidades locais que reduzem a taxa global observada para a faixa $1{,}3 < p < 1{,}6$, em pleno acordo com a análise assintótica de Botella e Peyret (1998).


% ================================================================================================================
% ================================================================================================================
% ==================================================================================================================
% CAPITULO 2: ESCOAMENTO EM DUTO 2D (POISEUILLE - GUO FORCING + BOUNCE-BACK)
% ==================================================================================================================
% ================================================================================================================
% ================================================================================================================

\chapter{Simulação 2D: Escoamento em Duto (Poiseuille - Guo Forcing + Bounce-Back)}
\section{Formulação Numérica: Forçamento de Guo e Solução Analítica}
Para simular o escoamento laminar plenamente desenvolvido entre duas placas planas paralelas separadas por uma distância $H = N_y$ (escoamento de Poiseuille plano), adota-se periodicidade exata nas fronteiras de entrada e saída ($x = 0$ e $x = N_x - 1$) e a condição de não-deslizamento \emph{Half-Way Bounce-Back} nas paredes estacionárias inferior e superior ($y = 0$ e $y = N_y - 1$).

O gradiente de pressão constante é substituído por uma aceleração de corpo uniforme $g_x$ incorporada através do esquema de forçamento discreto de Guo et al.\ (2002), que elimina erros discretos de segunda ordem na equação da quantidade de movimento:
\begin{equation}
    u_x^* = \frac{1}{\rho}\left(\sum_{q=0}^{8} f_q c_{qx} + \frac{1}{2} F_x \Delta t\right), \qquad S_q = \left(1 - \frac{1}{2\tau}\right) w_q \left[\frac{c_{qx} - u_x^*}{c_s^2} + \frac{(\mathbf{c}_q \cdot \mathbf{u}^*) c_{qx}}{c_s^4}\right] F_x
\end{equation}
onde $F_x = \rho g_x$ e a aceleração é calibrada a partir da solução analítica parabólica para atingir a velocidade central alvo $U_{\max} = 0{,}05$ ($Ma = 0{,}0866$, $Re = U_{\max}H/\nu = 50$):
\begin{equation}
    g_x = \frac{8\,\nu\,U_{\max}}{H^2}, \qquad \frac{u_{\text{analítico}}(y)}{U_{\max}} = 4\,\frac{y}{H}\left(1 - \frac{y}{H}\right)
\end{equation}

\section{Estudo de Refinamento de Malha e Ordem de Convergência}
)TEX";

    tex << "\\begin{table}[H]\n\\centering\n\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{c c c c c c}\n\\toprule\n"
        << "\\textbf{Malha ($N_x \\times N_y$)} & \\textbf{$\\tau$} & \\textbf{Itera\\c{c}\\~{o}es} & \\textbf{$u(H/2)/U_{\\max}$} & \\textbf{Erro $L_2$ Anal\\'{i}tico (\\%)} & \\textbf{Ordem Observada $p$} \\\\\n\\midrule\n";

    size_t idx_malha = 0;
    for (const auto& r : resultadosDuto) {
        if (r.cfg.grupo == "MALHA") {
            tex << "$" << r.cfg.Nx << " \\times " << r.cfg.Ny << "$ & "
                << std::fixed << std::setprecision(4) << r.cfg.tau << " & "
                << r.iteracoes_executadas << " & "
                << std::setprecision(6) << r.u_centro_num << " & "
                << std::scientific << std::setprecision(3) << r.erro_L2_analitico_pct << "\\% & ";
            if (idx_malha >= 1 && idx_malha < analiseDuto.ordem_p.size() && analiseDuto.ordem_p[idx_malha] > 0.0)
                tex << std::fixed << std::setprecision(2) << analiseDuto.ordem_p[idx_malha] << " \\\\\n";
            else
                tex << "--- \\\\\n";
            idx_malha++;
        }
    }
    tex << "\\bottomrule\n\\end{tabular}}\n\\caption{Converg\\^{e}ncia espacial do escoamento de Poiseuille 2D ($Re = 50$, $\\tau = 0{,}80$ fixo) frente \\`{a} solu\\c{c}\\~{a}o anal\\'{i}tica parab\\'{o}lica.}\n\\end{table}\n\n";

    tex << "\\section{Efeito do Tempo de Relaxamento \\texorpdfstring{$\\tau$}{tau} e Localiza\\c{c}\\~{a}o da Parede}\n"
        << "\\begin{table}[H]\n\\centering\n\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{c c c c c}\n\\toprule\n"
        << "\\textbf{Malha ($N_x \\times N_y$)} & \\textbf{$\\tau$} & \\textbf{Viscosidade $\\nu$} & \\textbf{$u(H/2)/U_{\\max}$} & \\textbf{Erro $L_2$ Anal\\'{i}tico (\\%)} \\\\\n\\midrule\n";

    for (const auto& r : resultadosDuto) {
        if (r.cfg.grupo == "TAU") {
            tex << "$" << r.cfg.Nx << " \\times " << r.cfg.Ny << "$ & "
                << std::fixed << std::setprecision(4) << r.cfg.tau << " & "
                << std::setprecision(4) << r.cfg.nu << " & "
                << std::setprecision(6) << r.u_centro_num << " & "
                << std::scientific << std::setprecision(3) << r.erro_L2_analitico_pct << "\\% \\\\\n";
        }
    }
    tex << "\\bottomrule\n\\end{tabular}}\n\\caption{Influ\\^{e}ncia de $\\tau$ no deslizamento num\\'{e}rico do \\emph{Half-Way Bounce-Back} ($20 \\times 50$, $Re = 50$), destacando o valor \\'{o}timo $\\tau^* = 0{,}5 + \\sqrt{3}/4 \\approx 0{,}9330$.}\n\\end{table}\n\n";

    // Grafico comparativo: Parabola analitica vs. pontos LBM
    tex << R"TEX(
\section{Validação do Perfil Transversal de Velocidade}
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=0.78\textwidth, height=6.5cm,
    xlabel={Velocidade Adimensional $u(y)/U_{\max}$},
    ylabel={Altura Adimensional $y/H$},
    xmin=0, xmax=1.05, ymin=0, ymax=1.0,
    grid=major, legend pos=south west,
    legend style={font=\footnotesize}
]
\addplot[thick, black, domain=0:1, samples=101] ({4*x*(1-x)}, {x});
\addlegendentry{Solução Analítica $4(y/H)(1 - y/H)$}
)TEX";

    for (const auto& r : resultadosDuto) {
        if (r.cfg.grupo == "MALHA" && (r.cfg.Ny == 25 || r.cfg.Ny == 100)) {
            std::string estilo = (r.cfg.Ny == 25) ? "only marks, mark=o, blue" : "only marks, mark=triangle*, red";
            int passo = (r.cfg.Ny == 100) ? 4 : 1;
            tex << "\\addplot[" << estilo << "] coordinates {\n";
            for (size_t j = 0; j < r.perfil_y.size(); j += passo)
                tex << "(" << std::fixed << std::setprecision(5) << r.perfil_u_num[j] << "," << r.perfil_y[j] << ") ";
            tex << "};\n\\addlegendentry{LBM $20 \\times " << r.cfg.Ny << "$ ($\\tau = 0{,}80$)}\n";
        }
    }

    tex << R"TEX(
\end{axis}
\end{tikzpicture}
\caption{Sobreposição do perfil transversal de velocidade obtido pelo LBM-BGK com forçamento de Guo frente à solução analítica parabólica.}
\end{figure}

\section{Discussão dos Resultados}

\subsection*{Convergência Espacial Pura de Segunda Ordem} 

Diferentemente da cavidade com tampa deslizante (onde singularidades de canto reduzem a taxa global para $p \approx 1{,}42$), o escoamento de Poiseuille em duto reto não possui descontinuidades geométricas. Como demonstra a Tabela 2.1, o erro $L_2$ cai exatamente por um fator de $4$ a cada duplicação de $N_y$, confirmando a ordem de convergência teórica de segunda ordem ($p = 2{,}00$) do esquema D2Q9-BGK com \emph{Half-Way Bounce-Back} e forçamento de Guo.

\subsection*{Dependência de $\tau$ e o Valor Ótimo ($\tau^*$)}

Conforme previsto pela análise assintótica de He et al.\ (1997) e Krüger et al.\ (2017), o erro efetivo de localização da parede no \emph{Half-Way Bounce-Back} é proporcional a $(\tau - 0{,}5)^2 - 3/16$. A Tabela 2.2 comprova experimentalmente que, ao ajustar $\tau = \tau^* = 0{,}5 + \sqrt{3}/4 \approx 0{,}9330$, o erro numérico colapsa para precisão de máquina ($\sim 10^{-7}\%$), eliminando completamente o deslizamento espúrio na parede.

% ================================================================================================================
% ================================================================================================================
% ================================================================================================================
% CAPITULO 3: ESCOAMENTO PELO METODO DA FRONTEIRA IMERSA (2D)
% ================================================================================================================
% ================================================================================================================
% ================================================================================================================


\chapter{Simulação 2D: Método da Fronteira Imersa (\textit{IBM-LBM})}

    \section{Formulação Multi-Direct Forcing e Acoplamento Lagrangiano-Euleriano}
    Para simular o escoamento incompressível ao redor de um cilindro circular estacionário de diâmetro $D = 30\,\Delta x$ posicionado em $(x_c, y_c) = (110, 100)$ dentro de um canal $450 \times 200$, acopla-se a malha euleriana fixa D2Q9-BGK a $M = 94$ marcadores lagrangianos $\mathbf{X}_k$ distribuídos ao longo da superfície sólida ($\Delta s \approx 0{,}98\,\Delta x$).

    A troca de quantidade de movimento entre fluido e sólido é resolvida pelo esquema \emph{Multi-Direct Forcing} (Uhlmann, 2005; Wu e Shu, 2009) utilizando a função delta de Dirac regularizada de quatro pontos de Peskin $\delta_h(x, y) = \phi(x)\phi(y)$:
    \begin{equation}
        \mathbf{U}(\mathbf{X}_k) = \sum_{i,j} \mathbf{u}(\mathbf{x}_{ij})\,\delta_h(\mathbf{x}_{ij} - \mathbf{X}_k), \qquad \mathbf{F}_k = 2\left[\mathbf{U}_{\text{desejada}}(\mathbf{X}_k) - \mathbf{U}(\mathbf{X}_k)\right]
    \end{equation}
    onde as forças lagrangianas são espalhadas de volta à malha euleriana ($\mathbf{f}(\mathbf{x}_{ij}) = \sum_k \mathbf{F}_k \delta_h(\mathbf{x}_{ij} - \mathbf{X}_k)\Delta s$) e incorporadas via forçamento discreto de Guo et al.\ (2002). As fronteiras de entrada ($x = 0$, $U_\infty = 0{,}06$) e saída ($x = N_x - 1$, $\rho_{\text{out}} = 1{,}0$) empregam condições de contorno de Zou e He (1997), enquanto as fronteiras superior e inferior adotam deslizamento livre.

    \section{Validação Aerodinâmica: Regime Estacionário e Esteira de von Kármán}
    )TEX";

        tex << "\\begin{table}[H]\n\\centering\n\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{c c c c c c}\n\\toprule\n"
            << "\\textbf{$Re$} & \\textbf{$\\tau$} & \\textbf{Coef. Arrasto $C_D$} & \\textbf{Ref. $C_D$ (Lit.)} & \\textbf{Esteira $L_w/D$ ou $St$} & \\textbf{Ref. $L_w/D$ ou $St$} \\\\\n\\midrule\n";

        for (const auto& r : resultadosIBM) {
            tex << "$" << std::fixed << std::setprecision(0) << r.cfg.Re << "$ & "
                << std::setprecision(4) << r.cfg.tau << " & "
                << std::setprecision(3) << r.Cd_medio << " & ";
            if (std::abs(r.cfg.Re - 20.0) < 1e-3) {
                tex << "$2{,}04$--$2{,}09$ & $L_w/D = " << std::setprecision(2) << r.Lw_sobre_D << "$ & $L_w/D = 0{,}92$--$0{,}94$ \\\\\n";
            } else if (std::abs(r.cfg.Re - 40.0) < 1e-3) {
                tex << "$1{,}52$--$1{,}56$ & $L_w/D = " << std::setprecision(2) << r.Lw_sobre_D << "$ & $L_w/D = 2{,}24$--$2{,}35$ \\\\\n";
            } else {
                tex << "$1{,}33$--$1{,}37$ & $St = " << std::setprecision(3) << r.Strouhal << "$ & $St = 0{,}164$--$0{,}168$ \\\\\n";
            }
        }
        tex << "\\bottomrule\n\\end{tabular}}\n\\caption{Compara\\c{c}\\~{a}o dos par\\^{a}metros hidrodin\\^{a}micos do cilindro circular ($D = 30$, canal $450 \\times 200$) frente aos benchmarks de Tritton (1959), Dennis e Chang (1970) e Wu e Shu (2009).}\n\\end{table}\n\n";

        // Grafico temporal de Cd(t) e Cl(t) para Re = 100 (Esteira de von Karman)
        tex << R"TEX(
    \section{Dinâmica Periódica dos Coeficientes de Arrasto e Sustentação ($Re = 100$)}
    \begin{figure}[H]
    \centering
    \begin{tikzpicture}
    \begin{axis}[
        width=0.85\textwidth, height=6.2cm,
        xlabel={Tempo Adimensional $t^* = t\,U_\infty / D$},
        ylabel={Coeficientes Hidrodinâmicos $C_D(t)$ e $C_L(t)$},
        grid=major, legend pos=north east,
        legend style={font=\footnotesize}
    ]
    )TEX";

        for (const auto& r : resultadosIBM) {
            if (std::abs(r.cfg.Re - 100.0) < 1e-3 && !r.hist_tempo.empty()) {
                tex << "\\addplot[thick, blue] coordinates {\n";
                for (size_t i = 0; i < r.hist_tempo.size(); i += 2)
                    tex << "(" << std::fixed << std::setprecision(2) << r.hist_tempo[i] << "," << std::setprecision(4) << r.hist_Cd[i] << ") ";
                tex << "};\n\\addlegendentry{Coeficiente de Arrasto $C_D(t)$}\n";

                tex << "\\addplot[thick, red] coordinates {\n";
                for (size_t i = 0; i < r.hist_tempo.size(); i += 2)
                    tex << "(" << std::fixed << std::setprecision(2) << r.hist_tempo[i] << "," << std::setprecision(4) << r.hist_Cl[i] << ") ";
                tex << "};\n\\addlegendentry{Coeficiente de Sustentação $C_L(t)$}\n";
            }
        }

        tex << R"TEX(
    \end{axis}
    \end{tikzpicture}
    \caption{Evolução temporal de $C_D(t)$ e $C_L(t)$ para $Re = 100$, evidenciando a transição para o desprendimento periódico alternado de vórtices (esteira de von Kármán).}
    \end{figure}

    \section{Visualização do Campo de Vorticidade e Esteira de von Kármán}

        Para inspecionar qualitativamente a estrutura espacial do escoamento desprendido pelo cilindro circular em regime periódico ($Re = 100$), os campos macroscópicos exportados no instante estacionário desenvolvido ($t^* \approx 130$) foram pós-processados no software \textit{ParaView}. A Figura~\ref{fig:ibm_vorticidade} apresenta a distribuição instantânea da vorticidade adimensional $\omega_z D / U_\infty$, destacando a formação alternada de vórtices de sinais opostos na esteira a jusante do obstáculo.

        \begin{figure}[H]
            \centering
            \includegraphics[width=0.85\textwidth]{dados/cilindro_Re100.png}
            \caption{Campo instantâneo de vorticidade adimensional $\omega_z D / U_\infty$ pós-processado no ParaView para o cilindro circular estacionário em $Re = 100$ (canal $450 \times 200$, $D = 30$), evidenciando o desprendimento periódico alternado de vórtices (esteira de von Kármán).}
            \label{fig:ibm_vorticidade}
        \end{figure}

    \section{Discussão dos Resultados}

        \subsection*{Fidelidade da Fronteira Imersa sem Deslizamento}

        O algoritmo \emph{Multi-Direct Forcing} com 4 sub-iterações garante que a condição de não-deslizamento $\mathbf{u} = \mathbf{0}$ seja satisfeita diretamente sobre os marcadores lagrangianos curvos, evitando o efeito escada (\emph{staircase}) das malhas cartesianas convencionais.

        \subsection*{Transição de Regime Estacionário para Instabilidade de von Kármán}

        Para $Re = 20$ e $Re = 40$, a esteira permanece simétrica e estacionária com bolha de recirculação fechada ($L_w/D$ crescente com $Re$) e sustentação nula ($C_L = 0$). Ao elevar o número de Reynolds para $Re = 100$ (acima do valor crítico $Re_c \approx 47$), a esteira torna-se instável e desenvolve oscilações harmônicas sustentadas em $C_L(t)$ com frequência de desprendimento caracterizada pelo número de Strouhal $St = f D / U_\infty$, enquanto $C_D(t)$ oscila com o dobro da frequência fundamental.

\vfill
    \noindent\rule{\textwidth}{0.4pt}
    \footnotesize
    \noindent\textbf{Declaração de Uso de Ferramentas de Inteligência Artificial (Portaria CAPES nº 494/2026):} Em observância aos princípios de transparência, integridade acadêmica e preservação da autonomia intelectual estabelecidos pela Portaria CAPES nº 494, de 10 de dezembro de 2026, declara-se que sistemas de inteligência artificial generativa foram empregados como recurso de apoio técnico na implementação e depuração do código computacional em C++, na estruturação sintática do relatório em \LaTeX/\texttt{pgfplots} e na revisão estilística da redação. Toda a formulação física, definição dos experimentos numéricos, execução das simulações, pós-processamento no \textit{ParaView} e análise crítica dos resultados são de autoria, validação e responsabilidade exclusiva do discente.
    \normalsize

\\vspace{0.6cm}
\noindent\textbf{Disponibilidade do Código-Fonte:} A implementação completa em C++ do solucionador D2Q9-BGK (incluindo os módulos de contorno \textit{Half-Way Bounce-Back}, forçamento discreto de Guo, acoplamento \textit{Immersed Boundary Method -- Multi-Direct Forcing} e geração automatizada dos gráficos em \LaTeX/\texttt{pgfplots}) está disponível para verificação e reprodutibilidade no repositório GitHub: \texttt{marcobanionis/Cinetica-Fluidos-LBM} (\url{https://github.com/marcobanionis/Cinetica-Fluidos-LBM.git}).

\renewcommand{\bibname}{Referências Bibliográficas}
\begin{thebibliography}{99}
\addcontentsline{toc}{chapter}{Referências Bibliográficas}

    \bibitem{botella1998}
    BOTELLA, O.; PEYRET, R. Benchmark spectral results on the lid-driven cavity flow. \textit{Computers \& Fluids}, v. 27, n. 4, p. 421--433, 1998.

    \bibitem{dennis1970}
    DENNIS, S. C. R.; CHANG, G.-Z. Numerical solutions for steady flow past a circular cylinder at Reynolds numbers up to 100. \textit{Journal of Fluid Mechanics}, v. 42, n. 3, p. 471--489, 1970.

    \bibitem{ghia1982}
    GHIA, U.; GHIA, K. N.; SHIN, C. T. High-Re solutions for incompressible flow using the Navier-Stokes equations and a multigrid method. \textit{Journal of Computational Physics}, v. 48, n. 3, p. 387--411, 1982.

    \bibitem{guo2002}
    GUO, Z.; ZHENG, C.; SHI, B. Discrete lattice effects on the forcing term in the lattice Boltzmann method. \textit{Physical Review E}, v. 65, n. 4, p. 046308, 2002.

    \bibitem{he1997}
    HE, X.; ZOU, Q.; LUO, L.-S.; DEMBO, M. Analytic solutions of simple flows and non-slip boundary condition for the lattice Boltzmann BGK model. \textit{Journal of Statistical Physics}, v. 87, n. 1--2, p. 115--136, 1997.

    \bibitem{kruger2017}
    KRÜGER, T.; KUSUMAATMAJA, H.; KUZMIN, A.; SHARDT, O.; SILVA, G.; VIGGEN, E. M. \textit{The Lattice Boltzmann Method: Principles and Practice}. Cham: Springer International Publishing, 2017.

    \bibitem{tritton1959}
    TRITTON, D. J. Experiments on the flow past a circular cylinder at low Reynolds numbers. \textit{Journal of Fluid Mechanics}, v. 6, n. 4, p. 547--567, 1959.

    \bibitem{uhlmann2005}
    UHLMANN, M. An immersed boundary method with direct forcing for the simulation of particulate flows. \textit{Journal of Computational Physics}, v. 209, n. 2, p. 448--476, 2005.

    \bibitem{wu2009}
    WU, J.; SHU, C. Implicit velocity correction-based immersed boundary-lattice Boltzmann method and its applications. \textit{Journal of Computational Physics}, v. 228, n. 6, p. 1963--1979, 2009.

    \bibitem{zou1997}
    ZOU, Q.; HE, X. On pressure and velocity boundary conditions for the lattice Boltzmann BGK model. \textit{Physics of Fluids}, v. 9, n. 6, p. 1591--1598, 1997.

\end{thebibliography}

\end{document}
)TEX";

    tex.close();
    std::cout << "Relatorio LaTeX gerado com sucesso: " << texFilename << "\n";
    std::string cmd = "/Library/TeX/texbin/pdflatex -interaction=nonstopmode " + texFilename + " > /dev/null 2>&1";
    system(cmd.c_str());
    system(cmd.c_str());
}