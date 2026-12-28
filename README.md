# Simulacoes 2D com o Metodo de Boltzmann em Rede (LBM - D2Q9)

Implementacao propria em C++ (C++17) de um solucionador bidimensional baseado no Metodo de Boltzmann em Rede com operador de colisao BGK (D2Q9), desenvolvida para a disciplina de Metodos Cineticos em Mecanica dos Fluidos (PPGEM / PUCPR - Prof. Dr. Paulo Cesar Philippi).

## Casos Implementados
1. Cavidade com Tampa Deslizante (Lid-Driven Cavity): Contorno Half-Way Bounce-Back, partida com rampa linear de aceleracao e validacao frente a Ghia et al. (1982) (Re = 400).
2. Escoamento de Poiseuille Plano: Esquema de forcamento discreto de Guo et al. (2002), convergencia espacial pura de 2a ordem e analise do tempo de relaxamento otimo tau* = 0,5 + sqrt(3)/4.
3. Cilindro Circular via Fronteira Imersa (IBM-LBM): Acoplamento Lagrangiano-Euleriano pelo algoritmo Multi-Direct Forcing (Uhlmann, 2005; Wu & Shu, 2009) em regime estacionario (Re = 20, 40) e periodico com esteira de von Karman (Re = 100).

## Compilacao e Execucao
    g++ -O3 -std=c++17 main.cpp LBM.cpp relatorio.cpp -o programa_lbm
    ./programa_lbm
