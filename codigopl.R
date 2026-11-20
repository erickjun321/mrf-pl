###############################################################################
# PSEUDOVEROSSIMILHANÇA DO MODELO ISING E SEU IMPACTO EM TESTES DE HIPÓTESES
#
# Objetivo: comparar o desempenho dos testes de Razão de Verossimilhança (RV),
# Wald e Escore quando a função de verossimilhança é
#   (i)   a EXATA (constante de normalização calculada por enumeração);
#   (ii)  a PSEUDOVEROSSIMILHANÇA (PL) usada "ingenuamente" (como se fosse a
#         verossimilhança, chamada aqui de "PL naive");
#   (iii) a PL com ajuste de escala (Godambe/Rotnitzky-Jewell), em que a razão
#         lambda = J/H entre a variabilidade e a sensibilidade da PL é estimada por
#         simulação (chamada de "PL ajustada").
#
# Modelo: Ising com 1 parâmetro (família "onepar" do pacote mrf2d) e vizinhança
# de 1ª ordem, mrfi(1):   P(Z = z) = exp{theta * S(z)} / zeta(theta),
# em que S(z) = número de pares de vizinhos com valores DIFERENTES.
#
# Hipóteses testadas:  H0: theta = theta0   contra   H1: theta != theta0.
# Todas as estatísticas têm distribuição assintótica qui-quadrado(1) sob H0
# (quando a "informação" usada é a correta).
#
# Referência do pacote: Freguglia & Garcia (2022), JSS 101(8), 1-36.
###############################################################################

# ============================ 0. PACOTES E CONFIGURAÇÃO ======================

suppressPackageStartupMessages({  # abre um bloco que silencia as mensagens de carregamento
  library(mrf2d)                  # pacote da referência [1]: mrfi(), rmrf2d(), fit_pl(), pl_mrf2d(), smr_stat()
  library(ggplot2)                # gráficos (já vem instalado como dependência do mrf2d)
  library(latex2exp)              # expressões latex nos gráficos
})                                

set_theme(theme_bw(base_size = 14)) # Setting the same theme for all ggplots

SEMENTE     <- 1       # semente do gerador aleatório (para os resultados serem reprodutíveis)
N_REPLICAS  <- 1000    # número de campos simulados por cenário (tamanho da simulação de Monte Carlo)
N_PILOTO    <- 2000    # número de campos simulados sob H0 para calibrar a PL ajustada
ALFA        <- 0.05    # nível de significância nominal dos testes
CICLOS      <- 100     # ciclos do amostrador de Gibbs (rmrf2d) usados para gerar cada campo
LIM         <- 5       # os estimadores são restritos a [-LIM, LIM] (evita -Inf/+Inf em campos degenerados)
DIMS        <- list(c(4, 4), c(5, 5))          # dimensões (linhas, colunas) dos reticulados; máx. ~25 pixels
THETA0_VEC  <- c(0, -0.4, 0.4)                # valores de theta sob H0 (0 = independência)
DELTA_VEC   <- c(-0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8)      # theta verdadeiro = theta0 + delta (delta = 0 mede o TAMANHO do teste)
PASTA_SAIDA <- "resultados_pl_ising"           # pasta onde tabelas e figuras serão salvas
GRADE_CALIB <- sort(unique(round(c(seq(-1.6, 0.8, by = 0.2), THETA0_VEC), 8)))   # valores de theta onde a PL ajustada é calibrada


MRFI <- mrfi(1)        # estrutura de interação: vizinhança de 1ª ordem (posições relativas (1,0) e (0,1))
dir.create(PASTA_SAIDA, showWarnings = FALSE)  # cria a pasta de saída (sem avisar se já existir)
set.seed(SEMENTE)      # fixa a semente global

# ============================ 1. FUNÇÕES AUXILIARES ==========================

# ---- 1.1 Array de potenciais da família "onepar" ---------------------------
arr <- function(theta) {                          # converte um número theta no array de potenciais do mrf2d
  expand_array(theta, family = "onepar",          # monta theta[a,b,r] = theta * 1(a != b) para cada posição r
               mrfi = MRFI, C = 1)                # C = 1 porque o campo é binário (valores 0 e 1)
}                                                 

# ---- 1.2 Verossimilhança EXATA por enumeração -------------------------------
# Como S(z) é a única estatística suficiente, zeta(theta) = soma_s N(s) * exp(theta*s),
# onde N(s) = número de configurações com S(z) = s. Basta enumerar N(s) UMA vez.
distribuicao_S_exata <- function(nr, nc) {        # devolve o vetor N(0), N(1), ..., N(Smax) de um reticulado nr x nc
  n       <- nr * nc                              # número total de pixels
  idx_pix <- matrix(seq_len(n), nr, nc)           # numera os pixels 1..n (o pixel k é o bit k-1 de cada configuração)
  arestas <- rbind(                               # lista todos os pares de vizinhos (sem condição periódica)
    cbind(as.vector(idx_pix[-nr, ]), as.vector(idx_pix[-1, ])),   # pares verticais: (i,j) e (i+1,j)
    cbind(as.vector(idx_pix[, -nc]), as.vector(idx_pix[, -1])))   # pares horizontais: (i,j) e (i,j+1)
  Smax      <- nrow(arestas)                      # S máximo = número de arestas (tabuleiro de xadrez)
  tam_bloco <- min(2^n, 2^20)                     # processa as 2^n configurações em blocos (poupa memória)
  n_blocos  <- 2^n / tam_bloco                    # quantidade de blocos
  contagem  <- numeric(Smax + 1)                  # contagem[s+1] acumulará N(s)
  for (b in seq_len(n_blocos) - 1) {              # percorre os blocos (b = 0, 1, ..., n_blocos-1)
    config <- as.integer(b * tam_bloco + 0:(tam_bloco - 1))  # inteiros do bloco; cada inteiro codifica um campo binário
    S      <- integer(tam_bloco)                  # S(z) de cada configuração do bloco, começando em zero
    for (e in seq_len(Smax)) {                    # percorre cada aresta
      bi <- bitwAnd(bitwShiftR(config, arestas[e, 1] - 1L), 1L)  # valor (0/1) do 1º pixel da aresta em cada configuração
      bj <- bitwAnd(bitwShiftR(config, arestas[e, 2] - 1L), 1L)  # valor (0/1) do 2º pixel da aresta em cada configuração
      S  <- S + bitwXor(bi, bj)                   # soma 1 quando os dois pixels da aresta são diferentes
    }                                             
    contagem <- contagem + tabulate(S + 1L, nbins = Smax + 1)  # conta quantas configurações do bloco têm cada valor de S
  }                                               
  stopifnot(sum(contagem) == 2^n)                 # conferência: todas as 2^n configurações foram contadas
  contagem                                        # retorna N(s), s = 0..Smax
}                                                

log_Z <- function(theta, N) {                     # log da constante de normalização: log zeta(theta)
  s <- seq_along(N) - 1                           # valores possíveis de S: 0, 1, ..., Smax
  a <- log(N) + theta * s                         # log{ N(s) * exp(theta*s) } (log(0) = -Inf para s impossível)
  m <- max(a)                                     # maior termo (truque log-sum-exp para estabilidade numérica)
  m + log(sum(exp(a - m)))                        # log da soma, calculado sem overflow
}                                                 

momentos_S <- function(theta, N) {                # média e variância de S(Z) sob theta (exatas)
  s  <- seq_along(N) - 1                          # valores possíveis de S
  a  <- log(N) + theta * s                        # log do peso de cada valor de S
  w  <- exp(a - max(a))                           # pesos (estabilizados)
  w  <- w / sum(w)                                # distribuição de probabilidade exata de S sob theta
  m1 <- sum(w * s)                                # E_theta[S]
  c(media = m1, var = sum(w * s^2) - m1^2)        # devolve E[S] e Var[S] (Var[S] = inf. de Fisher exata)
}                                                 

mle_exata <- function(s_obs, N) {                 # EMV exato de theta: resolve E_theta[S] = S observado
  f <- function(th) momentos_S(th, N)[["media"]] - s_obs   # E_theta[S] - s_obs (função crescente em theta)
  if (f(-LIM) >= 0) return(-LIM)                  # S observado muito pequeno: EMV seria -Inf, trunca em -LIM
  if (f(LIM) <= 0) return(LIM)                    # S observado muito grande: EMV seria +Inf, trunca em +LIM
  uniroot(f, c(-LIM, LIM), tol = 1e-10)$root      # caso regular: raiz da equação de verossimilhança
}                                                 

# ---- 1.3 Pseudoverossimilhança: forma fechada para o Ising binário ----------
# Para o pixel i, seja d_i = (nº de vizinhos IGUAIS a ele) - (nº de vizinhos DIFERENTES).
# Então P(Z_i = z_i | vizinhos) = plogis(-theta * d_i), e
#   log PL(theta) = soma_i log plogis(-theta * d_i)
#   escore  U(theta) = - soma_i d_i * plogis(theta * d_i)
#   informação H(theta) = - U'(theta) = soma_i d_i^2 * p_i * (1 - p_i),  p_i = plogis(theta * d_i)
balanco <- function(z) {                          # calcula d_i para todos os pixels do campo z
  s  <- 2 * z - 1                                 # recodifica {0,1} para {-1,+1}
  nr <- nrow(z)                                   # número de linhas
  nc <- ncol(z)                                   # número de colunas
  p  <- matrix(0, nr + 2, nc + 2)                 # matriz com moldura de zeros (vizinhos fora do reticulado valem 0)
  p[2:(nr + 1), 2:(nc + 1)] <- s                  # coloca o campo recodificado no centro
  viz <- p[1:nr, 2:(nc + 1)] + p[3:(nr + 2), 2:(nc + 1)] +   # soma dos vizinhos de cima e de baixo
    p[2:(nr + 1), 1:nc] + p[2:(nr + 1), 3:(nc + 2)]     # soma dos vizinhos da esquerda e da direita
  as.vector(s * viz)                              # s_i * (soma dos vizinhos) = (iguais) - (diferentes)
}                                                

logpl_fechada <- function(theta, d) sum(plogis(-theta * d, log.p = TRUE))   # log PL(theta) em forma fechada
escore_pl     <- function(theta, d) -sum(d * plogis(theta * d))             # escore da PL: derivada de log PL
info_pl       <- function(theta, d) {             # informação "ingênua" da PL: -derivada segunda de log PL
  p <- plogis(theta * d)                          # probabilidade auxiliar de cada pixel
  sum(d^2 * p * (1 - p))                          # soma de d_i^2 * p_i * (1 - p_i)
}                                            

# estimador de máxima pseudoverossimilhança (MPLE) via mrf2d::fit_pl
mle_pl <- function(z) {                           
  if (length(unique(as.vector(z))) < 2) return(-LIM)   # campo constante: fit_pl não aceita (C = 0) e o MPLE seria -Inf
  ajuste <- fit_pl(z, MRFI, family = "onepar",    # maximiza a PL do modelo de 1 parâmetro
                   optim_args = list(method = "Brent",   # busca unidimensional (não diverge em campos degenerados)
                                     lower = -LIM,       # limite inferior da busca
                                     upper = LIM))       # limite superior da busca
  as.numeric(smr_array(ajuste$theta, "onepar"))   # extrai o único parâmetro livre do array theta estimado
}                                                 

# ---- 1.4 Calibração da PL ajustada (feita por simulação) --------------------
# O escore da PL tem variância J (variabilidade) diferente da informação H (sensibilidade).
# As estatísticas "ingênuas" se comportam como lambda * qui-quadrado(1), com lambda = J / H.
# Como lambda DEPENDE de theta, ele é estimado numa GRADE de valores de theta (simulando campos
# sob cada theta da grade) e depois interpolado linearmente quando for preciso.
calibrar_PL <- function(dims, theta) {            # devolve theta, J, H e lambda de um reticulado em um valor de theta
  U <- numeric(N_PILOTO)                          # guardará o escore da PL de cada campo piloto
  H <- numeric(N_PILOTO)                          # guardará a informação ingênua da PL de cada campo piloto
  for (b in seq_len(N_PILOTO)) {                  # percorre os campos piloto
    z    <- rmrf2d(dims, MRFI, arr(theta), cycles = CICLOS)   # simula um campo Ising com este theta
    d    <- balanco(z)                            # calcula os d_i do campo
    U[b] <- escore_pl(theta, d)                   # escore da PL em theta (tem média 0 quando o campo vem de theta)
    H[b] <- info_pl(theta, d)                     # informação ingênua da PL em theta
  }                                              
  J  <- var(U)                                    # variabilidade: variância do escore
  Hm <- mean(H)                                   # sensibilidade: informação média
  c(theta = theta, J = J, H = Hm, lambda = J / Hm)   # lambda = fator de escala da qui-quadrado
}                                                 

curva_calibracao <- function(dims) {              # roda calibrar_PL() em toda a grade de theta
  as.data.frame(t(vapply(GRADE_CALIB,             # uma linha por valor da grade...
                         function(th) calibrar_PL(dims, th), numeric(4))))   # ...com colunas theta, J, H, lambda
}                                                 

interpola_calib <- function(curva, theta, qual) { # lê J, H ou lambda da curva de calibração em qualquer theta
  approx(curva$theta, curva[[qual]], xout = theta, rule = 2)$y   # interpolação linear (fora da grade usa o valor da ponta)
}                                                 

# ============================ 2. UMA RÉPLICA DE MONTE CARLO ==================

uma_replica <- function(dims, theta0, theta_verd, N, ref) {   # simula 1 campo e calcula todas as estatísticas
  z     <- rmrf2d(dims, MRFI, arr(theta_verd), cycles = CICLOS) # simula o campo com o theta VERDADEIRO
  s_obs <- smr_stat(z, MRFI, "onepar")            # estatística suficiente S(z) observada (mrf2d)
  d     <- balanco(z)                             # d_i do campo, usados na PL
  
  # --- (i) testes com a verossimilhança EXATA ---
  th_ex <- mle_exata(s_obs, N)                    # EMV exato
  ll_ex <- function(th) th * s_obs - log_Z(th, N) # log-verossimilhança exata: theta*S - log zeta(theta)
  LR_ex <- 2 * (ll_ex(th_ex) - ll_ex(theta0))     # RV: 2 * [l(EMV) - l(theta0)]
  W_ex  <- (th_ex - theta0)^2 * momentos_S(th_ex, N)[["var"]]   # Wald: (EMV - theta0)^2 * Var_EMV[S] (informação de Fisher)
  SC_ex <- (s_obs - ref$E0)^2 / ref$V0            # Escore: (S - E_theta0[S])^2 / Var_theta0[S]
  
  # --- (ii) testes com a PL "naive"
  th_pl <- mle_pl(z)                              # MPLE
  pl1   <- pl_mrf2d(z, MRFI, arr(th_pl))          # log PL no MPLE 
  pl0   <- pl_mrf2d(z, MRFI, arr(theta0))         # log PL em theta0 
  LR_pl <- 2 * (pl1 - pl0)                        # "RV" da PL: 2 * [log PL(MPLE) - log PL(theta0)]
  W_pl  <- (th_pl - theta0)^2 * info_pl(th_pl, d) # Wald da PL: (MPLE - theta0)^2 * H(MPLE)
  U0    <- escore_pl(theta0, d)                   # escore da PL em theta0
  SC_pl <- U0^2 / info_pl(theta0, d)              # Escore da PL: U(theta0)^2 / H(theta0)
  
  # --- (iii) testes com a PL ajustada (escala corrigida pela calibração por simulação) ---
  LR_pla <- LR_pl / ref$lam0                      # RV da PL dividida por lambda = J/H avaliado em theta0
  W_pla  <- W_pl / interpola_calib(ref$calib, th_pl, "lambda")   # Wald da PL com informação de Godambe H(MPLE)/lambda(MPLE)
  SC_pla <- U0^2 / ref$J0                         # Escore da PL usando a variância J do escore em theta0 (em vez de H)
  
  c(th_ex = th_ex, th_pl = th_pl,                 # devolve as estimativas...
    lim_ex = as.numeric(abs(th_ex) > LIM - 1e-6), # ...indicador de EMV truncado em +-LIM...
    lim_pl = as.numeric(abs(th_pl) > LIM - 1e-6), # ...indicador de MPLE truncado em +-LIM...
    LR_ex = LR_ex, W_ex = W_ex, SC_ex = SC_ex,    # ...estatísticas dos testes exatos...
    LR_pl = LR_pl, W_pl = W_pl, SC_pl = SC_pl,    # ...estatísticas dos testes com PL naive...
    LR_pla = LR_pla, W_pla = W_pla, SC_pla = SC_pla)  # ...e estatísticas dos testes com PL ajustada
}                                                 

# ============================ 3. CONFERÊNCIAS (SANITY CHECKS) ================

z_teste <- rmrf2d(c(5, 5), MRFI, arr(-0.5), cycles = CICLOS)   # um campo qualquer para testar as fórmulas
d_teste <- balanco(z_teste)                       # seus d_i
for (th in c(-1, -0.3, 0, 0.5)) {                 
  h <- 1e-5                                       # passo da derivada numérica
  # obs.: o mrf2d guarda os potenciais em precisão SIMPLES (float), então a diferença esperada é ~1e-8, não ~1e-15
  stopifnot(abs(pl_mrf2d(z_teste, MRFI, arr(th)) - logpl_fechada(th, d_teste)) < 1e-5)   # forma fechada = mrf2d::pl_mrf2d
  num_U <- (logpl_fechada(th + h, d_teste) - logpl_fechada(th - h, d_teste)) / (2 * h)   # derivada numérica de log PL
  stopifnot(abs(num_U - escore_pl(th, d_teste)) < 1e-4)                                  # confere o escore analítico
  num_H <- -(escore_pl(th + h, d_teste) - escore_pl(th - h, d_teste)) / (2 * h)          # -derivada numérica do escore
  stopifnot(abs(num_H - info_pl(th, d_teste)) < 1e-4)                                    # confere a informação analítica
}                                                 # fim do for
cat("[OK] log PL, escore e informação em forma fechada batem com pl_mrf2d e derivadas numéricas\n") 

N_EXATO <- vector("list", length(DIMS))           # lista que guardará N(s) de cada reticulado
for (k in seq_along(DIMS)) {                      
  tempo <- system.time(                           # mede o tempo da enumeração
    N_EXATO[[k]] <- distribuicao_S_exata(DIMS[[k]][1], DIMS[[k]][2]))[["elapsed"]]  # enumera N(s)
  cat(sprintf("[OK] enumeração %dx%d: 2^%d configurações em %.1f s\n",   # mensagem com dimensões e tempo
              DIMS[[k]][1], DIMS[[k]][2], prod(DIMS[[k]]), tempo))        # argumentos do sprintf
}                                                 

theta_forte <- min(THETA0_VEC) + min(DELTA_VEC)   # theta mais negativo da simulação (caso mais difícil para o Gibbs)
for (k in seq_along(DIMS)) {                      # confere o amostrador em cada reticulado
  S_sim <- replicate(1000, smr_stat(rmrf2d(DIMS[[k]], MRFI, arr(theta_forte), cycles = CICLOS),  # simula 1000 campos com rmrf2d() e guarda S de cada um (continua na linha de baixo)
                                    MRFI, "onepar"))   # 1000 valores de S simulados com rmrf2d()
  E_ex  <- momentos_S(theta_forte, N_EXATO[[k]])[["media"]]   # E[S] exata (enumeração)
  zsc   <- (mean(S_sim) - E_ex) / (sd(S_sim) / sqrt(length(S_sim)))   # escore z da diferença (simulado - exato)
  cat(sprintf("%s amostrador %dx%d em theta=%.1f: E[S] exata=%.3f, simulada=%.3f (z=%.2f)\n", 
              ifelse(abs(zsc) < 3.5, "[OK]", "[ATENÇÃO]"), DIMS[[k]][1], DIMS[[k]][2],     # rótulo e dimensões
              theta_forte, E_ex, mean(S_sim), zsc))                                         # valores comparados
}                                                 

# ============================ 4. SIMULAÇÃO PRINCIPAL =========================

cenarios <- expand.grid(idim = seq_along(DIMS), theta0 = THETA0_VEC, delta = DELTA_VEC)  # todas as combinações
cenarios$theta_verd <- cenarios$theta0 + cenarios$delta   # theta verdadeiro usado para gerar os dados
cenarios$nr <- sapply(cenarios$idim, function(k) DIMS[[k]][1])   # número de linhas de cada cenário
cenarios$nc <- sapply(cenarios$idim, function(k) DIMS[[k]][2])   # número de colunas de cada cenário

cat("\n== Calibração da PL ajustada (J, H e lambda = J/H numa grade de theta) ==\n")  
CALIB <- vector("list", length(DIMS))             # lista com a curva de calibração de cada reticulado
for (k in seq_along(DIMS)) {                      
  set.seed(SEMENTE + 1000 + k)                    # semente própria da calibração
  CALIB[[k]] <- curva_calibracao(DIMS[[k]])       # estima J, H e lambda em cada theta da grade
  cat(sprintf("  %dx%d  theta : %s\n", DIMS[[k]][1], DIMS[[k]][2],           # mostra a grade de theta...
              paste(sprintf("%5.1f", CALIB[[k]]$theta), collapse = " ")))    
  cat(sprintf("        lambda: %s\n",                                        # ...e o lambda estimado em cada ponto
              paste(sprintf("%5.2f", CALIB[[k]]$lambda), collapse = " ")))   
}                                                 

lista_res <- vector("list", nrow(cenarios))       # lista com o resultado de cada cenário
for (i in seq_len(nrow(cenarios))) {              
  set.seed(SEMENTE + i)                           # semente própria do cenário (reprodutível individualmente)
  cen   <- cenarios[i, ]                          # linha do cenário atual
  N     <- N_EXATO[[cen$idim]]                    # distribuição exata de S do reticulado
  mom0  <- momentos_S(cen$theta0, N)              # E[S] e Var[S] exatas sob theta0 (para o Escore exato)
  curva <- CALIB[[cen$idim]]                      # curva de calibração da PL deste reticulado
  ref   <- list(E0 = mom0[["media"]], V0 = mom0[["var"]],      # constantes do teste exato sob H0
                calib = curva,                                  # curva de calibração (usada no Wald da PL ajustada)
                J0    = interpola_calib(curva, cen$theta0, "J"),       # variância J do escore da PL em theta0
                lam0  = interpola_calib(curva, cen$theta0, "lambda"))  # lambda = J/H em theta0
  
  mat   <- t(vapply(seq_len(N_REPLICAS), function(r)           # roda as N_REPLICAS réplicas...
    uma_replica(DIMS[[cen$idim]], cen$theta0, cen$theta_verd, N, ref),  # (continuação) cada réplica simula um campo e calcula as 9 estatísticas
    numeric(13)))                 # ...cada uma devolve um vetor numérico de tamanho 13
  df    <- as.data.frame(mat)                     # converte a matriz de resultados em data.frame
  df$idim <- cen$idim; df$nr <- cen$nr; df$nc <- cen$nc      # acrescenta identificação do cenário
  df$theta0 <- cen$theta0; df$theta_verd <- cen$theta_verd   # acrescenta theta sob H0 e theta verdadeiro
  df$delta <- cen$delta                           # acrescenta o afastamento delta
  lista_res[[i]] <- df                            # guarda o data.frame do cenário
  cat(sprintf("  cenário %2d/%d  %dx%d  theta0=%5.2f  theta verdadeiro=%5.2f\n",  # progresso no console
              i, nrow(cenarios), cen$nr, cen$nc, cen$theta0, cen$theta_verd))      # valores do cenário
}                                                 

res <- do.call(rbind, lista_res)                  # empilha todos os cenários em um único data.frame
res$rotulo <- factor(sprintf("%d x %d | $\\theta$ = %s", res$nr, res$nc, format(res$theta0)))  # rótulo do cenário nos gráficos
saveRDS(res, file.path(PASTA_SAIDA, "replicas.rds"))   # salva todas as réplicas (para reanalisar sem re-simular)

# ============================ 5. TABELAS =====================================

COLS_STAT <- c("LR_ex", "W_ex", "SC_ex", "LR_pl", "W_pl", "SC_pl", "LR_pla", "W_pla", "SC_pla")  # estatísticas
crit <- qchisq(1 - ALFA, df = 1)                  # valor crítico qui-quadrado(1) ao nível ALFA

for (cn in COLS_STAT) res[[paste0("rej_", cn)]] <- as.numeric(res[[cn]] > crit)   # 1 se rejeita H0, 0 caso contrário
cat("\nEstatísticas ausentes (NA):", sum(is.na(res[COLS_STAT])), "\n")   # deve ser 0
cat(sprintf("EMV truncado em +-%g: %.1f%% das réplicas | MPLE truncado: %.1f%%\n",   # frequência de estimativas degeneradas
            LIM, 100 * mean(res$lim_ex), 100 * mean(res$lim_pl)))                    # percentuais

chaves <- c("idim", "nr", "nc", "theta0", "theta_verd", "delta")   # colunas que identificam um cenário
tab_rej <- aggregate(res[paste0("rej_", COLS_STAT)], by = res[chaves], FUN = mean)  # taxa de rejeição por cenário
names(tab_rej) <- sub("rej_", "", names(tab_rej))  # tira o prefixo "rej_" dos nomes das colunas
write.csv(tab_rej, file.path(PASTA_SAIDA, "tabela_rejeicao.csv"), row.names = FALSE)  # salva a tabela completa

cat(sprintf("\n== TAMANHO empírico (delta = 0; nominal = %.2f; EP de Monte Carlo máx. ~ %.3f) ==\n",
            ALFA, sqrt(0.25 / N_REPLICAS)))       # erro-padrão máximo de uma proporção estimada
tam <- tab_rej[tab_rej$delta == 0, c("nr", "nc", "theta0", COLS_STAT)]   # só os cenários sob H0
print(format(tam, digits = 3), row.names = FALSE)  # imprime a tabela de tamanhos

h0 <- res[res$delta == 0, ]                       # réplicas geradas sob H0
cat("\n== MÉDIA das estatísticas sob H0 (qui-quadrado(1) teórico: 1) ==\n") 
print(format(aggregate(h0[COLS_STAT], by = h0[c("nr", "nc", "theta0")], FUN = mean), digits = 3), row.names = FALSE)  # médias
cat("\n== VARIÂNCIA das estatísticas sob H0 (qui-quadrado(1) teórico: 2) ==\n") 
print(format(aggregate(h0[COLS_STAT], by = h0[c("nr", "nc", "theta0")], FUN = var), digits = 3), row.names = FALSE)   # variâncias

# ============================ 6. FIGURAS =====================================
rot_teste <- c(LR = "RV", W = "Wald", SC = "Escore")      # rótulos dos testes
rot_tipo  <- c(ex = "L", pl = "PLI", pla = "PLA")        # rótulos do tipo de verossimilhança

longo <- do.call(rbind, lapply(COLS_STAT, function(cn) {   # formato "longo": uma linha por réplica e por estatística
  p <- strsplit(cn, "_")[[1]]                     # separa, por exemplo, "W_pl" em "W" e "pl"
  data.frame(rotulo = res$rotulo, n = res$nc, theta = res$theta0, delta = res$delta,        # cenário e delta
             teste = factor(rot_teste[[p[1]]], levels = rot_teste), # nome do teste (fator ordenado); [[ ]] evita vetor nomeado
             tipo  = factor(rot_tipo[[p[2]]], levels = rot_tipo),   # nome do tipo de verossimilhança (fator ordenado)
             stat  = res[[cn]])                   # valor da estatística
}))                                               

# obs.: os acentos dentro dos textos dos gráficos estão escritos como \u00xx (escape Unicode) para não
# aparecerem quebrados em computadores sem locale UTF-8; nos comentários e no console não há problema.

# ---- Figura 1: distribuição empírica das estatísticas sob H0 vs qui-quadrado(1) ----

g1 <- ggplot(longo[longo$delta == 0, ], aes(x = stat, colour = tipo)) +   # apenas réplicas geradas sob H0
  stat_ecdf(geom = "step") +                      # função de distribuição empírica de cada estatística
  stat_function(fun = pchisq, args = list(df = 1), xlim = c(0, 8),        # CDF teórica qui-quadrado(1) tracejada em preto
                colour = "black", linetype = "dashed", inherit.aes = FALSE) + 
  coord_cartesian(xlim = c(0, 8)) +               # foca no intervalo onde está a maior parte da massa
  facet_grid(theta + n ~ teste,
             labeller = label_bquote(rows = list(theta == .(theta), n == .(n)))) + # linhas = (theta, n); colunas = teste
  labs(x = "Estatística do Teste", y = "F(x) emp\u00edrica", colour = "Método")+ # rótulos dos eixos
  theme(legend.key.size = unit(0.5, "cm"), strip.text.y = element_text(size = 12))

ggsave(file.path(PASTA_SAIDA, "fig1_distribuicao_empirica_H0.png"), g1, width = 9, height = 11, dpi = 150)  

# g1 <- ggplot(longo[longo$delta == 0 & longo$n == 4, ], aes(x = stat, colour = tipo)) +   # apenas réplicas geradas sob H0
#   stat_ecdf(geom = "step") +                      # função de distribuição empírica de cada estatística
#   stat_function(fun = pchisq, args = list(df = 1), xlim = c(0, 8),        # CDF teórica qui-quadrado(1)...
#                 colour = "black", linetype = "dashed", inherit.aes = FALSE) +   # ...tracejada em preto
#   coord_cartesian(xlim = c(0, 8)) +               # foca no intervalo onde está a maior parte da massa
#   facet_grid(theta ~ teste, labeller = label_bquote(rows = theta == . (theta))) +                    # linhas = cenário (reticulado | theta0); colunas = teste
#   labs(x = "Valor da estat\u00edstica", y = "F(x) emp\u00edrica",                   # rótulos dos eixos
#        colour = "Fun\u00e7\u00e3o") + theme(legend.key.size = unit(0.2, "cm"))
# 
# g2 <- ggplot(longo[longo$delta == 0 & longo$n == 5, ], aes(x = stat, colour = tipo)) +   # apenas réplicas geradas sob H0
#   stat_ecdf(geom = "step") +                      # função de distribuição empírica de cada estatística
#   stat_function(fun = pchisq, args = list(df = 1), xlim = c(0, 8),        # CDF teórica qui-quadrado(1)...
#                 colour = "black", linetype = "dashed", inherit.aes = FALSE) +   # ...tracejada em preto
#   coord_cartesian(xlim = c(0, 8)) +               # foca no intervalo onde está a maior parte da massa
#   facet_grid(theta ~ teste, labeller = label_bquote(rows = theta == . (theta))) +                    # linhas = cenário (reticulado | theta0); colunas = teste
#   labs(x = "Valor da estat\u00edstica", y = "F(x) emp\u00edrica",                   # rótulos dos eixos
#        colour = "Fun\u00e7\u00e3o") + theme(legend.key.size = unit(0.2, "cm"))

# ggsave(file.path(PASTA_SAIDA, "fig1_distribuicao_empirica_H0_n4.png"), g1, width = 9, height = 8, dpi = 150)  
# ggsave(file.path(PASTA_SAIDA, "fig1_distribuicao_empirica_H0_n5.png"), g2, width = 9, height = 8, dpi = 150)

# ---- Figura 2: estimativas de theta (EMV exato vs MPLE) quando theta verdadeiro = theta0 ----
est <- rbind(                                     # junta as estimativas dos dois métodos
  data.frame(rotulo = h0$rotulo, theta = h0$theta0, metodo = "EMV (L)", est = h0$th_ex, n = h0$nc), 
  data.frame(rotulo = h0$rotulo, theta = h0$theta0, metodo = "EMPV (PL)",   est = h0$th_pl, n = h0$nc))   
g3 <- ggplot(est, aes(x = est, colour = metodo)) +   
  geom_density(show.legend = TRUE, key_glyph = "path") +
  geom_vline(aes(xintercept = theta), linetype = "dashed") +  # linha tracejada no valor verdadeiro de theta
  facet_wrap(~ n + theta, labeller = label_bquote(rows = list(theta == .(theta), n == .(n)))) +       # um painel por cenário
  labs(y = NULL, x = TeX("$\\hat{\\theta} - \\theta$"), colour = "M\u00e9todo") +
  theme(legend.key.size = unit(0.5, "cm"), strip.text.y = element_text(size = 10))

ggsave(file.path(PASTA_SAIDA, "fig2_estimativas.png"), g3, width = 10, height = 7, dpi = 150)

# ---- Figura 3: curvas de poder (taxa de rejeição vs theta verdadeiro) ----
pod <- do.call(rbind, lapply(COLS_STAT, function(cn) {     # formato longo da tabela de taxas de rejeição
  p <- strsplit(cn, "_")[[1]]                     # separa o nome da estatística em teste e tipo
  data.frame(n = tab_rej$nr, delta = tab_rej$delta, theta = tab_rej$theta0,                                      # afastamento delta = theta verdadeiro - theta0
             teste = factor(rot_teste[[p[1]]], levels = rot_teste),      # teste
             tipo  = factor(rot_tipo[[p[2]]], levels = rot_tipo),        # tipo de verossimilhança
             taxa  = tab_rej[[cn]])    # taxa de rejeição
}))                                        

g4 <- ggplot(pod, aes(x = delta, y = taxa, colour = tipo)) +        # curva de poder de cada teste (x = afastamento)
  geom_line(position = position_dodge(width = 0.03)) + geom_point(size = 1, position = position_dodge(width = 0.03)) +            # linhas com pontos
  geom_hline(yintercept = ALFA, linetype = "dashed") +      # nível nominal
  geom_vline(xintercept = 0, linetype = "dotted") +             # delta = 0 corresponde a H0 verdadeira
  facet_grid(theta + n ~ teste,
             labeller = label_bquote(rows = list(theta == .(theta), n == .(n)))) + # linhas = (theta, n); colunas = teste                    # linhas = cenário; colunas = tipo de verossimilhança
  labs(x = TeX("$\\Delta"), y = TeX("$\\beta(\\theta)"), colour = "Método") +
  theme(legend.key.size = unit(0.5, "cm"), strip.text.y = element_text(size = 12))
  
ggsave(file.path(PASTA_SAIDA, "fig3_poder.png"), g4, width = 9, height = 11, dpi = 150) 

# g4 <- ggplot(pod[pod$n == 4,], aes(x = delta, y = taxa, colour = tipo)) +        # curva de poder de cada teste (x = afastamento)
#   geom_line(position = position_dodge(width = 0.03)) + geom_point(size = 1, position = position_dodge(width = 0.03)) +            # linhas com pontos
#   geom_hline(yintercept = ALFA, linetype = "dashed") +      # nível nominal
#   geom_vline(xintercept = 0, linetype = "dotted") +             # delta = 0 corresponde a H0 verdadeira
#   facet_grid(theta ~ teste, labeller = label_bquote(rows = theta == . (theta))) +                     # linhas = cenário; colunas = tipo de verossimilhança
#   labs(x = TeX("$\\Delta"), y = TeX("$\\beta(\\theta)"), colour = "Função")
# 
# g5 <- ggplot(pod[pod$n == 5,, drop=FALSE], aes(x = delta, y = taxa, colour = tipo)) +        # curva de poder de cada teste (x = afastamento)
#   geom_line(position = position_dodge(width = 0.03)) + geom_point(size = 1, position = position_dodge(width = 0.03)) +            # linhas com pontos
#   geom_hline(yintercept = ALFA, linetype = "dashed") +      # nível nominal
#   geom_vline(xintercept = 0, linetype = "dotted") +             # delta = 0 corresponde a H0 verdadeira
#   facet_grid(theta ~ teste, labeller = label_bquote(rows = theta == . (theta))) +                     # linhas = cenário; colunas = tipo de verossimilhança
#   labs(x = TeX("$\\Delta"), y = TeX("$\\beta(\\theta)"), colour = "Função")
       
# ggsave(file.path(PASTA_SAIDA, "fig3_poder_n4.png"), g4, width = 9, height = 8, dpi = 150) 
# ggsave(file.path(PASTA_SAIDA, "fig3_poder_n5.png"), g5, width = 9, height = 8, dpi = 150) 

cat("Arquivos salvos em:", normalizePath(PASTA_SAIDA), "\n")   # mensagem final com o caminho da pasta

