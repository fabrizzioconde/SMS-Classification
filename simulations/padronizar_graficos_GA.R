# =============================================================================
#  Padronização dos gráficos de evolução do GA
# =============================================================================
#  Regera os gráficos de evolução do GA de todos os cenários a partir dos
#  objetos já salvos nos arquivos .RData -- NÃO reexecuta o pipeline SMS
#  (Random Forest, corte por SVM e GA). Apenas replota.
#
#  Motivação:
#   1) PADRÃO VISUAL. Os cenários 1--10 usavam o tema cinza padrão do ggplot2,
#      sem rótulos acentuados, com linhas de espessura 2. O cenário 11
#      (Simulação 6 de Oliveira) usava theme_bw(). Este script uniformiza todos
#      pelo padrão do cenário 11 (fundo branco), que é o mais legível em
#      impressão e o único correto (ver item 2).
#
#   2) CORREÇÃO DE BUG. O código original dos cenários 1--10 montava o
#      data.frame assim:
#
#         Aptidao      = c(mean_fitness, median_fitness, best_fitness)
#         Estatisticas = c(rep("Mediana", n), rep("Média", n), rep("Melhor", n))
#
#      Os valores estão na ordem (média, mediana, melhor), mas os rótulos na
#      ordem (mediana, média, melhor). Resultado: as séries "Média" e "Mediana"
#      apareciam TROCADAS na legenda. O cenário 11 já estava correto.
#      Verificação: em GA::ga, os campos de @summary são
#      [max | mean | q3 | median | q1 | min], de modo que a coluna 2 é a média
#      e a coluna 4 é a mediana.
#
#  Os PDFs originais são preservados em backup_graficos_GA_originais/.
# =============================================================================

suppressMessages({
  library(GA)
  library(ggplot2)
})

# Executar a partir da pasta 'simulations' (ou ajustar 'raiz' abaixo).
raiz <- getwd()

# ---- Padrão visual único (o do cenário 11) ----------------------------------
plot_ga <- function(ga_obj, arquivo, rotulo_y) {
  geracao <- seq_len(ga_obj@iter)
  s       <- ga_obj@summary   # colunas: max | mean | q3 | median | q1 | min

  df <- data.frame(
    Geracao     = rep(geracao, 3),
    Aptidao     = c(s[, 2], s[, 4], s[, 1]),                 # média, mediana, melhor
    Estatistica = rep(c("Média", "Mediana", "Melhor"),       # rótulos na MESMA ordem
                      each = length(geracao))
  )

  p <- ggplot(df, aes(x = Geracao, y = Aptidao, group = Estatistica)) +
    geom_line(aes(colour = Estatistica, linetype = Estatistica), linewidth = 1.2) +
    geom_point(size = 1.5) +
    scale_x_continuous(breaks = geracao) +
    labs(x = "Geração", y = rotulo_y) +
    theme_bw()

  pdf(file = arquivo, height = 5, width = 9)
  print(p)
  dev.off()
}

# ---- Cenários a padronizar --------------------------------------------------
# Ordem dos kernels na lista GA: 1=Linear, 2=Radial 0.001, 3=Radial 0.01,
#                                4=Radial 0.1, 5=Radial 1.0
sufixos <- c("linear", "radial_0001", "radial_001", "radial_01", "radial_1")

tarefas <- list(
  list(rdata = "SMS_acuracia_1.RData", tag = "ACC", ylab = "Acurácia (fitness)"),
  list(rdata = "SMS_acuracia_2.RData", tag = "ACC", ylab = "Acurácia (fitness)"),
  list(rdata = "SMS_f1_1.RData",       tag = "F1",  ylab = "F1 Score (fitness)"),
  list(rdata = "SMS_f1_2.RData",       tag = "F1",  ylab = "F1 Score (fitness)")
)

pastas <- list.dirs(raiz, recursive = FALSE)
pastas <- pastas[grepl("SMS_Completo_", basename(pastas))]

dir_bkp <- file.path(raiz, "backup_graficos_GA_originais")
dir.create(dir_bkp, showWarnings = FALSE)

total <- 0
for (pasta in pastas) {
  nome_pasta <- basename(pasta)
  for (tf in tarefas) {
    caminho_rdata <- file.path(pasta, tf$rdata)
    if (!file.exists(caminho_rdata)) next

    e <- new.env()
    load(caminho_rdata, envir = e)
    if (!exists("GA", envir = e)) {
      cat(sprintf("  [!] %s / %s: objeto 'GA' ausente\n", nome_pasta, tf$rdata))
      next
    }
    ga_lista <- get("GA", envir = e)

    for (i in seq_along(sufixos)) {
      arq <- file.path(pasta, sprintf("Grafico_GA_SVM_%s_%s.pdf", sufixos[i], tf$tag))
      if (!file.exists(arq)) next

      # backup do original (apenas na primeira execução)
      bkp <- file.path(dir_bkp, sprintf("%s__%s", nome_pasta, basename(arq)))
      if (!file.exists(bkp)) file.copy(arq, bkp)

      plot_ga(ga_lista[[i]], arq, tf$ylab)
      total <- total + 1
      cat(sprintf("  ok  %s / %s\n", nome_pasta, basename(arq)))
    }
  }
}

cat(sprintf("\n%d gráficos regerados no padrão único.\n", total))
cat(sprintf("Originais preservados em: %s\n", dir_bkp))
