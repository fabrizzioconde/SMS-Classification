# ==============================================================================
#  Tabelas LaTeX de gVI e pVI dos SNPs causais — Bases 1, 2 e Simulação 6
# ==============================================================================
#  Este script NÃO treina Florestas Aleatórias. Ele apenas LÊ os objetos já
#  gravados pelo pipeline do SMS nos arquivos .RData e formata as tabelas.
#
#  POR QUE ASSIM ------------------------------------------------------------
#  A versão anterior deste script treinava uma RF própria, do zero, a partir
#  do dados.csv. Essa RF não reproduzia a do pipeline, por duas razões:
#
#    (i)  não passava o argumento 'mtry', de modo que o randomForest adotava
#         o padrão floor(sqrt(p)) = 10, enquanto o pipeline usa mtry = p = 100
#         (valor herdado de Oliveira (2015), p. 157);
#    (ii) usava set.seed(42), enquanto o pipeline usa set.seed(1).
#
#  O parâmetro 'mtry' não altera apenas a acurácia da floresta: ele muda
#  qualitativamente o ranking de importância. Sob mtry = 10, SNPs não
#  informativos vencem divisões por ausência de concorrentes fortes e acumulam
#  redução de impureza espúria, afundando marcadores causais de efeito
#  moderado. Exemplo concreto: o SNP6 da Base 1 balanceada aparecia em 71º
#  lugar sob mtry = 10, mas está em 11º na RF do pipeline (mtry = 100).
#
#  A consequência era grave: as tabelas geradas aqui contradiziam os
#  resultados do próprio SMS. Com rank 71, o SNP6 seria eliminado na etapa de
#  corte (que retém entre 20 e 50 SNPs) e jamais poderia figurar no conjunto
#  final — mas ele figura, porque na RF real está em 11º.
#
#  Como o pipeline treina a RF com importance = TRUE, o objeto 'imp' salvo nos
#  .RData JÁ CONTÉM os dois índices (MeanDecreaseGini e MeanDecreaseAccuracy),
#  calculados na configuração correta. Recalculá-los aqui era, portanto,
#  redundante — e a redundância foi justamente o que permitiu a divergência.
#  Lendo os .RData, a divergência torna-se impossível por construção: não há
#  uma segunda floresta para sair de sincronia com a primeira.
# ==============================================================================

raiz <- "D:/Dropbox/SMS - Classificação/Códigos em R/Códigos usados no TCC/TCC - Izabela/simulations"

# ------------------------------------------------------------------------------
#  Lê gVI/pVI do .RData do pipeline e devolve a tabela de importâncias
# ------------------------------------------------------------------------------
le_importancia <- function(pasta, rdata, causais) {
  caminho <- file.path(raiz, pasta, rdata)
  if (!file.exists(caminho)) {
    stop(sprintf("Arquivo não encontrado: %s\n  Execute antes o script do cenário correspondente.", caminho))
  }
  e <- new.env()
  load(caminho, envir = e)

  if (!exists("imp", envir = e)) stop(sprintf("Objeto 'imp' ausente em %s", caminho))
  imp <- get("imp", envir = e)

  # Confere que a floresta lida é mesmo a do pipeline
  if (exists("RF", envir = e)) {
    RF <- get("RF", envir = e)
    cat(sprintf("  RF do pipeline: mtry = %d, ntree = %d\n", RF$mtry, RF$ntree))
  }
  ct <- if (exists("corte", envir = e)) unlist(get("corte", envir = e)) else NA

  g <- imp[, "MeanDecreaseGini"]
  p <- imp[, "MeanDecreaseAccuracy"]
  snp <- gsub("^data\\.", "", rownames(imp))

  df_imp <- data.frame(
    SNP      = snp,
    gVI      = round(g, 3),
    pVI      = round(p, 3),
    rank_gVI = as.integer(rank(-g)),
    rank_pVI = as.integer(rank(-p)),
    causal   = snp %in% causais,
    stringsAsFactors = FALSE
  )
  df_imp <- df_imp[order(df_imp$rank_gVI), ]

  sp <- cor(g, p, method = "spearman")
  cat(sprintf("  n SNPs = %d | Spearman gVI vs pVI = %.3f\n", nrow(df_imp), sp))
  if (!all(is.na(ct))) {
    cat(sprintf("  pontos de corte por kernel: %s\n", paste(ct, collapse = ", ")))
  }
  attr(df_imp, "spearman") <- sp
  attr(df_imp, "corte")    <- ct
  df_imp
}

# ------------------------------------------------------------------------------
#  Imprime no console apenas os SNPs causais
# ------------------------------------------------------------------------------
tabela_causais <- function(df_imp) {
  dc <- df_imp[df_imp$causal, ]
  dc <- dc[order(dc$rank_gVI), ]
  print(dc[, c("SNP", "gVI", "rank_gVI", "pVI", "rank_pVI")], row.names = FALSE)
  cat("\n")
  invisible(dc)
}

# ------------------------------------------------------------------------------
#  Gera o código LaTeX da tabela
# ------------------------------------------------------------------------------
num <- function(x) {
  s <- formatC(abs(x), format = "f", digits = 3, decimal.mark = ",")
  if (x < 0) paste0("$-", s, "$") else s
}

latex_causais <- function(dc, caption, label, rho, corte) {
  cat(sprintf("\n%%---- LaTeX: %s ----\n", label))
  cat("\\begin{table}[H]\n\\centering\n")
  cat(sprintf("\\caption{%s}\n", caption))
  cat(sprintf("\\label{%s}\n", label))
  cat("\\small\n\\renewcommand{\\arraystretch}{1.3}\n")
  cat("\\begin{tabular}{L{2.2cm}|C{1.5cm}|C{1.5cm}|C{1.5cm}|C{1.5cm}}\n")
  cat("\\hline\n")
  cat("\\textbf{SNP} & \\textbf{gVI} & \\textbf{Rank gVI} & \\textbf{pVI} & \\textbf{Rank pVI} \\\\\n")
  cat("\\hline\n")
  for (i in seq_len(nrow(dc))) {
    r <- dc[i, ]
    cat(sprintf("%s & %s & %d & %s & %d \\\\\n",
                r$SNP, num(r$gVI), r$rank_gVI, num(r$pVI), r$rank_pVI))
  }
  cat("\\hline\n")
  cat(sprintf(paste0("\\multicolumn{5}{L{10cm}}{\\footnotesize\\textit{",
                     "Rank calculado sobre todos os 100 SNPs, a partir da RF do \\textit{pipeline} ",
                     "($\\texttt{mtry}=p$). Correlação de Spearman entre os dois rankings ",
                     "completos: $\\rho = %s$. Pontos de corte por kernel: %s.}} \\\\\n"),
              sub("\\.", "{,}", formatC(rho, format = "f", digits = 3)),
              paste(corte, collapse = ", ")))
  cat("\\hline\n")
  cat("\\end{tabular}\n\\end{table}\n")
}

processa <- function(rotulo, pasta, rdata, caption, label, causais = paste0("SNP", 1:8)) {
  cat(sprintf("=== %s ===\n", rotulo))
  d  <- le_importancia(pasta, rdata, causais)
  dc <- tabela_causais(d)
  latex_causais(dc, caption, label, attr(d, "spearman"), attr(d, "corte"))
  cat("\n")
}

# ==============================================================================
#  BASE 1 — Balanceada (500/500)
# ==============================================================================
processa("BASE 1 BALANCEADA",
  "SMS_Completo_Acuracia_1_Base_Balanceada_Validacao_Balanceada", "SMS_acuracia_1.RData",
  paste0("gVI (\\textit{Mean Decrease in Gini}) e pVI (\\textit{Mean Decrease in Accuracy}) ",
         "dos 8 SNPs causais da Base de Dados~1 (efeitos marginais independentes, ",
         "base balanceada 500/500, $p=100$, \\texttt{ntree=4000}, $\\texttt{mtry}=p=100$, ",
         "base bruta sem SMOTE-NC)."),
  "tab:gvi_pvi_base1_bal")

# ==============================================================================
#  BASE 1 — Desbalanceada (800/200)
# ------------------------------------------------------------------------------
#  Nota: as pastas 'Base_Desbalanceada_Validacao_Desbalanceada' e
#  'Desbalanceada_CV_estrat_SMOTE' compartilham a MESMA base simulada
#  (beta0 = -9,9757) e produzem RFs idênticas — verificado. A RF é treinada
#  sobre a base bruta, antes de qualquer aplicação de SMOTE-NC.
# ==============================================================================
processa("BASE 1 DESBALANCEADA",
  "SMS_Completo_Acuracia_1_Base_Desbalanceada_Validacao_Desbalanceada", "SMS_acuracia_1.RData",
  paste0("gVI (\\textit{Mean Decrease in Gini}) e pVI (\\textit{Mean Decrease in Accuracy}) ",
         "dos 8 SNPs causais da Base de Dados~1 (efeitos marginais independentes, ",
         "base desbalanceada 800/200, $p=100$, \\texttt{ntree=4000}, $\\texttt{mtry}=p=100$, ",
         "base bruta sem SMOTE-NC)."),
  "tab:gvi_pvi_base1")

# ==============================================================================
#  BASE 2 — Balanceada (500/500)
# ==============================================================================
processa("BASE 2 BALANCEADA",
  "SMS_Completo_Acuracia_2_Balanceada_Validacao_Balanceada", "SMS_acuracia_2.RData",
  paste0("gVI (\\textit{Mean Decrease in Gini}) e pVI (\\textit{Mean Decrease in Accuracy}) ",
         "dos 8 SNPs causais da Base de Dados~2 (efeitos agrupados e interações epistáticas, ",
         "base balanceada 500/500, $p=100$, \\texttt{ntree=4000}, $\\texttt{mtry}=p=100$, ",
         "base bruta sem SMOTE-NC)."),
  "tab:gvi_pvi_base2_bal")

# ==============================================================================
#  BASE 2 — Desbalanceada (800/200)
# ==============================================================================
processa("BASE 2 DESBALANCEADA",
  "SMS_Completo_Acuracia_2_Base_Desbalanceada_Validacao_Desbalanceada", "SMS_acuracia_2.RData",
  paste0("gVI (\\textit{Mean Decrease in Gini}) e pVI (\\textit{Mean Decrease in Accuracy}) ",
         "dos 8 SNPs causais da Base de Dados~2 (efeitos agrupados e interações epistáticas, ",
         "base desbalanceada 800/200, $p=100$, \\texttt{ntree=4000}, $\\texttt{mtry}=p=100$, ",
         "base bruta sem SMOTE-NC)."),
  "tab:gvi_pvi_base2")

# ==============================================================================
#  SIMULAÇÃO 6 (Base 3)
# ------------------------------------------------------------------------------
#  Usa o .RData da pasta de execução única (SMS_Oliveira2015_Sim6_Desbal_SMOTE_F1),
#  cuja base é byte a byte idêntica à 'dados_sim6_base_unica.csv' empregada na
#  pasta 1base10exec — verificado por diff. A versão anterior deste script lia o
#  'comparacao_gVI_pVI.csv' daquela pasta, gerado por uma RF com mtry padrão.
# ==============================================================================
processa("SIMULAÇÃO 6 (BASE 3)",
  "SMS_Oliveira2015_Sim6_Desbal_SMOTE_F1", "SMS_sim6_oliveira2015.RData",
  paste0("gVI (\\textit{Mean Decrease in Gini}) e pVI (\\textit{Mean Decrease in Accuracy}) ",
         "dos 8 SNPs causais da Simulação~6 de \\citeonline{Oliveira2015} ",
         "(efeitos marginais e epistáticos, base desbalanceada 862/138, $p=100$, ",
         "\\texttt{ntree=4000}, $\\texttt{mtry}=p=100$, base bruta sem SMOTE-NC)."),
  "tab:gvi_pvi_sim6")

cat("==============================================================\n")
cat("Tabelas geradas a partir dos objetos do pipeline (sem retreinar RF).\n")
cat("==============================================================\n")
