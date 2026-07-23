# Base 1 Desbalanceada — Validação Estratificada (sem SMOTE)

Re-execução **limpa** do experimento SMS na Base 1 desbalanceada (800/200), com
**validação cruzada estratificada** e **sem SMOTE**, otimizando por **Acurácia**.

## Motivação

A tabela "Base Desbalanceada, Validação Estratificada" do relatório (Tabela 26)
estava, por erro de transcrição, **duplicando** os dados da tabela não
estratificada. Esta re-execução gera os dados **corretos** da rodada
estratificada para essa base.

## O que difere das pastas já existentes

- Em relação a `SMS_Completo_Acuracia_1_Base_Desbalanceada_Validacao_Desbalanceada`
  (não estratificada): a **única** mudança é a criação dos *folds* da validação
  cruzada — de aleatória (`matrix(sample(index), ncol = folds)`) para
  **estratificada** (proporção de classes preservada em cada *fold*). A base
  gerada é idêntica (`set.seed(123)`), isolando o efeito do protocolo.
- Em relação a `SMS_Completo_Acuracia_1_Base_Desbalanceada_Validacao_Balanceada`
  (estratificada da versão original): aquele script aplicava **SMOTE global**
  embutido; aqui o SMOTE é **removido**, obtendo estratificação pura. As seleções
  resultantes coincidem, confirmando que o SMOTE daquela pasta era inócuo sobre a
  saída reportada.

## Resultado principal

Na Base 1 desbalanceada, a validação estratificada **supera** a não estratificada
no F1 das Variáveis em **quatro dos cinco** *kernels* (empate no `γ = 0,001`):
por exemplo, `γ = 1,0` com F1 Var. = 82,4% contra 62,5%, e o Linear reduzido de
53 para 32 SNPs sem perda de cobertura.

## Arquivos

- `SMS_classificacao_1_Acuracia_Base_Desbalanceada_Validacao_Estratificada_sem_SMOTE.R`
  — script principal (folds estratificados, sem SMOTE).
- `calc_acobs.R`, `acobs_exato.R` — cálculo da coluna *Ac. Obs.* dos conjuntos
  selecionados, replicando exatamente a metodologia do gerador de tabelas do
  relatório (validado por reproduzir os valores da tabela não estratificada).
- `my_output_SMS_CLASSIF_ACC_1.txt` — seleções por *kernel*, união/interseção e
  medidas de otimalidade.
- `dados.csv` — base simulada usada (idêntica à da rodada não estratificada).
- `rank_Random_Forest_CLASSIF.txt`, `rank_global_classif/` — ordenação da RF.
- `Grafico_*.pdf` — curvas de corte do SVM e evolução do GA por *kernel*.
