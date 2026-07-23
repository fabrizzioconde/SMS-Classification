suppressMessages(library(e1071))
d <- read.csv(file.path(Sys.getenv("WD"),"dados.csv")); names(d) <- gsub("data.","",names(d),fixed=TRUE)

vcc <- function(df, folds=10, gamma=0.01, cost=1.0, kernel=c("linear","radial")){
  df$fenotipo <- as.factor(df$fenotipo); kernel <- match.arg(kernel)
  n <- nrow(df); set.seed(123); idx <- sample(rep(1:folds, length.out=n))
  accs <- numeric(folds)
  for(k in 1:folds){
    te <- which(idx==k); tr <- which(idx!=k)
    train <- df[tr,,drop=FALSE]; test <- df[te,,drop=FALSE]
    if(kernel=="linear") fit <- svm(fenotipo~., data=train, type="C-classification", kernel="linear", cost=cost, scale=TRUE)
    else fit <- svm(fenotipo~., data=train, type="C-classification", kernel="radial", cost=cost, gamma=gamma, scale=TRUE)
    pr <- predict(fit, newdata=test); tab <- table(pred=pr, obs=test$fenotipo)
    accs[k] <- sum(diag(tab))/sum(tab)
  }; round(100*mean(accs),2) }

ac <- function(snps, gamma, kernel){ sub <- d[, c(paste0("SNP",snps), "fenotipo")]; vcc(sub, 10, gamma, 1.0, kernel) }

cat("=== VALIDACAO (nao-estrat, Tabela 27; alvo: 80.50/80.00/80.10/87.40/84.60) ===\n")
cat("Linear      :", ac(c(1,2,3,4,5,6,7,8,9,10,11,13,14,16,17,20,22,24,28,31,33,35,36,43,47,49,50,52,53,54,55,56,59,60,63,65,66,67,68,69,71,72,73,75,76,77,84,87,88,89,92,94,97),0.01,"linear"),"\n")
cat("Radial 0.001:", ac(c(3,5,24,36,43,50,59,60,65,76,92),0.001,"radial"),"\n")
cat("Radial 0.01 :", ac(c(1,2,3,4,5,6,7,8,9,10,11,14,16,17,20,22,24,25,26,28,31,32,33,35,36,39,43,44,47,49,50,52,53,54,55,56,58,59,60,63,65,66,68,69,71,72,73,75,76,77,82,83,84,85,86,87,92,94,99,100),0.01,"radial"),"\n")
cat("Radial 0.1  :", ac(c(1,2,4,5,7,8,11,20,24,50),0.1,"radial"),"\n")
cat("Radial 1.0  :", ac(c(1,2,5,7,8,20,24,71),1.0,"radial"),"\n")

cat("\n=== NOVA TABELA 26 (estratificada, Ac. Obs.) ===\n")
cat("Linear      :", ac(c(5,2,8,7,1,4,3,36,59,50,68,43,76,24,20,71,65,11,92,60,87,56,72,31,44,53,25,69,49,94,6,52),0.01,"linear"),"\n")
cat("Radial 0.001:", ac(c(5,3,36,59,50,43,76,24,65,92,60),0.001,"radial"),"\n")
cat("Radial 0.01 :", ac(c(5,1,4,3,50,43,20,65,11,92,60),0.01,"radial"),"\n")
cat("Radial 0.1  :", ac(c(5,2,8,7,1,4,50,24,20),0.1,"radial"),"\n")
cat("Radial 1.0  :", ac(c(5,2,8,7,1,4,3,36,92),1.0,"radial"),"\n")
