suppressMessages(library(e1071))
setwd(Sys.getenv("WD"))
d <- read.csv("dados.csv"); names(d) <- gsub("data.","",names(d),fixed=TRUE)

sanitize_predictors <- function(df, target="fenotipo"){
  pcols <- setdiff(names(df), target)
  for(nm in pcols){
    if(is.list(df[[nm]])) df[[nm]] <- vapply(df[[nm]], function(z) if(length(z)==1) as.numeric(z) else NA_real_, numeric(1))
    if(is.factor(df[[nm]])) df[[nm]] <- as.numeric(as.character(df[[nm]]))
    else if(is.character(df[[nm]])){ suppressWarnings(tmp <- as.numeric(df[[nm]])); df[[nm]] <- tmp }
  }; df }
prepara_cls <- function(df){ if("prob"%in%names(df)) df$prob<-NULL; df$fenotipo<-factor(df$fenotipo,levels=c(0,1)); df }

cv_core <- function(data, folds, gamma, cost, kernel, idx){
  acc<-numeric(folds)
  for(i in 1:folds){
    test_idx<-which(idx==i); train_idx<-which(idx!=i)
    tr<-na.omit(data[train_idx,,drop=FALSE]); te<-na.omit(data[test_idx,,drop=FALSE])
    tr<-sanitize_predictors(tr); te<-sanitize_predictors(te)
    Xtr<-as.matrix(tr[,setdiff(names(tr),"fenotipo"),drop=FALSE]); ytr<-tr$fenotipo
    Xte<-as.matrix(te[,setdiff(names(te),"fenotipo"),drop=FALSE]); yt<-factor(te$fenotipo,levels=c("0","1"))
    fit<-svm(x=Xtr,y=ytr,kernel=kernel,gamma=gamma,cost=cost,type="C-classification",scale=TRUE)
    yp<-factor(predict(fit,Xte),levels=c("0","1"))
    cm<-table(Truth=yt,Pred=yp)
    TP<-ifelse("1"%in%rownames(cm)&&"1"%in%colnames(cm),cm["1","1"],0); TN<-ifelse("0"%in%rownames(cm)&&"0"%in%colnames(cm),cm["0","0"],0)
    FP<-ifelse("0"%in%rownames(cm)&&"1"%in%colnames(cm),cm["0","1"],0); FN<-ifelse("1"%in%rownames(cm)&&"0"%in%colnames(cm),cm["1","0"],0)
    acc[i]<-(TP+TN)/max(1,TP+TN+FP+FN)
  }; mean(acc) }

folds_strat <- function(data, folds){ set.seed(123); n<-nrow(data); idx<-numeric(n)
  for(cl in levels(as.factor(data$fenotipo))){ ci<-which(data$fenotipo==cl); cs<-sample(ci); fa<-rep(1:folds,length.out=length(ci)); for(j in seq_along(ci)) idx[cs[j]]<-fa[j] }; idx }
folds_nonstrat <- function(data, folds){ set.seed(123); n<-nrow(data); index<-1:n; geral<-matrix(sample(index),ncol=folds,byrow=TRUE); idx<-numeric(n); for(i in 1:folds) idx[geral[,i]]<-i; idx }

acc_obs <- function(snps, gamma, kernel, strat=TRUE){
  sub<-prepara_cls(d[,c(paste0("SNP",snps),"fenotipo")])
  idx<-if(strat) folds_strat(sub,10) else folds_nonstrat(sub,10)
  round(100*cv_core(sub,10,gamma,1,kernel,idx),2) }

# --- Seleções ESTRATIFICADAS (minha rodada) -> nova Tabela 26 ---
cat("=== Ac. Obs. ESTRATIFICADA (nova Tabela 26) ===\n")
cat("Linear      :", acc_obs(c(5,2,8,7,1,4,3,36,59,50,68,43,76,24,20,71,65,11,92,60,87,56,72,31,44,53,25,69,49,94,6,52), 0, "linear", TRUE), "\n")
cat("Radial 0.001:", acc_obs(c(5,3,36,59,50,43,76,24,65,92,60), 0.001, "radial", TRUE), "\n")
cat("Radial 0.01 :", acc_obs(c(5,1,4,3,50,43,20,65,11,92,60), 0.01, "radial", TRUE), "\n")
cat("Radial 0.1  :", acc_obs(c(5,2,8,7,1,4,50,24,20), 0.1, "radial", TRUE), "\n")
cat("Radial 1.0  :", acc_obs(c(5,2,8,7,1,4,3,36,92), 1.0, "radial", TRUE), "\n")

# --- VALIDAÇÃO: seleções NÃO estratif. (Tabela 27) devem dar 87.40 e 84.60 ---
cat("\n=== VALIDAÇÃO (não estrat., deve bater com Tabela 27: R0.1=87.40, R1=84.60) ===\n")
cat("Radial 0.1  :", acc_obs(c(1,2,4,5,7,8,11,20,24,50), 0.1, "radial", FALSE), "\n")
cat("Radial 1.0  :", acc_obs(c(1,2,5,7,8,20,24,71), 1.0, "radial", FALSE), "\n")
