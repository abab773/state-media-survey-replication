# From the repository root: Rscript --vanilla reproduce.R path/to/Data/clean.RData
# This script reads the published clean object. It never writes to the input path.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L || !file.exists(args[1])) stop("Supply the path to Data/clean.RData")
if(!requireNamespace("estimatr",quietly=TRUE)) stop("Install estimatr first")
source("R/functions.R",encoding="UTF-8")
B <- 100000L
seed <- 999L
env <- new.env()
load(args[1],envir=env)
stopifnot(exists("clean",envir=env,inherits=FALSE))
full <- as.data.frame(env$clean[!is.na(env$clean$treatment),])
stopifnot(nrow(full)==6276,all(complete.cases(full[c("country","gender","age","education",
 "national_pride","leftright")])),sum(!is.na(full$econ_model))==5946)
dir.create("results",showWarnings=FALSE)
save_table <- function(x,file) {
  write.csv(x,file.path("results",paste0(file,".csv")),row.names=FALSE)
  print(x,digits=4,row.names=FALSE)
}

# Table 1. Treatment effects relative to nature clips, plus C + U - 2*control.
arm <- function(d) {
  d$country <- factor(d$country)
  d$treatment <- factor(d$treatment,levels=c("Control","China","USA","Competition"))
  X <- model.matrix(~treatment+country+gender+age+education+national_pride+leftright,d)
  y <- d$econ_model
  keep <- !is.na(y)
  R <- rbind(China=c(1,0,0),US=c(0,1,0),Both=c(0,0,1),Asymmetry=c(1,1,0))
  J <- match(c("treatmentChina","treatmentUSA","treatmentCompetition"),colnames(X))
  K <- function(x) solve(crossprod(x),t(x))
  x <- X[keep,,drop=FALSE]
  k <- K(x)
  H <- R%*%k[J,,drop=FALSE]
  b <- drop(H%*%y[keep])
  # Apply the coefficients first to avoid building an n-by-n projection matrix.
  v <- (y[keep]-drop(x%*%(k%*%y[keep])))^2/(1-rowSums(x*t(k)))
  se <- sqrt(drop((H^2)%*%v))
  half <- qt(.975,nrow(x)-ncol(x))*se
  # Each missing item can take any legal value. Keep observed values fixed.
  h <- R%*%K(X)[J,,drop=FALSE]
  endpoint <- function(side) apply(h,1,function(w)
    sum(w*ifelse(keep,y,ifelse(w*side>0,6,1))))
  data.frame(group=rownames(R),estimate=b,hc2=se,lower=b-half,upper=b+half,
             bound_low=endpoint(-1),bound_high=endpoint(1),row.names=NULL)
}
save_table(arm(full),"table1")
removed <- sapply(unique(full$country),function(g) arm(full[full$country!=g,])$estimate[4])
save_table(data.frame(minimum=min(removed),maximum=max(removed)),"country_range")

# Table 2. First letter of a cell is Chinese, second is American.
d <- full[full$treatment=="Competition",]
stopifnot(nrow(d)==1531,all(grepl("^us_(pol|econ)[12]$",d$video1)),
          all(grepl("^china_(pol|econ)[12]$",d$video2)))
d$cn <- as.integer(grepl("econ",d$video2))
d$us <- as.integer(grepl("econ",d$video1))
d$cell <- factor(cols[1+d$cn+2*d$us],levels=cols)
d$answered <- as.integer(!is.na(d$econ_model))
e <- d[d$answered==1,]
stopifnot(nrow(e)==1456)
save_table(data.frame(cell=cols,assigned=as.vector(table(d$cell)),
          n=as.vector(table(e$cell)),mean=as.vector(tapply(e$econ_model,e$cell,mean))),"table2")
e$score <- e$econ_model
est <- do.call(rbind,lapply(names(forms),function(s)fit_check(e,forms[[s]],s)))
est$holm4 <- ave(est$p,est$spec,FUN=holm_check)
save_table(est,"factorial")
clips <- sort(unique(c(d$video1,d$video2)))
omitted <- do.call(rbind,lapply(clips,function(k) {
  a <- e[e$video1!=k & e$video2!=k,]
  data.frame(omit=k,fit_check(a,forms$unadjusted,"unadjusted")[1,])
}))
save_table(omitted,"omit_clip")
ri <- randomization(d,est)
stopifnot(nrow(ri$blocks)==76,all(ri$blocks$mixed))
save_table(ri$summary,"randomization")

# Figure 1. Compare effects on the same respondents. Verify the covariance
# from individual differences against the joint sandwich calculation.
a <- d[complete.cases(d[outcomes]),]
stopifnot(nrow(a)==1452)
specificity <- function(s) {
  ref <- joint(a,forms[[s]])
  result <- do.call(rbind,lapply(seq_len(nrow(W)),function(i) {
    b <- W[i,]
    a$score <- drop(as.matrix(a[outcomes])%*%b)
    z <- fit_check(a,forms[[s]],s)[1,]
    stopifnot(abs(z$estimate-sum(b*ref$est))<1e-8,
              abs(z$hc2^2-drop(b%*%ref$V%*%b))<1e-8)
    bounds <- limits(d,forms[[s]],b)
    data.frame(target=rownames(W)[i],z,bound_low=bounds[1],bound_high=bounds[2])
  }))
  result$holm2 <- c(rep(NA_real_,3),holm_check(result$p[4:5]))
  result$holm5 <- holm_check(result$p)
  result
}
save_table(do.call(rbind,lapply(names(forms),specificity)),"figure1")
writeLines(capture.output(sessionInfo()),"results/session.txt")
