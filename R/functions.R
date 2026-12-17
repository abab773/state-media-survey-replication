# Functions used in the paper. All outcomes run from 1 (US) to 6 (China).
# The two factors are indicators of assignment to an economic clip.
cols <- c("PP","EP","PE","EE") # China first, USA second; P politics, E economy
L <- rbind(average=c(0,1,0,.5), US_political=c(0,1,0,0),
           US_economic=c(0,1,0,1), interaction=c(0,0,0,1))
colnames(L) <- c("(Intercept)","cn","us","cn:us")
A <- rbind(average=c(-.5,.5,-.5,.5), US_political=c(-1,1,0,0),
           US_economic=c(0,0,-1,1), interaction=c(1,-1,-1,1))
colnames(A) <- cols

fit_check <- function(d,formula,spec) {
  x <- model.matrix(formula,d)
  y <- model.response(model.frame(formula,d))
  stopifnot(nrow(x)==nrow(d),length(y)==nrow(d),!anyNA(y))
  fit <- estimatr::lm_robust(formula,data=d,se_type="HC2")
  j <- match(colnames(L),colnames(x))
  stopifnot(identical(colnames(x),names(coef(fit))),!anyNA(j),fit$nobs==nrow(d))
  est <- drop(L%*%coef(fit)[j])
  V <- L%*%vcov(fit)[j,j]%*%t(L)
  se <- sqrt(diag(V))
  df <- nrow(x)-ncol(x)
  # Independent QR and influence weights, including the shared covariance.
  q <- qr(x)
  stopifnot(q$rank==ncol(x),all(q$pivot==seq_len(ncol(x))),all(fit$df==df))
  Q <- qr.Q(q)
  K <- backsolve(qr.R(q),t(Q))
  H <- L%*%K[j,]
  e <- drop(y-x%*%(K%*%y))
  v <- e^2/(1-rowSums(Q^2))
  stopifnot(max(abs(est-H%*%y))<1e-8,max(abs(V-tcrossprod(sweep(H,2,v,"*"),H)))<1e-8,
            abs(est[1]-mean(est[2:3]))<1e-9,abs(est[4]-diff(est[2:3]))<1e-9)
  if (ncol(x)==4) {
    m <- tapply(y,d$cell,mean)
    s <- tapply(y,d$cell,var)/as.numeric(table(d$cell))
    stopifnot(max(abs(A%*%m-est))<1e-9,max(abs(A^2%*%s-se^2))<1e-9)
  }
  margin <- qt(.975,df)*se
  data.frame(spec,contrast=rownames(L),n=nrow(x),estimate=est,hc2=se,df,
             lower95=est-margin,upper95=est+margin,p=2*pt(-abs(est/se),df),row.names=NULL)
}

outcomes <- c("econ_model","political_model","world_leader")
W <- rbind(economy=c(1,0,0),politics=c(0,1,0),leader=c(0,0,1),
           econ_minus_politics=c(1,-1,0),econ_minus_leader=c(1,0,-1))
forms <- list(unadjusted=score~cn*us,
              adjusted=score~cn*us+country+gender+age+education+national_pride+leftright)

# Compute the three outcome contrasts jointly. Sandwich cross terms include
# covariance across questions from the same person, using common X and leverage.
joint <- function(a,f) {
  X <- model.matrix(delete.response(terms(f)),a)
  Y <- as.matrix(a[outcomes])
  inv <- solve(crossprod(X))
  h <- rowSums((X%*%inv)*X)
  K <- inv%*%t(X)
  w <- drop(L[1,,drop=FALSE]%*%K[colnames(L),,drop=FALSE])
  e <- Y-X%*%(K%*%Y)
  V <- crossprod(e*(w/sqrt(1-h)))
  stopifnot(max(abs(crossprod(w,model.matrix(~0+cell,a))-A[1,]))<1e-8)
  list(est=drop(crossprod(w,Y)),V=V)
}

# Bound the contrast over all legal completions. Preserve any observed component
# of a partly answered pair. Verify both endpoints by fitting the completed score.
limits <- function(d,f,b) {
  X <- model.matrix(delete.response(terms(f)),d)
  w <- drop(L[1,,drop=FALSE]%*%solve(crossprod(X),t(X))[colnames(L),,drop=FALSE])
  Y <- as.matrix(d[outcomes])
  missing <- is.na(Y)
  C <- outer(w,b)
  endpoint <- function(side) {
    y <- Y
    y[missing] <- ifelse(side*C[missing]>0,6,1)
    estimate <- sum(L[1,]*lm.fit(X,drop(y%*%b))$coefficients[colnames(L)])
    stopifnot(abs(estimate-sum(C*y))<1e-8)
    estimate
  }
  lo <- endpoint(-1)
  hi <- endpoint(1)
  stopifnot(abs(hi-lo-5*sum(abs(C[missing])))<1e-8)
  c(lo,hi)
}

holm_check <- function(p) {
  # Step-down ordering, verified against the base R implementation.
  o <- order(p)
  corrected <- pmin(1,cummax(p[o]*rev(seq_along(o))))[order(o)]
  stopifnot(max(abs(corrected-p.adjust(p,"holm")))<1e-14)
  corrected
}

# Conditional on country, exact US clip and Chinese clip counts in each block.
# Assign the fixed count of Chinese economic slots uniformly to people; counting
# outcomes by category via multivariate hypergeometric draws is equivalent to
# shuffling the four Chinese clip labels then collapsing the two types.
draw_counts <- function(counts,n_econ,N) {
  left <- rep(n_econ,N)
  pool <- sum(counts)
  m <- matrix(0L,N,length(counts))
  for(k in which(counts>0)) {
    n <- counts[k]
    m[,k] <- if(pool==n) left else rhyper(N,n,pool-n,left)
    pool <- pool-n
    left <- left-m[,k]
    stopifnot(all(m[,k]>=0 & m[,k]<=n))
  }
  stopifnot(all(left==0))
  m
}

# Column one denotes missingness, never a zero score.
stat_from_counts <- function(m) {
  n <- lapply(m,rowSums)
  answered <- lapply(m,function(x)rowSums(x[,-1,drop=FALSE]))
  means <- sapply(seq_along(m), function(j) {
    stopifnot(all(answered[[j]]>0))
    drop(m[[j]][,-1,drop=FALSE]%*%(1:6))/answered[[j]]
  })
  rates <- do.call(cbind,answered)/do.call(cbind,n)
  cbind(means%*%t(A[1:3,,drop=FALSE]),response=drop(rates%*%A[1,]))
}

randomization <- function(d,baseline) {
  set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  grp <- split(seq_len(nrow(d)),interaction(d$country,d$video1,drop=TRUE))
  counts <- function(i) tabulate(ifelse(d$answered[i]==1,d$econ_model[i]+1,1),nbins=7)
  obs <- lapply(cols,function(k)matrix(counts(which(d$cell==k)),nrow=1))
  observed <- drop(stat_from_counts(obs))
  ref <- fit_check(d,answered~cn*us,"response")
  expected <- c(baseline$estimate[1:3],ref$estimate[ref$contrast=="average"])
  stopifnot(max(abs(observed-expected))<1e-10)
  # Accumulate by US type. Within each block the other arm is the complement.
  sims <- lapply(cols,function(k)matrix(0L,B,7))
  audit_blocks <- do.call(rbind,lapply(grp,function(i) {
    stopifnot(length(unique(d$us[i]))==1)
    j <- 1+2*d$us[i[1]]
    total <- counts(i)
    k <- sum(d$cn[i])
    z <- draw_counts(total,k,B)
    sims[[j+1]] <<- sims[[j+1]]+z
    sims[[j]] <<- sims[[j]]+sweep(-z,2,total,"+")
    data.frame(country=d$country[i[1]],us_clip=d$video1[i[1]],assigned=length(i),
               chinese_econ=k,chinese_political=length(i)-k,missing=total[1],
               mixed=k>0 && k<length(i))
  }))
  for(j in 1:4) stopifnot(all(rowSums(sims[[j]])==sum(obs[[j]])))
  for(j in c(1,3)) stopifnot(all(sweep(sims[[j]]+sims[[j+1]],2,obs[[j]]+obs[[j+1]],"-")==0))
  x <- stat_from_counts(sims)
  # Cross-check 25 draws from reconstructed individual outcomes.
  for(i in 1:25) {
    z <- do.call(rbind,lapply(1:4,function(k) {
      y <- rep(c(NA_real_,1:6),sims[[k]][i,])
      data.frame(y,cn=(k-1)%%2,us=(k-1)%/%2,answer=as.numeric(!is.na(y)))
    }))
    alt <- c(L[1:3,]%*%coef(lm(y~cn*us,z)),L[1,,drop=FALSE]%*%coef(lm(answer~cn*us,z)))
    stopifnot(max(abs(alt-x[i,]))<1e-9)
  }
  extreme <- colSums(sweep(abs(x),2,abs(observed)-1e-12,">="))
  p <- (1+extreme)/(B+1)
  summary <- data.frame(statistic=colnames(x),observed,draws=B,extreme,
          p_mc=p,holm_3_scores=c(holm_check(p[1:3]),NA_real_),
          null_mean=colMeans(x),null_sd=apply(x,2,sd),
          q025=apply(x,2,quantile,.025),q975=apply(x,2,quantile,.975),
          row.names=NULL)
  list(summary=summary,blocks=audit_blocks,x=x)
}
