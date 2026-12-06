#!/usr/bin/env Rscript
# Run from any directory with the archived inputs restored as described in README.md.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
project <- dirname(normalizePath(script, mustWork = TRUE))
setwd(project)
origin <- Sys.getenv("EBS_MODEL26_PROJECTIONS", file.path(project, "local-fixtures"))
source("benchmark_model26_fims.R")
s <- read_snapshot("local-fixtures/base.tsv")
d <- read.csv(file.path(origin, "age_schedules.csv"))
d <- subset(d,model=="26_0" & case_id=="primary")
stopifnot(identical(d$age,1:15))
sel <- d$selectivity_raw_mean/mean(d$selectivity_raw_mean)
spr <- function(f) {
 z <- d$M + f*sel
 n <- exp(-c(0,cumsum(z[1:14])))
 n[15] <- n[15]/(-expm1(-z[15]))
 sum(n*exp(-.25*z)*d$maturity*d$spawning_weight*.5)
}
f35 <- uniroot(function(f) spr(f)/spr(0)-.35,c(0,5),tol=1e-13)$root
f40 <- uniroot(function(f) spr(f)/spr(0)-.4,c(0,5),tol=1e-13)$root
r <- read.csv("results/model26_fims_series.csv")
base <- data.frame(year=1964:2026,recruitment=s[["report.N_at_age"]][1,1,1,1:63])
recs <- function(x,y) {
 stopifnot(all(y %in% x$year),!anyDuplicated(x$year))
 setNames(x$recruitment[match(y,x$year)],y)
}
make <- function(x,y) {
 v <- recs(x,y)
 c(N=length(v),R2024=unname(x$recruitment[match(2024,x$year)]),Rbar_millions=mean(v),B100_kt=mean(v)*spr(0),B40_kt=mean(v)*spr(f40),B35_kt=mean(v)*spr(f35))
}
print(rbind(SAFE_1978_2023=make(base,1978:2023), SAFE_1978_2024=make(base,1978:2024), FIMS_conditional_1978_2023=make(r,1978:2023), FIMS_conditional_1978_2024=make(r,1978:2024)),digits=11)
print(c(F35=f35,F40=f40,peak_F35=f35*max(sel),SPR0=spr(0),SPR35=spr(f35),ratio=spr(f35)/spr(0)),digits=11)

ctx <- prepare_inputs(s,s)
stopifnot(ctx$spawn_fraction==.25,all(ctx$female==.5))
state <- subset(read.csv(file.path(origin,"initial_states.csv")), model=="26_0")
stopifnot(identical(state$age,1:15))
z <- ctx$mortality[,63]+0
stopifnot(max(abs(z-d$M)) < 1e-12)
stopifnot(max(abs(state$N2026-s[["report.N_at_age"]][1,1,,63])) < 1e-7)
stopifnot(max(abs(state$Z2026-s[["report.Z_at_age"]][1,1,,63])) < 1e-7)
calc <- function(Rbar,sel,ws,wc){
 sel <- sel/mean(sel)
 M <- d$M
 W <- ctx$female*ctx$maturity*ws
 spr <- function(f) {
  z <- M+f*sel
  n <- exp(-c(0,cumsum(z[1:14])))
  n[15]<-n[15]/(-expm1(-z[15]))
  sum(n*exp(-.25*z)*W)
 }
 F40 <- uniroot(function(f) spr(f)/spr(0)-.4,c(0,5),tol=1e-13)$root
 B40 <- .4*spr(0)*Rbar
 N <- state$N2027; N[1]<-Rbar
 SSB <- sum(N*exp(-.25*(M+F40*sel))*W)
 stopifnot(SSB>=B40)
 Fa <- F40*sel; z <- M+Fa
 ABC <- sum(N*wc*Fa*(-expm1(-z))/z)
 F35 <- uniroot(function(f) spr(f)/spr(0)-.35,c(0,5),tol=1e-13)$root
 c(F40=F40,peakF40=max(Fa),F35=F35,ABC_kt=ABC,B40_kt=B40,SSB_at_F40_kt=SSB,Rbar_m=Rbar)
}
Rb <- mean(recs(base,1978:2023))
Rf <- mean(recs(r,1978:2024))
R26 <- mean(recs(base,1978:2024))
baseline <- calc(Rb,d$selectivity_raw_mean,d$spawning_weight,d$fishery_weight)
stopifnot(abs(baseline[["ABC_kt"]] - 1896.4713671) < 1e-4)
print(baseline,digits=11)
for(y in list(2022:2026,2021:2025)){
 iy <- match(y,ctx$years)
 psel<-rowMeans(ctx$fishery_selectivity[,iy])
 ww <- rowMeans(ctx$spawning_weights[,iy])
 wc <- rowMeans(ctx$catch_weights[,iy])
 cat("Window",range(y),"\n")
 print(rbind(FIMS_cond_rec=calc(Rf,psel,ww,wc),SAFE_rec_thru_2024=calc(R26,psel,ww,wc),SAFE_rec_thru_2023=calc(Rb,psel,ww,wc)),digits=11)
 print(round(cbind(age=1:15,ww=ww,wc=wc,sel=psel/mean(psel)),5))
}
