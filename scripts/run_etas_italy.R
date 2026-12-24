# CRAN ETAS 0.7.2（Jalilian 2019；Zhuang 隨機除叢）在義大利學習期的擬合。
# 用法：Rscript run_etas_italy.R <catalog.csv> <polygon.csv> <outdir> <Mc>
a <- commandArgs(TRUE); suppressMessages(library(ETAS))
d <- read.csv(a[1]); p <- read.csv(a[2]); mc <- as.numeric(a[4])
cat0 <- catalog(d, time.begin="1980-01-01", study.start="1990-01-01", study.end="2012-01-01",
                region.poly=list(long=p$lon, lat=p$lat), mag.threshold=mc)
print(cat0); t0 <- Sys.time()
fit <- etas(cat0, param0=c(mu=0.6, A=0.2, c=0.01, alpha=1.3, p=1.1, D=0.005, q=1.8, gamma=0.8),
            no.itr=8, nthreads=8, verbose=TRUE)
print(fit); print(Sys.time()-t0)
write.csv(data.frame(name=names(fit$param), value=fit$param, asd=fit$asd), file.path(a[3],"param.csv"), row.names=FALSE)
pr <- probs(fit); write.csv(pr, file.path(a[3],"probs.csv"), row.names=FALSE)
saveRDS(fit, file.path(a[3],"fit.rds")); cat("DONE\n")
