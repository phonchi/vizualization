"""CRAN ETAS 0.7.2：同一份 M>=4.5 目錄（變動背景）。R 程式以文字寫出，由 Rscript 執行。"""
import subprocess, tempfile
from pathlib import Path
from gdms_toolkit import italy

R_CODE = r'''
suppressMessages(library(ETAS)); set.seed(1)
d <- read.csv("catalog.csv"); s <- read.csv("region.csv")
cat0 <- catalog(d, time.begin = "1980-01-01", study.start = "1990-01-01",
                study.end = "2012-01-01", mag.threshold = 4.5,
                region.poly = list(long = s$lon, lat = s$lat))   # 頂點須為反時針，否則報錯
invisible(capture.output(fit <- etas(cat0, nthreads = 4, no.itr = 5, verbose = FALSE,
    param0 = c(mu=0.7, A=0.2, c=0.02, alpha=1.5, p=1.15, D=0.0005, q=1.7, gamma=0.5))))
print(round(fit$param, 4))
pr <- probs(fit)                       # prob 是「被觸發」的機率
target <- pr$target
cat("D =", round(sqrt(fit$param[["D"]]) * 111.2, 2), "km；目標", sum(target), "顆\n")
cat("背景比例 =", round(mean(1 - pr$prob[target]), 3), "\n")
cat("mu * integ0 / N =", round(fit$param[["mu"]] * fit$integ0 / sum(target), 3), "\n")
'''
cat = italy.experiment_catalog()
cat = cat[(cat.mb >= 4.5) & (cat.year >= 1980) & (cat.year <= 2011)]
with tempfile.TemporaryDirectory() as tmp:
    out = cat[["lon", "lat"]].rename(columns=dict(lon="long")).assign(
        mag=cat.mb, date=cat.time.dt.strftime("%Y-%m-%d"), time=cat.time.dt.strftime("%H:%M:%S.%f"))
    out.to_csv(f"{tmp}/catalog.csv", index=False)
    italy.collection_polygon().iloc[:0:-1][["lon", "lat"]].to_csv(f"{tmp}/region.csv", index=False)
    Path(tmp, "fit.R").write_text(R_CODE)
    rscript = Path("data/cache/research_env/r/bin/Rscript").resolve()
    run = subprocess.run([rscript, "fit.R"], cwd=tmp, capture_output=True, text=True)
print(run.stdout.strip() or run.stderr[-800:])
