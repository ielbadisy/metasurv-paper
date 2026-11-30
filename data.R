# Data of the applications. In: metadat; metaRMST 1.0.0 from the CRAN archive. Out: pignon, riley, aortic.

URL <- "https://cran.r-project.org/src/contrib/Archive/metaRMST/metaRMST_1.0.0.tar.gz"
pignon <- metadat::dat.pignon2000
riley <- metadat::dat.riley2003
tgz <- tempfile(); download.file(URL, tgz, quiet = TRUE)
untar(tgz, "metaRMST/data/AorticStenosisTrials.rda", exdir = tempdir())
load(file.path(tempdir(), "metaRMST/data/AorticStenosisTrials.rda"))
aortic <- transform(AorticStenosisTrials,
  study = c("NOTION", "PARTNER", "SURTAVI", "PARTNER 2", "CoreValve")[trialID])

ipd <- function(measure, ..., data = aortic)
  ipdcontrast(data, measure, time = "Time", status = "Event", arm = "Arm", experimental = 1, ...)
msg <- function(expr) conditionMessage(tryCatch(expr, error = identity))
