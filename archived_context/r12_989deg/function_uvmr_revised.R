# Exact two helper definitions used by the archived screen; unrelated workflows omitted.
safe_heterogeneity <- function(dat) {
  tryCatch(
    TwoSampleMR::mr_heterogeneity(dat),
    error = function(e) {
      data.frame(
        id.exposure = unique(dat$id.exposure)[1],
        exposure = unique(dat$exposure)[1],
        error = conditionMessage(e)
      )
    }
  )
}

safe_pleiotropy <- function(dat) {
  if (nrow(dat) < 3) {
    return(data.frame(
      id.exposure = unique(dat$id.exposure)[1],
      exposure = unique(dat$exposure)[1],
      egger_intercept = NA_real_,
      se = NA_real_,
      pval = NA_real_,
      note = "Skipped: fewer than 3 instruments"
    ))
  }
  tryCatch(
    TwoSampleMR::mr_pleiotropy_test(dat),
    error = function(e) {
      data.frame(
        id.exposure = unique(dat$id.exposure)[1],
        exposure = unique(dat$exposure)[1],
        egger_intercept = NA_real_,
        se = NA_real_,
        pval = NA_real_,
        note = conditionMessage(e)
      )
    }
  )
}

