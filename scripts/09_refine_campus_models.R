# STA465 | Aim 2: targeted model refinement
# Run after scripts 06-08. Tests candidates on EXACTLY the same held-out rows.
# This is exploratory refinement after inspecting CV diagnostics, not new
# independent confirmation. Do not select on Kaggle's hidden labels.
library(tidyverse)
library(mgcv)

dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
set.seed(465)

allow_external <- FALSE  # Set TRUE only if competition rules permit it.
selection_metric <- "RMSE" # Change to the official metric if known.
run_spde <- TRUE
run_ambient_spde <- FALSE # Optional additional fit; enable only if worthwhile.
stopifnot(selection_metric %in% c("RMSE", "MAE", "RMSLE"))

train_raw <- readRDS("data/processed/campus_train_prepared.rds")
test_raw <- readRDS("data/processed/campus_test_prepared.rds")
old_cv <- readRDS("data/processed/campus_cv_predictions.rds")
old_test <- read_csv("outputs/campus_candidate_predictions.csv",
                     show_col_types = FALSE)
stopifnot(!anyDuplicated(old_test$row_id))
fold_rows <- old_cv |> filter(model == "Global mean") |>
  select(row_id, date, fold, observed)
date_folds <- fold_rows |> distinct(date, fold)
stopifnot(nrow(date_folds) == n_distinct(train_raw$date),
          !anyDuplicated(date_folds$date),
          !anyDuplicated(fold_rows$row_id))
old_base_cv <- old_cv |> filter(model == "Space-time GAM") |>
  select(row_id, fallback = predicted)

feature <- function(d) {
  d |> transmute(row_id, date, x = floor(easting/25)*25+12.5,
                 y = floor(northing/25)*25+12.5,
                 hour = floor(hour_decimal*4)/4+.125,
                 weekend, station_PM25, across(any_of("pm2_5"))) |>
    mutate(x_km = x/1000-630, y_km = y/1000-4835,
           hour_z = (hour-14)/4)
}
tr <- feature(train_raw) |> left_join(date_folds, by = "date")
te <- feature(test_raw)
stopifnot(!anyNA(tr$fold), nrow(te)==nrow(old_test),
          setequal(te$row_id,old_test$row_id))

aggregate_cells <- function(d, external = FALSE) {
  if (external) {
    d <- d |> filter(is.finite(station_PM25))
    d |> group_by(date, x, y, x_km, y_km, hour, hour_z, weekend,
                  station_PM25) |>
      summarise(pm2_5=mean(pm2_5), n_records=n(), .groups="drop")
  } else {
    d |> group_by(date, x, y, x_km, y_km, hour, hour_z, weekend) |>
      summarise(pm2_5=mean(pm2_5), n_records=n(), .groups="drop")
  }
}

# M5: spatially varying linear hour-of-day effect, added to the original
# additive GAM. A global smooth still captures nonlinear hour effects.
# select=TRUE additionally penalizes each smooth's null space.
fit_interaction <- function(training, newdata) {
  a <- aggregate_cells(training)
  m <- mgcv::bam(pm2_5 ~ s(x_km,y_km,bs="tp",k=80) +
                  s(hour,bs="cr",k=8) + weekend +
                  s(x_km,y_km,by=hour_z,bs="tp",k=40),
                data=a, weights=n_records, family=gaussian(),
                method="fREML", discrete=TRUE, select=TRUE, nthreads=1)
  list(p=as.numeric(predict(m,newdata=newdata,type="response")), fit=m)
}

# M6: alternative ambient GAM without the missingness indicator.
# Fit only on complete ambient measurements. For missing ambient at prediction
# time, use the existing no-external GAM for that SAME held-out row.
fit_ambient_complete <- function(training, newdata, fallback) {
  a <- aggregate_cells(training, external=TRUE)
  if (nrow(a)<100) stop("Too few complete ambient aggregates.")
  m <- mgcv::bam(pm2_5 ~ s(x_km,y_km,bs="tp",k=80) +
                  s(hour,bs="cr",k=8) + weekend + station_PM25,
                data=a, weights=n_records, family=gaussian(),
                method="fREML", discrete=TRUE, nthreads=1)
  p <- fallback
  ok <- is.finite(newdata$station_PM25)
  if (any(ok)) p[ok] <- as.numeric(predict(m,newdata=newdata[ok,],
                                          type="response"))
  list(p=p,fit=m)
}

# M7: Bayesian Gaussian geostatistical regression using the SPDE approach
# from STA465. A shared Matérn field is combined with an IID day intercept,
# fixed nonlinear hour basis and weekend effect. It is NOT a dynamic
# spatiotemporal field. Unobserved day effects have prior mean zero.
#
# Fit at cell-date-15min means with equal likelihood weights, rather than
# asserting that thousands of correlated raw readings are independent.
# This defines an approximate group-mean likelihood. Evaluation remains on
# original rows, exactly as for the earlier candidates.
spde_available <- run_spde && requireNamespace("INLA",quietly=TRUE) &&
  requireNamespace("fmesher",quietly=TRUE)

mesh <- NULL
spde <- NULL
if (spde_available) {
  suppressPackageStartupMessages(library(INLA))
  # Response-free geometry: all supplied train/test coordinates are known.
  # Use km for mesh distances. Resolution reflects local campus scale,
  # NOT an assumption that the previous 93.4 m range is the true range.
  xy <- bind_rows(select(tr,x_km,y_km),select(te,x_km,y_km)) |>
    distinct() |> as.matrix()
  mesh_setup <- tryCatch({
    mesh <- fmesher::fm_mesh_2d(loc=xy,
      max.edge=c(.05,.18),cutoff=.025,offset=c(.10,.30))
    spde <- INLA::inla.spde2.pcmatern(mesh=mesh,alpha=2,constr=TRUE,
      prior.range=c(.05,.10),  # P(range < 50 m) = 0.10
      prior.sigma=c(5,.10))    # P(spatial SD > 5 ug/m3) = 0.10
    TRUE
  },error=function(e) {
    message("SPDE mesh setup failed: ",conditionMessage(e))
    FALSE
  })
  spde_available <- mesh_setup
  if (spde_available) {
    message("SPDE mesh vertices: ",mesh$n)
    png("figures/campus_spde_mesh.png",width=1800,height=1500,res=300,bg="white")
    tryCatch({
      plot(mesh,asp=1,main="Campus SPDE mesh")
      points(xy,pch=16,cex=.20,col="#187D82")
    },error=function(e) message("Mesh visualization: ",conditionMessage(e)),
    finally=dev.off())
  }
} else if (run_spde) {
  message("INLA/fmesher unavailable; SPDE skipped. GAM refinements will still run.")
}

all_dates <- sort(unique(c(tr$date,te$date)))
fixed_effects <- function(d, external=FALSE) {
  # Fixed spline definitions ensure an identical basis in every fold and
  # every prediction set. No fitted knots or response-dependent features.
  h <- splines::ns(d$hour,knots=c(11,14,17),Boundary.knots=c(6,24))
  ff <- data.frame(intercept=1,h1=h[,1],h2=h[,2],h3=h[,3],h4=h[,4],
                   weekend=d$weekend,day_idx=match(d$date,all_dates))
  if (external) ff$ambient <- d$station_PM25
  ff
}
fit_spde <- function(training,newdata,external=FALSE,fallback=NULL) {
  a <- aggregate_cells(training,external=external)
  wanted <- if (external) is.finite(newdata$station_PM25) else
    rep(TRUE,nrow(newdata))
  keys <- c("date","x","y","x_km","y_km","hour","weekend")
  if (external) keys <- c(keys,"station_PM25")
  q <- newdata[wanted,] |> select(all_of(keys)) |> distinct()
  if (nrow(q)==0) return(list(p=fallback,fit=NULL,latent=NULL))
  q$query_idx <- seq_len(nrow(q))
  # Projection from mesh vertices to observed/prediction coordinates.
  A_train <- INLA::inla.spde.make.A(mesh,loc=as.matrix(select(a,x_km,y_km)))
  A_pred <- INLA::inla.spde.make.A(mesh,loc=as.matrix(select(q,x_km,y_km)))
  idx <- seq_len(spde$n.spde)
  st_train <- INLA::inla.stack(data=list(Y=a$pm2_5),
      A=list(A_train,1),
      effects=list(list(field=idx),fixed_effects(a,external)),tag="train")
  st_pred <- INLA::inla.stack(data=list(Y=rep(NA_real_,nrow(q))),
      A=list(A_pred,1),
      effects=list(list(field=idx),fixed_effects(q,external)),tag="pred")
  stk <- INLA::inla.stack(st_train,st_pred)
  day_prior <- list(prec=list(prior="pc.prec",param=c(5,.10)))
  # P(day-effect SD > 5 ug/m3)=0.10.
  form <- Y ~ -1 + intercept + h1 + h2 + h3 + h4 + weekend +
    f(field,model=spde) + f(day_idx,model="iid",hyper=day_prior)
  if (external) form <- update(form,. ~ . + ambient)
  m <- INLA::inla(form,family="gaussian",
      data=INLA::inla.stack.data(stk),
      control.predictor=list(A=INLA::inla.stack.A(stk),compute=TRUE,link=1),
      control.fixed=list(mean=0,prec=.01),
      control.family=list(hyper=list(prec=list(prior="pc.prec",param=c(10,.10)))),
      num.threads="2:1",verbose=FALSE)
  ii <- INLA::inla.stack.index(stk,"pred")$data
  ss <- m$summary.fitted.values[ii,,drop=FALSE]
  stopifnot(nrow(ss)==nrow(q))
  q$posterior_mean <- ss$mean
  q$posterior_sd <- ss$sd
  q$lower <- ss[,"0.025quant"]
  q$upper <- ss[,"0.975quant"]
  matched <- newdata[wanted,] |> left_join(
      select(q,all_of(keys),posterior_mean,posterior_sd,lower,upper),
      by=keys,relationship="many-to-one")
  p <- if (external) fallback else rep(NA_real_,nrow(newdata))
  p[wanted] <- matched$posterior_mean
  # These are latent expected cell-mean credible intervals, NOT individual
  # prediction intervals. No uncertainty interval for fallback rows.
  latent <- matched |> select(row_id,posterior_mean,posterior_sd,lower,upper)
  list(p=p,fit=m,latent=latent)
}

# Preserve identical validation rows and folds; no new random split.
models <- c("Hour-interaction GAM","Ambient complete-case GAM")
if (spde_available) models <- c(models,"Bayesian SPDE")
if (spde_available && run_ambient_spde)
  models <- c(models,"Ambient Bayesian SPDE")

evaluate_model <- function(name,training,newdata,fallback) {
  tryCatch({
    ans <- switch(name,
      "Hour-interaction GAM"=fit_interaction(training,newdata),
      "Ambient complete-case GAM"=fit_ambient_complete(training,newdata,fallback),
      "Bayesian SPDE"=fit_spde(training,newdata),
      "Ambient Bayesian SPDE"=fit_spde(training,newdata,TRUE,fallback))
    if (length(ans$p)!=nrow(newdata)) stop("Prediction length mismatch")
    ans$p[!is.finite(ans$p)] <- NA_real_
    ans$p <- pmax(0,ans$p)
    ans$status <- if (anyNA(ans$p)) "Incomplete predictions" else "OK"
    ans
  },error=function(e) {
    message(name,": ",conditionMessage(e))
    list(p=rep(NA_real_,nrow(newdata)),fit=NULL,latent=NULL,
         status=conditionMessage(e))
  })
}

cv_parts <- list()
status_parts <- list()
for (f in sort(unique(date_folds$fold))) {
  training <- tr |> filter(fold!=f)
  validation <- fold_rows |> filter(fold==f) |>
    select(row_id,observed) |> left_join(tr,by="row_id",relationship="one-to-one") |>
    left_join(old_base_cv,by="row_id",relationship="one-to-one")
  stopifnot(all(validation$pm2_5==validation$observed),
            all(validation$fold==f),!anyNA(validation$fallback),
            !any(validation$date %in% training$date))
  for (m in models) {
    message("Refinement fold ",f,": ",m)
    out <- evaluate_model(m,training,validation,validation$fallback)
    cv_parts[[length(cv_parts)+1]] <- validation |>
      transmute(row_id,date,fold,observed,model=m,predicted=out$p)
    status_parts[[length(status_parts)+1]] <- tibble(fold=f,model=m,status=out$status)
    rm(out)
    gc(verbose=FALSE)
  }
}
new_cv <- bind_rows(cv_parts)
refinement_status <- bind_rows(status_parts)
print(refinement_status,n=Inf)
write_csv(refinement_status,"outputs/campus_refinement_status.csv")
all_cv <- bind_rows(old_cv,new_cv)
saveRDS(all_cv,"data/processed/campus_cv_refined.rds")

external_models <- c("Ambient-adjusted GAM","Ambient complete-case GAM",
                     "Ambient Bayesian SPDE")
scores <- function(d) {
  d |> summarise(n_test=n(),n_predicted=sum(is.finite(predicted)),
    RMSE=sqrt(mean((predicted-observed)^2,na.rm=TRUE)),
    MAE=mean(abs(predicted-observed),na.rm=TRUE),
    RMSLE=sqrt(mean((log1p(predicted)-log1p(observed))^2,na.rm=TRUE)),
    bias=mean(predicted-observed,na.rm=TRUE),
    .groups="drop") |> mutate(coverage_pct=100*n_predicted/n_test)
}
refinement_daily <- all_cv |> group_by(model,date) |> scores()
refinement_metrics <- all_cv |> group_by(model) |> scores() |>
  left_join(refinement_daily |> group_by(model) |>
    summarise(mean_daily_RMSE=mean(RMSE,na.rm=TRUE),.groups="drop"),by="model") |>
  mutate(external_data=model %in% external_models) |>
  arrange(desc(coverage_pct),.data[[selection_metric]])
refinement_latest <- all_cv |> filter(fold==max(fold)) |>
  group_by(model) |> scores() |> arrange(desc(coverage_pct),RMSE)
print(refinement_metrics,width=Inf)
print(refinement_latest,width=Inf)
write_csv(refinement_metrics,"outputs/campus_refinement_metrics.csv")
write_csv(refinement_latest,"outputs/campus_refinement_latest.csv")
write_csv(refinement_daily,"outputs/campus_refinement_daily.csv")

# Refit candidates that completed every validation row. Keep old predictions
# unchanged. The original selected-predictions file is NOT overwritten.
candidate_predictions <- old_test |> arrange(row_id)
te <- te |> arrange(row_id)
fallback <- candidate_predictions[["Space-time GAM"]]
stopifnot(identical(candidate_predictions$row_id,te$row_id))
campus_spde_hyperparameters <- tibble()
refinement_final_status <- tibble()
for (m in models) {
  eligible <- refinement_metrics |> filter(model==m,coverage_pct==100)
  if (nrow(eligible)==0) next
  message("Refitting: ",m)
  out <- evaluate_model(m,tr,te,fallback)
  candidate_predictions[[m]] <- out$p
  refinement_final_status <- bind_rows(refinement_final_status,
                               tibble(model=m,status=out$status))
  if (!is.null(out$fit) && grepl("SPDE",m,fixed=TRUE)) {
    h <- out$fit$summary.hyperpar
    campus_spde_hyperparameters <- bind_rows(campus_spde_hyperparameters,
                           as_tibble(h,rownames="parameter") |> mutate(model=m))
    write_csv(out$latent,file.path("outputs",if (m=="Bayesian SPDE")
       "campus_spde_latent_mean_intervals.csv" else "campus_ambient_spde_latent_mean_intervals.csv"))
    writeLines(capture.output(summary(out$fit)),file.path("outputs",
      if (m=="Bayesian SPDE") "campus_spde_summary.txt" else "campus_ambient_spde_summary.txt"))
  }
  rm(out)
  gc(verbose=FALSE)
}
valid_models <- refinement_metrics$model[vapply(refinement_metrics$model,
  function(m) m %in% names(candidate_predictions) &&
    all(is.finite(candidate_predictions[[m]])),logical(1))]
eligible <- refinement_metrics |> filter(model %in% valid_models,
     coverage_pct==100,is.finite(.data[[selection_metric]]))
stopifnot(any(!eligible$external_data))
best_no_external <- eligible |> filter(!external_data) |> slice(1) |> pull(model)
best_external_allowed <- eligible |> slice(1) |> pull(model)
selected <- if (allow_external) best_external_allowed else best_no_external
refinement_selection <- tibble(metric=selection_metric,
        best_without_external=best_no_external,
        best_if_external_allowed=best_external_allowed,
        external_allowed=allow_external,selected_model=selected)
refined_predictions <- candidate_predictions |>
  transmute(row_id,pm2_5=.data[[selected]])
stopifnot(nrow(refined_predictions)==nrow(test_raw),
          all(is.finite(refined_predictions$pm2_5)),
          all(refined_predictions$pm2_5>=0))
refinement_prediction_summary <- refined_predictions |>
  summarise(n=n(),min=min(pm2_5),mean=mean(pm2_5),
            median=median(pm2_5),max=max(pm2_5))

write_csv(candidate_predictions,"outputs/campus_refined_candidate_predictions.csv")
write_csv(refined_predictions,"outputs/campus_refined_selected_predictions.csv")
write_csv(refinement_selection,"outputs/campus_refinement_selection.csv")
write_csv(refinement_final_status,"outputs/campus_refinement_final_status.csv")
if (nrow(campus_spde_hyperparameters)>0)
  write_csv(campus_spde_hyperparameters,"outputs/campus_spde_hyperparameters.csv")
print(campus_spde_hyperparameters,width=Inf,n=Inf)
print(refinement_selection,width=Inf)
print(refinement_prediction_summary,width=Inf)
