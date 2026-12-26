# Portfolio companion: reconstruct the original final submission locally.
# The original source kept automatic external-data selection conservative.
# This step is deliberately opt-in; use only when external data is permitted.
library(readr)
library(dplyr)

if (!tolower(Sys.getenv("ALLOW_EXTERNAL", "false")) %in% c("true", "1")) {
  stop("External data must be explicitly permitted; set ALLOW_EXTERNAL=true only if allowed.")
}
test <- read_csv("data/campus/test.csv", show_col_types = FALSE)
names(test)[1] <- "row_id"
candidate <- read_csv("outputs/campus_refined_candidate_predictions.csv",
                      show_col_types = FALSE)
target <- "Ambient complete-case GAM"
stopifnot(target %in% names(candidate),
          !anyDuplicated(test$row_id), !anyDuplicated(candidate$row_id),
          setequal(test$row_id, candidate$row_id))
out <- test |> select(row_id) |>
  left_join(candidate |> select(row_id, all_of(target)), by = "row_id") |>
  transmute(ID = row_id, pm2_5 = .data[[target]])
stopifnot(nrow(out) == nrow(test), all(is.finite(out$pm2_5)), all(out$pm2_5 >= 0))
write_csv(out, "submission.csv")
