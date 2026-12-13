#' Stratigraphic ranges of non-avian dinosaur genera
#'
#' First and last appearances of 1296 genera of non-avian dinosaurs in the
#' Paleobiology Database, from occurrences identified to the genus with
#' certainty.
#'
#' @format A data frame with 1296 rows and 11 columns:
#' \describe{
#'   \item{`genus`}{genus name.}
#'   \item{`clade`}{factor: `Theropoda`, `Sauropodomorpha` or `Ornithischia`;
#'     `NA` for 28 genera the database places in none of them.}
#'   \item{`origin`}{factor: period of the midpoint of the first appearance,
#'     `Triassic`, `Jurassic` or `Cretaceous`.}
#'   \item{`n_occs`}{number of occurrences of the genus.}
#'   \item{`fad_max`, `fad_min`}{bounds (Ma) on the first appearance: the
#'     oldest occurrence lies in \[`fad_min`, `fad_max`\].}
#'   \item{`lad_max`, `lad_min`}{bounds (Ma) on the last appearance.}
#'   \item{`lower`, `upper`}{bounds (millions of years) on the observed
#'     duration, first minus last appearance:
#'     `max(0, fad_min - lad_max)` and `fad_max - lad_min`.}
#'   \item{`kpg`}{logical: the last occurrence may reach the end of the
#'     Cretaceous (`lad_min` = 66 Ma), so the genus may have been ended by the
#'     end-Cretaceous mass extinction.}
#' }
#'
#' @details
#' Each occurrence is dated to a stratigraphic interval, often a stage several
#' million years long, so durations are known only up to the bounds `lower`
#' and `upper`: for 95% of the genera the first and last occurrences cannot be
#' ordered and `lower` is 0. These are interval-censored data, to be analysed
#' as such (see the example and the vignette
#' `vignette("dinosaurs", package = "atropos")`).
#'
#' The data were downloaded on 2026-12-13 through the Paleobiology Database
#' API, with the queries recorded in `data-raw/dinosaur_genera.R` in the
#' package sources: occurrences of Dinosauria excluding Aves and Avialae,
#' identified to the genus with certainty (`idqual=certain`), body fossils
#' only (no trace fossils or form taxa, `pres=regular`). Occurrences dated
#' entirely after 66 Ma were dropped. The database changes over time, so a
#' new download gives different numbers.
#'
#' @source The Paleobiology Database, <https://paleobiodb.org>, licensed under
#'   CC BY 4.0.
#'
#' @examples
#' summary(dinosaur_genera$upper)
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   d <- dinosaur_genera
#'   # interval-censored durations; genera reaching the end of the
#'   # Cretaceous are right censored at their minimum age at 66 Ma
#'   y <- survival::Surv(ifelse(d$kpg, pmax(0, d$fad_min - 66), d$lower),
#'                       ifelse(d$kpg, NA, d$upper), type = "interval2")
#'   head(y)
#' }
"dinosaur_genera"
