# Builds data/dinosaur_genera.rda from the Paleobiology Database (PBDB).
#
# Data: PBDB, https://paleobiodb.org, licence CC BY 4.0. The snapshot used is
# in data-raw/pbdb/, downloaded on 2026-12-13 with the queries below. Set
# refresh <- TRUE to download it again (the result will change as the
# database grows).
#
# Run from the package root: source("data-raw/dinosaur_genera.R")

refresh <- FALSE
api <- "https://paleobiodb.org/data1.2/"
# Non-avian dinosaurs. PBDB places Aves and Avialae in separate branches, so
# both are excluded.
base <- "Dinosauria%5EAves%5EAvialae"
queries <- list(
  occs = paste0(api, "occs/list.csv?base_name=", base,
                "&idreso=genus&idqual=certain&pres=regular",
                "&taxon_status=valid&show=class,ident"),
  clade_Theropoda = paste0(api, "taxa/list.csv?base_name=Theropoda%5EAves",
                           "%5EAvialae&rank=genus&taxon_status=valid",
                           "&pres=regular"),
  clade_Sauropodomorpha = paste0(api, "taxa/list.csv?base_name=",
                                 "Sauropodomorpha&rank=genus",
                                 "&taxon_status=valid&pres=regular"),
  clade_Ornithischia = paste0(api, "taxa/list.csv?base_name=Ornithischia",
                              "&rank=genus&taxon_status=valid&pres=regular")
)
dir.create("data-raw/pbdb", showWarnings = FALSE)
if (refresh) {
  for (nm in names(queries)) {
    utils::download.file(queries[[nm]], file.path("data-raw/pbdb",
                                                  paste0(nm, ".csv")))
  }
}

occ <- utils::read.csv("data-raw/pbdb/occs.csv")
# Occurrences identified to a genus with certainty (no "cf.", "aff.", "?"),
# body fossils only (no ichnotaxa or form taxa). Occurrences dated entirely
# after the end of the Cretaceous (66.0 Ma) are reworked or misdated and are
# dropped.
occ <- occ[occ$genus != "" & occ$max_ma > 66, ]

ranges <- lapply(split(occ, occ$genus), function(d) {
  # Each occurrence is dated to an interval [min_ma, max_ma]. The first
  # appearance (FAD) lies in [max(min_ma), max(max_ma)] and the last (LAD) in
  # [min(min_ma), min(max_ma)].
  data.frame(genus = d$genus[1L], n_occs = nrow(d),
             fad_max = max(d$max_ma), fad_min = max(d$min_ma),
             lad_max = min(d$max_ma), lad_min = min(d$min_ma))
})
dino <- do.call(rbind, ranges)
rownames(dino) <- NULL

clade_of <- function(nm) {
  utils::read.csv(file.path("data-raw/pbdb", paste0("clade_", nm, ".csv")))$taxon_name
}
dino$clade <- NA_character_
for (nm in c("Theropoda", "Sauropodomorpha", "Ornithischia")) {
  dino$clade[dino$genus %in% clade_of(nm)] <- nm
}
dino$clade <- factor(dino$clade,
                     levels = c("Theropoda", "Sauropodomorpha", "Ornithischia"))

# Bounds on the observed duration (Ma). The duration is FAD - LAD.
dino$lower <- pmax(0, dino$fad_min - dino$lad_max)
dino$upper <- dino$fad_max - dino$lad_min
# Genera whose last occurrence may reach the end of the Cretaceous: their
# extinction is attributed to the end-Cretaceous mass extinction.
dino$kpg <- dino$lad_min <= 66
dino$origin <- cut((dino$fad_max + dino$fad_min) / 2,
                   breaks = c(66, 145, 201.4, 252),
                   labels = c("Cretaceous", "Jurassic", "Triassic"),
                   right = TRUE)
dino$origin <- factor(dino$origin,
                      levels = c("Triassic", "Jurassic", "Cretaceous"))

dinosaur_genera <- dino[, c("genus", "clade", "origin", "n_occs", "fad_max",
                            "fad_min", "lad_max", "lad_min", "lower", "upper",
                            "kpg")]
dinosaur_genera <- dinosaur_genera[order(dinosaur_genera$genus), ]
rownames(dinosaur_genera) <- NULL
attr(dinosaur_genera, "source") <- paste(
  "Paleobiology Database (https://paleobiodb.org), CC BY 4.0;",
  "downloaded 2026-12-13")
save(dinosaur_genera, file = "data/dinosaur_genera.rda", compress = "xz")
