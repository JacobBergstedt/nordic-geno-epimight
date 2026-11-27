# Run from an installed development kit. This generator writes synthetic site files only.
library(data.table)

write_bivariate_example <- function(dir, families = 300L, seed = 41011L,
                                    plan = system.file("validation", "bivariate-plan",
                                                       package = "nordicepimight")) {
  if (dir.exists(dir) && length(list.files(dir, all.files = TRUE, no.. = TRUE))) {
    stop("use an empty directory for this synthetic example")
  }
  if (families < 12L || !length(list.files(plan))) stop("check the family count and example plan")
  dir.create(file.path(dir, "data"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dir, "plan"), showWarnings = FALSE)
  stopifnot(all(file.copy(list.files(plan, full.names = TRUE), file.path(dir, "plan"))))
  set.seed(seed)
  family <- rep(seq_len(families), each = 2L)
  n <- length(family)
  year <- ifelse(family > families - 5L, 1992L, 1990L + family %% 2L)
  birth <- as.IDate(paste0(year, rep(c("-01-01", "-12-01"), families)))
  ids <- c("001", "1", "1.0", paste0("c", 4:n))
  mothers <- paste0("m", seq_len(families))
  fathers <- paste0("f", seq_len(families))
  founders <- data.table(id = c(mothers, fathers), mother = NA_character_, father = NA_character_,
                         sex = rep(2:1, each = families), birth_date = as.IDate("1962-01-01"))
  children <- data.table(id = ids, mother = mothers[family], father = fathers[family],
                         sex = rep(1:2, families), birth_date = birth)
  write <- function(d, f) fwrite(d, file.path(dir, "data", f), sep = "\t", na = "NA")
  write(rbind(founders, children), "pedigree.tsv")
  coord <- function() sqrt(0.65) * rnorm(families)[family] + sqrt(0.35) * rnorm(n)
  shared <- coord()
  days <- 7305L
  loss <- ifelse(runif(n) < 0.18, round(runif(n) * days), days)
  death <- ifelse(runif(n) < 0.08, round(runif(n) * days), Inf)
  risk <- c(ADHD = 0.32, autism = 0.28, ID = 0.25)
  for (label in names(risk)) {
    z <- 0.72 * shared + sqrt(1 - 0.72^2) * coord()
    dx <- round(days * sqrt(pnorm(z, log.p = TRUE) / log1p(-risk[[label]])))
    if (label == "ID") dx[year == 1992L] <- Inf
    end <- pmin(dx, loss, death)
    status <- fifelse(dx == end, 1L, fifelse(death == end, 2L, 0L))
    write(data.table(id = ids, trait = label, status = status,
                     status_date = birth + as.integer(end), code = fifelse(status == 1, "X01", NA)),
          paste0(label, ".tsv"))
  }
  site <- list(site = "synthetic-bivariate", plan = "plan/plan.yaml", data_folder = "data",
               pedigree_path = "data/pedigree.tsv", study_end = "2015-12-31")
  path <- file.path(dir, "site.yaml")
  yaml::write_yaml(site, path)
  path
}
