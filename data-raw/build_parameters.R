# Builds every parameter object that comes from data/PREBAS_parameters.xlsx,
# for both model versions, and writes data/parameters.rda.
#
# Run it, do not uncomment it. Its predecessor, R/build_def_parameters.R, was
# commented out from end to end, so nothing checked that the shipped .rda still
# matched what the script would produce - and on 2026-12-28 it did not: pLUEgv
# shipped as 50 while the table said 0.7457.
#
#   Rscript data-raw/build_parameters.R            writes data/parameters.rda
#   Rscript data-raw/build_parameters.R --check    builds, compares against the
#                                                  installed package, writes nothing
#
# Naming: objects from Rprebasso carry no suffix, those of the Rprebasso2 model
# end in 2. Run from the package root.

suppressPackageStartupMessages({library(data.table); library(readxl)})

# The two packages run the same script. Rprebasso builds its own parameters
# only; Rprebasso2, which is to hold both models, builds those of both and
# names the second set with a trailing 2. This flag is the only line that
# differs between the two copies.
WITH_V2 <- FALSE

XL  <- "data/PREBAS_parameters.xlsx"
OUT <- Sys.getenv("PARAMS_OUT", "data/parameters.rda")
CHECK <- "--check" %in% commandArgs(trailingOnly = TRUE)
sheet <- function(s) data.table(read_excel(XL, sheet = s, .name_repair = "minimal"))

## ---------------------------------------------------------------- Rprebasso

pCROB <- sheet("pCROBAS")
pCROBASnames <- pCROB$pNames
pCROB <- pCROB[, 2:ncol(pCROB)]
speciesNam <- names(pCROB)
nparsAll <- length(speciesNam)

# Ritika's calibration replaces the first three species, the boreal ones
rit <- sheet("pCROBAS_Ritika")
pCROBAS_Ritika <- copy(pCROB)
pCROBAS_Ritika[, 1:3] <- rit[, 2:4]

inDclct_def <- rep(NA, ncol(pCROB))
inAclct_def <- sheet("pClearcut")$inAclct_def

pPREL <- sheet("pPRELES_matrix")
pPRELnames <- pPREL$pNames
pPREL <- as.matrix(pPREL[, 2:ncol(pPREL)])
pPRELES_tab <- sheet("pPRELES")

pPeattp_tab <- sheet("pPeattp")
pPeattp_def <- cbind(pPeattp_tab$peattype_1, pPeattp_tab$peattype_2)

parsAWEN <- as.matrix(sheet("pAWEN"))
pHcM     <- as.matrix(sheet("pHcM"))
pCROB            <- as.matrix(pCROB)
pCROBAS_Ritika   <- as.matrix(pCROBAS_Ritika)

# rownames() on a data.table does not stick, so this comes AFTER as.matrix().
# Until it did, pCROB shipped with no rownames and SiteType() failed on
# pCROB['aHdom',]. pPREL still had the same fault and gets its names here too.
rownames(pCROB)          <- pCROBASnames
rownames(pCROBAS_Ritika) <- pCROBASnames
rownames(pPREL)          <- pPRELnames

# row 11 of pPREL is beta, the light use efficiency. Row 5 is topdepth: a
# single bracket on the matrix reads it linearly and silently gives the wrong one.
pLUEtrees <- as.numeric(pPREL[11, ]); names(pLUEtrees) <- colnames(pCROB)
pLUEgv    <- as.numeric(pPREL[11, 1])

catalanHcMod <- read.table("data/hc_calc_catalonia.txt", header = TRUE,
                           sep = "\t", stringsAsFactors = FALSE)

## --------------------------------------------------------------- Rprebasso2

if (WITH_V2) {

pCROB2 <- sheet("pCROBAS2")
pCROB2names <- pCROB2$pNames
pCROB2 <- as.matrix(pCROB2[, 2:ncol(pCROB2)])
rownames(pCROB2) <- pCROB2names

pPREL2 <- sheet("pPRELES2")
pPREL2names <- pPREL2$pNames
pPREL2 <- as.matrix(pPREL2[, 2:ncol(pPREL2)])
rownames(pPREL2) <- pPREL2names

# in the Rprebasso2 model Ritika's calibration IS the default, where in
# Rprebasso it is the alternative. The two objects are the same there.
pCROBAS_Ritika2 <- pCROB2

# THE SPECIES NAMES ARE RPREBASSO'S, for both models. The first eleven species
# are the same eleven in the two packages - parsAWEN, pHcM and the Tapio arrays
# hold identical values for them - but they were named differently: pisy_FI
# against pisy, bepe against beal, piab_DE against piab(DE). One set had to go
# or the same column would answer to two labels, and piab(DE) with its brackets
# is awkward to index. This is a holding position: the plan is to harmonise the
# names properly, by species, later.
colnames(pCROB2)          <- speciesNam[1:ncol(pCROB2)]
colnames(pCROBAS_Ritika2) <- speciesNam[1:ncol(pCROB2)]
colnames(pPREL2)          <- speciesNam[1:ncol(pPREL2)]

speciesNam2 <- colnames(pCROB2)
nparsAll2   <- length(speciesNam2)
pLUEtrees2  <- as.numeric(pPREL2[11, ]); names(pLUEtrees2) <- speciesNam2
pLUEgv2     <- as.numeric(pPREL2[11, 1])

# These carry the same values in both models: the Rprebasso2 set is the first
# eleven species of Rprebasso's, column for column, so there is one copy and
# the shorter model truncates it. Checked on 2026-12-28, exact to the last digit.
nSp2 <- ncol(pCROB2)
parsAWEN2    <- parsAWEN[, 1:nSp2]
pHcM2        <- pHcM[, 1:nSp2]
inAclct_def2 <- inAclct_def[1:nSp2]
inDclct_def2 <- inDclct_def[1:nSp2]

}

OBJS <- c("pCROB", "pCROBAS_Ritika", "speciesNam", "nparsAll",
          "inDclct_def", "inAclct_def", "pPeattp_def",
          "pPREL", "pPRELES_tab", "pLUEtrees", "pLUEgv",
          "parsAWEN", "pHcM", "catalanHcMod")
if (WITH_V2) OBJS <- c(OBJS,
         c("pCROB2", "pCROBAS_Ritika2", "speciesNam2", "nparsAll2",
           "inDclct_def2", "inAclct_def2",
           "pPREL2", "pLUEtrees2", "pLUEgv2",
           "parsAWEN2", "pHcM2"))

if (CHECK) {
  # compare what we just built against what the installed packages hold
  cmp <- function(nm, pkg, obj = nm) {
    got <- get(nm)
    # inherits = FALSE, or get() walks out of the namespace and finds the
    # other package's object of the same name on the search path
    want <- tryCatch(get(obj, envir = asNamespace(pkg), inherits = FALSE),
                     error = function(e) NULL)
    if (is.null(want)) return(sprintf("%-18s %-11s ASSENTE nel pacchetto", nm, pkg))
    a <- unlist(got); b <- unlist(want)
    if (length(a) != length(b))
      return(sprintf("%-18s %-11s DIMENSIONI %s contro %s", nm, pkg,
                     length(a), length(b)))
    if (identical(unname(got), unname(want)))
      return(sprintf("%-18s %-11s identico", nm, pkg))
    if (is.character(a) || is.character(b))
      return(sprintf("%-18s %-11s %s", nm, pkg,
                     if (identical(unname(a), unname(b))) "valori uguali"
                     else sprintf("DIVERSO: %s contro %s",
                                  paste(utils::head(unname(a), 3), collapse=","),
                                  paste(utils::head(unname(b), 3), collapse=","))))
    na <- suppressWarnings(as.numeric(a)); nb <- suppressWarnings(as.numeric(b))
    both_na <- is.na(na) & is.na(nb)
    d <- suppressWarnings(max(abs(na - nb)[!both_na], na.rm = TRUE))
    if (!is.finite(d)) d <- 0
    sprintf("%-18s %-11s %s", nm, pkg,
            if (d < 1e-10) "valori uguali" else sprintf("DIVERSO (scarto %.4g)", d))
  }
  for (o in OBJS) {
    v2 <- grepl("2$", o)
    cat("  ", cmp(o, if (v2) "Rprebasso2" else "Rprebasso",
                  if (v2) sub("2$", "", o) else o), "\n")
  }
} else {
  save(list = OBJS, file = OUT, compress = "xz")
  cat("  scritti", length(OBJS), "oggetti in", OUT, "\n")
}
