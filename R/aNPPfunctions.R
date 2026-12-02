prepPSPaNPP <- function(studyAreaANPP, PSPgis, PSPmeasure, PSPplot, sppEquivLong,
                        useHeight, biomassModel, PSPperiod, minDBH, sppEquiv = NULL,
                        mergeHybridSprucePSP = NA_character_, excludeBECzones = character(0),
                        BECzones = NULL) {
  ## crop points to studyArea
  if (!is.null(studyAreaANPP)) {
    studyAreaANPP <- st_as_sf(studyAreaANPP) # in case SPDF
    studyAreaANPP <- st_transform(x = studyAreaANPP, crs = st_crs(PSPgis))
    message(cli::col_yellow("Filtering PSPs for ANPP to study Area..."))
    PSP_sa <- PSPgis[studyAreaANPP,] |>
      as.data.table() |> # PSPgis may be a plain sf data.frame, which setkey() rejects
      setkey(OrigPlotID1)
    message(cli::col_yellow(paste0("There are "), nrow(PSP_sa), " PSPs in your study area"))
    if (nrow(PSP_sa) == 0) {
      stop("subsetting PSPs to those within studyAreaANPP appears to ",
      "have removed all of them...please review")
    }
    ## filter other PSP datasets to those in study Area
    PSPmeasure <- PSPmeasure[OrigPlotID1 %in% PSP_sa$OrigPlotID1, ]
    PSPplot <- PSPplot[OrigPlotID1 %in% PSP_sa$OrigPlotID1, ]
  }

  ## filter data by study period
  message(cli::col_yellow("Filtering PSPs for ANPP by study period..."))
  PSPmeasure <- PSPmeasure[MeasureYear > min(PSPperiod) & MeasureYear < max(PSPperiod), ]
  PSPplot <- PSPplot[MeasureYear > min(PSPperiod) & MeasureYear < max(PSPperiod), ]
  PSPmeasure <- PSPmeasure[PSPplot, on = c("MeasureID", "OrigPlotID1", "MeasureYear", "source")]

  ## TODO: this should be parameterized - besides its tree density you want not the raw count
  ## filter by > 30 trees at first measurement (P) to ensure forest.
  forestPlots <- PSPmeasure[MeasureYear == baseYear, .(measures = .N), OrigPlotID1] %>%
    .[measures >= 30, ]

  PSPmeasure <- PSPmeasure[OrigPlotID1 %in% forestPlots$OrigPlotID1, ]
  PSPplot <- PSPplot[OrigPlotID1 %in% PSPmeasure$OrigPlotID1, ]

  ## Restrict to trees >= minDBH. Maybe necessary to get rid of small trees when they are inconsistently
  ## recorded. Each plot's own recorded minimum DBH (PSPplot's `minDBH` column, added by the join above)
  ## is a floor: a tree is kept if its DBH reaches the larger of the two, so the default minDBH = 0 keeps
  ## the trees at or above their plot's minimum. Computed outside `[`, where that column would mask the
  ## argument
  dbhFloor <- minDBH
  if ("minDBH" %in% names(PSPmeasure)) {
    dbhFloor <- pmax(minDBH, PSPmeasure[["minDBH"]])
  }
  keepTrees <- PSPmeasure$DBH >= dbhFloor
  PSPmeasure <- PSPmeasure[keepTrees]
  ## decide what to do about above line and stem/density. PES approach is to just fix the data...
  
  #get column for estimating biomass
  PSPmeasure <- sppEquivLong[PSPmeasure, on = c("Latin_full" = "Species")]
  PSPmeasure[is.na(SpBiomassEq), SpBiomassEq := ""] #biomassCalculation errors with NA

  #Calculate biomass
  #Height must be calculated separately if there are NA heights -
  if (useHeight & !is.null(PSPmeasure$Height)) {
    PSPmeasureNoHeight <- PSPmeasure[is.na(Height)]
    PSPmeasureHeight <- PSPmeasure[!is.na(Height)]
    tempOut <- biomassCalculation(species = PSPmeasureHeight$SpBiomassEq,
                                  DBH = PSPmeasureHeight$DBH,
                                  height = PSPmeasureHeight$Height,
                                  includeHeight = TRUE,
                                  equationSource = biomassModel)
    ## check if height is missing, join if so -- function fails if data.table is empty
    if (nrow(PSPmeasureNoHeight) > 0) {
      tempOutNoHeight <- biomassCalculation(species = PSPmeasureNoHeight$SpBiomassEq,
                                            DBH = PSPmeasureNoHeight$DBH,
                                            height = PSPmeasureNoHeight$Height,
                                            includeHeight = FALSE,
                                            equationSource = biomassModel)
      tempOut$biomass <- c(tempOut$biomass, tempOutNoHeight$biomass)
      tempOut$missedSpecies <- c(tempOut$missedSpecies, tempOutNoHeight$missedSpecies)
      PSPmeasure <- rbind(PSPmeasureHeight, PSPmeasureNoHeight)
    }
    PSPmeasure[, biomass := tempOut$biomass]
    setkey(PSPmeasure, MeasureID, OrigPlotID1, TreeNumber)
  } else {
    tempOut <- biomassCalculation(species = PSPmeasure$SpBiomassEq,
                                  DBH = PSPmeasure$DBH,
                                  height = PSPmeasure$Height,
                                  includeHeight = useHeight,
                                  equationSource = biomassModel)
    PSPmeasure$biomass <- tempOut$biomass
  }
  # message(cli::col_yellow("No PSP biomass estimate possible for these species: "))
  # message(cli::col_yellow(paste(unique(tempOut$missedSpecies), collapse = ", ")))

  ## BC hybrid-zone "Picea glauca" -> the hybrid that sppEquiv merged into Pice_eng. After the
  ## biomass calculation: biomass keeps the species' own equation, only the species grouping follows
  if (!is.null(sppEquiv)) {
    PSPmeasure <- relabelHybridSprucePSP(PSPmeasure, PSPgis, sppEquiv, mergeHybridSprucePSP,
                                         excludeBECzones, BECzones, speciesCol = "Latin_full")
  }

  #bad biomass estimate
  PSPmeasure <- PSPmeasure[biomass != 0]
  #keep objects as small as possible
  PSPmeasure[, c("status", "first_tree_year", "last_tree_year", "diff_dbh") := NULL]

  ## add stand age estimate
  PSPmeasure[, standAge := baseSA + MeasureYear - baseYear]
  PSPmeasure <- PSPmeasure[standAge > 0]
  PSPmeasure <- PSPmeasure[!is.na(biomass)]

  ## divide biomass by 10 to convert kg/ha to g/m2, the LandR unit
  PSPmeasure[, biomass := biomass/10]

  return(PSPmeasure)
}

buildGrowthCurves <- function(PSPdata, speciesCol, sppEquiv, quantileAgeSubset,
                              minimumSampleSize, speciesFittingApproach = "focal") {
  if (identical(speciesFittingApproach, "all")) {
    stop("speciesFittingApproach = 'all' is no longer supported: it has failed since December 2021, ",
         "and the current fitting has no pooled all-species fit. ",
         "Use 'focal' (default), 'pairwise' or 'single'.")
  }
  if (!isTRUE(speciesFittingApproach %in% c("focal", "pairwise", "single"))) {
    stop("speciesFittingApproach must be one of 'focal', 'pairwise' or 'single'.")
  }
  ## must filter PSPdata by all sppEquiv$PSP with same sppEquivCol
  if (!isTRUE(speciesCol %in% colnames(sppEquiv))) {
    stop("sppEquivCol not in sppEquiv")
  }

  gcSpecies <- speciesFittingApproach
  if (identical(speciesFittingApproach, "single")) {
    gcSpecies <- unique(sppEquiv[[speciesCol]])
  }
  gcSpecies <- setNames(nm = gcSpecies)

  SpPSP <- copy(PSPdata)
  #SpPSP has SpBiomassEq, Latin_full and PSP
  sppEquivShort <- unique(sppEquiv[, .SD, .SDcols = c("Latin_full", speciesCol)])
  
  SpPSP[, speciesTemp := LandR::equivalentName(value = Latin_full, df = sppEquiv,
                                               column = speciesCol)]
  #probably do setnames, Species, and make things NULL
  
  
  
  
  SpPSP[, "areaAdjustedB" := biomass/PlotSize]
  SpPSP  <- SpPSP[, "plotBiomass" := sum(areaAdjustedB), .(MeasureID)]
  SpPSP[, "spPlotBiomass" := sum(areaAdjustedB), .(MeasureID, speciesTemp)]
  SpPSP[, "spDom" := spPlotBiomass/plotBiomass, .(MeasureID)]

  #remove these AFTER calculating stand biomass and dominance
  whNA <- is.na(SpPSP$speciesTemp)
  if (any(whNA)) {
    message(cli::col_yellow("Removing ", paste(unique(SpPSP$Latin_full[whNA]), collapse = ", ")))
    message(cli::col_yellow("   ... because they are not in sppEquiv"))
    SpPSP <- SpPSP[!whNA]
  }
  SpPSP <- SpPSP[Latin_full %in% sppEquiv[["Latin_full"]]]
  freq <- SpPSP[, .(N = .N, spDom = spDom[1]), .(speciesTemp, MeasureID)]
  SpPSP[, c("SpBiomassEq", "source", "PSP", "Latin_full", "Elevation") := NULL]
  SpPSP[, speciesTemp := as.factor(speciesTemp)]
  if (speciesFittingApproach %in% c("focal", "pairwise")) {
    ## subset to species-of-interest using relative biomass (dominance)
    freq <- freq[spDom > 0.2] # minimum 20% dominance for pairwise or focal

    speciesComp <- freq[, .(numSp = .N, spComp = paste(speciesTemp, collapse = "__")), by = "MeasureID"]
    ## Pick only 2 species plots when using "pairwise"
    if (isTRUE(speciesFittingApproach == "pairwise")) {
      speciesComp <- speciesComp[numSp == 2]
    }
    speciesCompN <- speciesComp[, .N, by = "spComp"]

    gcSpecies1 <- unique(sppEquiv[[speciesCol]]) |> setNames(nm = _)
    gcSpecies2 <- unique(speciesComp$spComp) |> setNames(nm = _)
    speciesForSplit <- if (isTRUE(speciesFittingApproach == "pairwise")) gcSpecies2 else gcSpecies1
    speciesCompListAll <- split(speciesComp, speciesComp$spComp)
    ## The plots of each fit: under "pairwise", those of its own pair; under "focal", those of every
    ## composition the species is part of. Species codes are matched whole: matched as substrings
    ## (grepl), a code that is part of another (Pice_eng in Pice_eng_gla) drew that species' plots.
    compMembers <- strsplit(names(speciesCompListAll), "__", fixed = TRUE)
    speciesCompList <- lapply(speciesForSplit, function(spName) {
      inComp <- if (isTRUE(speciesFittingApproach == "pairwise")) {
        names(speciesCompListAll) == spName
      } else {
        vapply(compMembers, function(members) spName %in% members, logical(1))
      }
      rbindlist(speciesCompListAll[inComp])
    })
    SpPSPList <- lapply(speciesCompList, function(speciesCompInner) {
      SpPSP[MeasureID %in% speciesCompInner$MeasureID][spDom > 0.2]
    })
    if (isTRUE(speciesFittingApproach == "focal")) {
      SpPSPList <- Map(psp = SpPSPList, spName = names(SpPSPList), function(psp, spName) {
        psp[speciesTemp != spName, speciesTemp := "Other"]
        ## pool the non-focal species: "Other" biomass and dominance are their sum in each plot measurement
        psp[speciesTemp == "Other", spPlotBiomass := sum(areaAdjustedB), by = "MeasureID"]
        psp[speciesTemp == "Other", spDom := spPlotBiomass / plotBiomass]
      })
    }
  } else {
    ## subset to species-of-interest using relative biomass (dominance)
    SpPSP <- SpPSP[spDom > 0.5] # minimum 50% dominance for single
    SpPSPList <- split(SpPSP, SpPSP$speciesTemp)
  }
  
  speciesForCurves <- names(SpPSPList) |> setNames(nm = _)
  message(cli::col_yellow("-----------------------------------------------"))
  message(cli::col_yellow("building growth curves from PSP data: "))
  outputGCs <- Map(
    f = buildModels,
    species = speciesForCurves,
    psp = SpPSPList,
    MoreArgs = list(
      speciesEquiv = sppEquiv,
      sppCol = speciesCol,
      minSize = minimumSampleSize,
      q = quantileAgeSubset
    )
  )

  return(outputGCs)
}

modifySpeciesTable <- function(GCs, speciesTable, factorialTraits, factorialBiomass, sppEquiv,
                               sppEquivCol, inflationFactorKey, standAgesForFitting,
                               approach, maxBInFactorial) {
  species <- names(GCs)
  names(species) <- species
  outputTraits <- list()

  ## previously species column was renamed speciesCode in other modules
  try(setnames(factorialTraits, old = "species", new = "speciesCode"), silent = TRUE)
  ## Make column with Sp which is Sp1 and Sp2 in both datasets
  set(factorialBiomass, NULL, "Sp", gsub(".+_(Sp.)", "\\1", factorialBiomass$species, perl = TRUE))
  set(setDT(factorialTraits), NULL, "Sp", gsub(".+_(Sp.)", "\\1", factorialTraits$species, perl = TRUE))

  factorialTraitsThatVary <- sapply(factorialTraits, function(x) length(unique(x)) > 1)
  #this must include longevity even if it does not vary
  factorialTraitsThatVary <- unique(c(names(factorialTraitsThatVary)[factorialTraitsThatVary], 
                                    "longevity"))
  factorialTraitsVarying <- factorialTraits[, ..factorialTraitsThatVary]
  rm(factorialTraits)
  GCtrans <- purrr::transpose(GCs)
  originalData <- rbindlist(GCtrans$originalData, idcol = "Pair")

  startsWithLetter <- ifelse(approach == "single", "A", "Sp")
  #Sp beginning with A are numbered A1-AN, where N = the factorial of species traits
  #these were not grown with competition, unlike the "Sp1/Sp2" paired groups

  factorialBiomass <- factorialBiomass[startsWith(factorialBiomass$Sp, startsWithLetter)]
  if (startsWithLetter == "A") {factorialBiomass[, Sp := "Sp1"]}
  gc() #these objects can be enormous - recommend gc

  ## join with inflationFactorKey
  suppressWarnings(set(inflationFactorKey, NULL, "species", NULL))
  tempTraits <- copy(factorialTraitsVarying)
  #do not hard-code join cols in case they do not vary
  inflationFactorKey[, pixelGroup := NULL]
  tempTraits <- inflationFactorKey[tempTraits,
                                   on = intersect(names(tempTraits), names(inflationFactorKey))]
  tempTraits <- tempTraits[, .(speciesCode, inflationFactor)]
  factorialBiomass <- tempTraits[factorialBiomass, on = "speciesCode"]

  ## Take only 2-cohort pixels -- they will start with Sp -- unless fitting single
  factorialTraitsVarying <- factorialTraitsVarying[startsWith(
    factorialTraitsVarying$Sp, startsWithLetter)]
  if (startsWithLetter == "A") {factorialTraitsVarying[, Sp := "Sp1"]}

  setnames(factorialBiomass, "age", "standAge")

  message("Estimate species parameters; minimizing diff between statistical fit and Biomass_core experiment")
  gc()

  ## vastly faster than previous unique(factorialBiomass$age)
  fbAgeSampleSize <- 1e5
  if (length(factorialBiomass$standAge) > fbAgeSampleSize) {
    fbAgeSample <- sort(unique(sample(factorialBiomass$standAge, fbAgeSampleSize)))
  } else {
    fbAgeSample <- sort(unique(factorialBiomass$standAge))
  }
  fbAges <- seq(1, max(factorialTraitsVarying$longevity), fbAgeSample[2] - fbAgeSample[1])
  rm(fbAgeSample)
  outputTraits <- Map(name = species, GC = GCs, f = editSpeciesTraits,
                      MoreArgs = list(traits = speciesTable, fT = factorialTraitsVarying, fB = factorialBiomass,
                                       speciesEquiv = sppEquiv, sppCol = sppEquivCol, standAge = fbAges,
                                       standAgesForFitting = standAgesForFitting,
                                       approach = approach, maxBInFactorial = maxBInFactorial))

  outputTraits <- outputTraits[!sapply(outputTraits, is.null)] #remove bad fits
  outputTraitsT <- purrr::transpose(outputTraits)
  fullDataAll <- rbindlist(outputTraitsT$fullData, idcol = "Pair")
  newTraits <- rbindlist(outputTraitsT$bestTraits, idcol = "Pair")
  newTraitsAll <- rbindlist(outputTraitsT$bestTraitsAll, idcol = "Pair")
  llAll <- rbindlist(outputTraitsT$ll, idcol = "Pair")
  rm(GCtrans, factorialBiomass, factorialTraitsVarying)
  gc()
  newTraits <- limitToSpeciesLongevity(newTraits, speciesTable)
  ## A species longer- or shorter-lived than the whole factorial grid gets the traits fitted at the
  ## grid's largest or smallest longevity only, not a mix of the two either side of its own, and the
  ## species keeps its own longevity below, so those traits (inflationFactor in particular) do not
  ## quite match it.
  offGrid <- longevityOutsideGrid(newTraits, speciesTable)
  if (nrow(offGrid)) {
    warning("Longevity outside the factorial's range of longevities: ",
            paste0(offGrid$species, " (", offGrid$longevity, "; traits fitted at ",
                   offGrid$gridLongevity, ")", collapse = ", "),
            ". Their growthcurve, mortalityshape, mANPPproportion and inflationFactor are those fitted",
            " at that one grid longevity, and inflationFactor depends on longevity. A factorial whose",
            " longevities bracket theirs avoids this.", call. = FALSE)
  }
  llTable <- limitToSpeciesLongevity(newTraitsAll, speciesTable)[, c("species", "growthcurve", "mANPPproportion",
                                                                    "llNonLinDelta")]
  rm(newTraitsAll)

  ## Collapse new traits and replace old traits
  newTraits[, AICWeights := exp( -0.5 * llNonLinDelta)]
  newTraits[, AICWeightsStd := AICWeights/sum(AICWeights), by = "species"]

  ## AIC-weighted traits per species, written over the species table's below. Not `longevity`: it only
  ## selects the factorial curves to fit from (limitToSpeciesLongevity()), and its weighted mean is a mix
  ## of the grid longevities either side of the species' own, or the grid's largest for a longer-lived one
  bestWeighted <- newTraits[, .(growthcurve = sum(AICWeightsStd * growthcurve),
                                mortalityshape = round(sum(AICWeightsStd * mortalityshape), 0),
                                mANPPproportion = sum(AICWeightsStd * mANPPproportion),
                                inflationFactor = round(sum(AICWeightsStd * inflationFactor), 3)),
                            by = "species"]
  ## the unrounded weighted fits, for `balanceGrowth`
  bestUnrounded <- bestWeighted[, c("species", "growthcurve", "mANPPproportion")]
  set(bestWeighted, NULL, "growthcurve", round(bestWeighted$growthcurve, 2))
  set(bestWeighted, NULL, "mANPPproportion", round(bestWeighted$mANPPproportion, 3))
  speciesTable <- copy(speciesTable)
  bestWeighted <- speciesTable[match(bestWeighted$species, species),
                               c(names(bestWeighted)) := bestWeighted]

  newTraits[, best := min(llNonLinDelta), .(species)]
  bestIndCurves <- newTraits[llNonLinDelta == best, .(pixelGroup), .(species)]
  bestIndCurves <- fullDataAll[bestIndCurves, on = c("species", "pixelGroup")]
  ## some pixelGroups are tied with ll and
  bestIndCurves <- bestIndCurves[, .(BscaledNonLinear = mean(BscaledNonLinear),
                                     predNonLinear = mean(predNonLinear)),
                                 c("species", "standAge", "Pair")]
  # ll2 <- fullDataAll[, .(BscaledNonLinear = mean(BscaledNonLinear),
  #                        predNonLinear = mean(predNonLinear)),
  #                    c("species", "standAge", "Pair")]
  # rm(fullDataAll)
  ymaxes <- max(bestIndCurves$BscaledNonLinear, bestIndCurves$predNonLinear) * 1.05

  gg <- ggplot(bestIndCurves, aes(x = standAge, colour = species)) +
    geom_point(data = originalData, aes(standAge, biomass, colour = speciesTemp),
               size = 0.25, alpha = 0.3) +
    geom_line(aes(y = BscaledNonLinear, linetype = "LandR"), size = 2) +
    geom_line(aes(y = predNonLinear, linetype = "Non-Linear"), size = 2) +
    scale_linetype_manual(name = "Curve", values = c("LandR" = "solid", "Non-Linear" = "twodash")) +
    guides(linetype = guide_legend(override.aes = list(size = 1.2, colour = "black", lwd = 1))) +
    facet_wrap(~ Pair, nrow = ceiling(sqrt(length(outputTraits))), scales = "fixed") +
    xlim(c(0, max(bestIndCurves$standAge))) + # ggplot2::scale_y_log() +
    ylim(c(0, ymaxes)) +
    labs( y = "Biomass", x = "Stand Age", colour = "Species") +
    ggtitle("Comparing best LandR and Non-linear curves") +
    theme_bw()

  ## `landisCurves` (bestIndCurves): the per-species fitted curves -- `BscaledNonLinear` is the
  ## LANDIS-version growth curve, `predNonLinear` the Chapman-Richards fit -- by species and standAge.
  ## `psp` (originalData): the PSP observations used for the fits (`biomass` by `standAge` and species,
  ## with `OrigPlotID1` for joining to plot locations / ecoregion). Both surfaced for the module's LANDIS
  ## mode (`P(sim)$landis`); harmless otherwise.
  return(list(best = bestWeighted, bestUnrounded = bestUnrounded, llTable = llTable,
              gg = gg, landisCurves = bestIndCurves, psp = originalData))
}

## The fitted species whose own longevity is outside the grid longevities their traits were fitted at.
## limitToSpeciesLongevity() keeps the factorial curves at the grid longevities either side of each
## species' own, so these are the species longer- or shorter-lived than the whole grid, fitted at its
## largest or smallest longevity only. `newTraits` is limitToSpeciesLongevity()'s output.
longevityOutsideGrid <- function(newTraits, speciesTable) {
  grid <- unique(newTraits[, c("species", "longevity")])
  grid <- grid[, .(gridMin = min(longevity), gridMax = max(longevity)), by = "species"]
  own <- speciesTable[species %in% grid$species, c("species", "longevity")]
  out <- grid[own, on = "species"]
  out[longevity > gridMax | longevity < gridMin,
      .(species, longevity, gridLongevity = ifelse(longevity > gridMax, gridMax, gridMin))]
}

## Limit traits to those nearest to the longevity provided in the species table
limitToSpeciesLongevity <- function(newTraits, speciesTable) {
  ## Take next higher longevity (the -Inf in the rolling joing, on the "last" join column i.e., longevity)
  suppressWarnings(set(setDT(newTraits), NULL, "longevityOrigFac", newTraits$longevity))

  bt2 <- newTraits[speciesTable[, c("species", "longevity")],
                   on = c("species", "longevity"), roll = -Inf]
  bt2[, longevity := longevityOrigFac]
  bt2 <- unique(bt2[, c("species", "longevity")], by = c("species"))
  bt1 <- newTraits[speciesTable[, c("species", "longevity")],
                   on = c("species", "longevity"), roll = Inf]
  bt1[, longevity := longevityOrigFac]
  bt1 <- unique(bt1[, c("species", "longevity")], by = c("species"))
  speciesTableNew <- na.omit(rbindlist(list(bt1, bt2)))
  newTraits[speciesTableNew, on = c("species", "longevity")]
}

## Seed the RNG and return a function that restores the caller's RNG state (call it on exit), so a
## function's random draws neither depend on nor change the RNG stream it was called from.
localSeed <- function(seed) {
  hadSeed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  oldSeed <- if (hadSeed) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  set.seed(seed)
  function() {
    if (hadSeed) {
      assign(".Random.seed", oldSeed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
}

## Names of the fitted parameters that sit on a bound of a bounded ("port") fit: the data do not pin
## them down, so the curve is not identified.
paramsOnBound <- function(cf, lower, upper, tol = 1e-4) {
  nm <- intersect(names(cf), names(lower))
  span <- pmax(abs(upper[nm] - lower[nm]), .Machine$double.eps)
  nm[abs(cf[nm] - lower[nm]) <= tol * span | abs(cf[nm] - upper[nm]) <= tol * span]
}

## A "try-error" for a model whose bounded optimum is on a bound, so editSpeciesTraits() and the AIC
## selection treat it like any other model that was not fit.
notIdentifiable <- function(model, onBound) {
  msg <- paste0("Error : ", model, " optimum on parameter bound(s) ", paste(onBound, collapse = ", "),
                ": the curve is not identifiable from these data\n")
  structure(msg, class = "try-error",
            condition = simpleError(trimws(sub("^Error : ", "", msg))))
}

buildModels <- function(species, psp, speciesEquiv, sppCol, minSize, q, seed = 1L) {
  if (class(q) == "list") {
    q <- q[[species]]
  }

  standData <- psp[, .(PlotSize = PlotSize[1], standAge = standAge[1],
                       biomass = spPlotBiomass[1], spDom = spDom[1]),
                   by = .(speciesTemp, MeasureYear, OrigPlotID1)]

  ## test if there are sufficient plots to estimate traits: the plot-years each curve is fitted to.
  ## Counting the rows of `standData` counted a plot-year twice under "focal" when another species was
  ## also co-dominant (its "Other" row is not fitted), and under "pairwise" once per species of the pair.
  nPlotYears <- fittedPlotYears(standData)
  if (nPlotYears < minSize) {
    GC <- "insufficient data"
    names(GC) <- species

    warning("insufficient PSP data to estimate traits for ", species, ": ", nPlotYears,
            " plot-years (plot x measurement year), fewer than minimumPlots (", minSize, ")")

    return(GC)
  }

  ## The random draws below (synthetic young stands, their spread, the fits' start values) come from
  ## this function's own `seed`, and the caller's RNG state is restored on exit: drawn from the
  ## simulation's RNG stream, whether a species' curve could be fit changed with anything that used
  ## random numbers earlier in the run.
  restoreRNG <- localSeed(seed)
  on.exit(restoreRNG(), add = TRUE)

  ## By default removing the 95th percentile of age - these points are usually too scattered to produce reliable estimates
  standData <- standData[standAge < quantile(standData$standAge, probs = q/100),]
  simulatedData <- simulateYoungStands(cohortData = standData, N = 50)
  simData <- rbindlist(list(standData, simulatedData), fill = TRUE)

  ## This weights the real data by spDominance, without distorting the mean of fake data.
  Realweights <- standData$spDom/mean(standData$spDom)
  Fakeweights <- rep(1, times = nrow(simulatedData))
  simData$Weights <- c(Realweights, Fakeweights)

  species <- na.omit(unique(simData$speciesTemp))

  ## Spread out the 0s so they are in the first 10 years.
  simData2 <- copy(simData)
  len <- sum(simData2$standAge <= 10)
  simData2[standAge <= 10, standAge := sample(1:10, size = len, replace = TRUE)]
  len <- sum(simData2$biomass <= 100)
  simData2[biomass <= 100, biomass := sample(1:100, size = len, replace = TRUE)]

  models <- list()
  models$CR <- list(
    eqn = "biomass ~ A * (1 - exp(-k * standAge))^p",
    plim = c(min = 1, max = 80),
    Alim = c(max(simData2$biomass) * c(min = 0.3, max = 0.9)),
    klim = c(min = 0.0001, max = 0.13))

  # models$Weibull <- list(
  #   eqn = "biomass ~ A * (1 - exp(-k * standAge^p))",
  #   plim = c(min = 1, max = 80),
  #   Alim = c(max(simData2$biomass) * c(min = 0.3, max = 0.9)),
  #   klim = c(min = 0.0001, max = 0.13))
  # models$Korf <- list(
  #   eqn = "biomass ~ A * (exp(-k * standAge^(-p)))",
  #   plim = c(min = 0.01, max = 1),
  #   Alim = c(max(simData2$biomass) * c(min = 0.3, max = 0.9)),
  #   klim = c(min = 2, max = 20))

  models$Gompertz <- list(
    eqn = "biomass ~ A * (exp(-k * exp(-p * standAge)))",
    plim = c(min = 0.01, max = 1),
    Alim = c(max(simData2$biomass) * c(min = 0.3, max = 0.9)),
    klim = c(min = 2, max = 20))

  models$Logistic <- list(
    eqn = "biomass ~ A / (1 + k * exp(-p * standAge))",
    plim = c(min = 0.001, max = 1),
    Alim = c(max(simData2$biomass) * c(min = 0.3, max = 0.9)) )
  models$Logistic$klim <- c(min = 10, max = max(models$Logistic$Alim))

  # models$Levakovic <- list(
  #   eqn = "biomass ~ A * (standAge ^ 2 / (k + standAge ^ 2)) ^ p",
  #   plim = c(min = 1, max = 6),
  #   Alim = c(max(simData2$biomass) * c(min = 0.3, max = 0.9)) )
  # models$Levakovic$klim <- c(min = 150, max = max(models$Levakovic$Alim) * 0.3)

  nlsouts <- list()

  #   plot(simData2$standAge, simData2$biomass, pch = 19, cex = 0.5)
  #   model <- "Korf"
  #   standAge <- 1:200;
  #   A <- 23500
  #   k <- 4
  #   p <- 0.3
  #   points(col = "green", standAge, eval(parse(text = models[[model]])[[1]][[3]]), pch = 19, cex = 0.5)
  species <- as.character(species) |> setNames(nm = _)
  speciesForFits <- setdiff(species, "Other") |> setNames(nm = _)
  speciesForFitsMessage <- paste(speciesForFits, collapse = ", ")
  message(cli::col_yellow(
    speciesForFitsMessage, ": fitting Non-linear equations (Chapman-Richards, Logistic, Gompertz)"
  ))
  maxBoundHits <- 20L
  nlsouts <- lapply(speciesForFits, function(sp, spFitData = simData2) {
    datForFit <- spFitData[is.na(spFitData$speciesTemp) | spFitData$speciesTemp %in% sp]
    nlsoutInner <- list()
    for (model in names(models)) {
      eqnChar <- models[[model]]$eqn
      plim <- models[[model]]$plim
      Alim <- models[[model]]$Alim
      klim <- models[[model]]$klim
      ## Bounded fits: k and p within the model's own ranges, A within 0.1-2 x the largest biomass.
      ## Unbounded, a curve the data cannot pin down (e.g. plateau already reached by the youngest
      ## real stands) has its optimum at an extreme rate, so the fit either fails or converges by
      ## luck of the random starts. A fit whose optimum sits on a bound is rejected below.
      maxB <- max(simData2$biomass)
      lower <- c(A = 0.1 * maxB, k = klim[["min"]], p = plim[["min"]])
      upper <- c(A = 2 * maxB, k = klim[["max"]], p = plim[["max"]])
      onBound <- character(0)
      nBoundHits <- 0L
      for (ii in 1:700) {
        # Chapman Richards
        # https://www.srs.fs.usda.gov/pubs/gtr/gtr_srs092/gtr_srs092-068-coble.pdf
        fit <- try({
          robustbase::nlrob(as.formula(eqnChar, env = .GlobalEnv),
                            data = datForFit,
                            weights = Weights,
                            maxit = 200,
                            start = list(A = runif(1, Alim[["min"]], Alim[["max"]]),
                                         k = runif(1, klim[["min"]], klim[["max"]]),
                                         p = runif(1, plim[["min"]], plim[["max"]])
                            ),
                            algorithm = "port", lower = lower, upper = upper,
                            trace = FALSE)
        }, silent = TRUE
        )
        nlsoutInner[[model]] <- fit
        if (!is(fit, "try-error")) {
          onBound <- paramsOnBound(coef(fit), lower, upper)
          if (!length(onBound)) {
            break
          }
          ## another start may still find an interior optimum; give up after a few bound hits
          nBoundHits <- nBoundHits + 1L
          if (nBoundHits >= maxBoundHits) {
            break
          }
        }
      }
      if (length(onBound)) {
        nlsoutInner[[model]] <- notIdentifiable(model, onBound)
      }
    }
    nlsoutInner
  })

  nlsout <- lapply(nlsouts, function(nlsIn) {
    nlsIn[[which.min(sapply(nlsIn, function(x) if (is(x, "try-error")) 1e12 else AIC(x)))]]
  })

  ## Append the true data so we don't have the 0s involved when we subset by age quantile
  sppGrowthCurves <- list(originalData = standData,
                          simData = simData,
                          NonLinearModel = nlsout)

  return(sppGrowthCurves)
}

## TRUE if `GC`, an element of buildGrowthCurves()'s output, has a fitted growth curve for each of
## its species, which editSpeciesTraits() needs to estimate traits. FALSE for "insufficient data"
## (fewer than `minimumPlots` plot-years) and when every model of a species failed or was not
## identifiable.
isFittedGC <- function(GC) {
  if (!is.list(GC)) {
    return(FALSE)
  }
  classesNonLinear <- unlist(lapply(GC$NonLinearModel, class))
  !is.null(classesNonLinear) && !"try-error" %in% classesNonLinear
}

## The warning for a study area in which no species (or pair, under "pairwise") has a fitted growth
## curve: each one, and why. `GCs` is buildGrowthCurves()'s output.
noFittedCurvesMessage <- function(GCs, minimumPlots, studyAreaName = NA_character_) {
  tooFew <- vapply(GCs, function(GC) identical(as.vector(GC), "insufficient data"), logical(1))
  paste0(
    "No growth curve could be fitted from the PSP data",
    if (length(studyAreaName) && !is.na(studyAreaName)) paste0(" in ", studyAreaName),
    if (any(tooFew)) paste0("; fewer than minimumPlots (", minimumPlots, ") plot-years: ",
                            paste(names(GCs)[tooFew], collapse = ", ")),
    if (any(!tooFew)) paste0("; every fit failed or was not identifiable: ",
                             paste(names(GCs)[!tooFew], collapse = ", ")),
    if (!length(GCs)) "; no species to fit",
    ". Bypassing species traits estimation from PSP data, as with PSPdataTypes = 'none':",
    " the species traits given as input are used unchanged."
  )
}

editSpeciesTraits <- function(name, GC, traits, fT, fB, speciesEquiv, sppCol, maxBInFactorial,
                              standAge, standAgesForFitting = c(0, 150), approach) {

  nameOrig <- name
  if (grepl("__", name)) {
    name <- strsplit(name, "__")[[1]]
    names(name) <- name
  }
  message("Estimating fit for ", nameOrig)

  ## Subset traits to PSP species, return unchanged if no GC present
  traits <- traits[species %in% name]
  ## with two species - the gc might converge for one only
  ## this structure is to catch try-errors in both pairwise and single
  ## (Init() bypasses trait estimation when no GC passes isFittedGC(), so the two must agree)
  if (!isFittedGC(GC)) {
    msg <- if (!is.list(GC)) {
      paste(GC)
    } else if (length(GC$NonLinearModel)) {
      paste(GC$NonLinearModel)
    } else {
      "NULL"
    }
    message("not estimating traits for ", name, " as model was not fit. Output of fitting attempt:")
    message(msg)
    return(NULL)
  }

  #under focal or pairwise, there will be two species in original data
  maxBiomass <- GC$originalData[, .(maxBiomass = max(biomass)), "speciesTemp"]
  setorderv(maxBiomass, "maxBiomass", order = -1L)

  set(maxBiomass, NULL, "Sp", paste0("Sp", 1:nrow(maxBiomass)))
  # match whether species of interest is Sp1 or Sp2
  # (the name is dependent on which species had higher max biomass)
  SpNames <- maxBiomass$Sp[match(names(GC$NonLinearModel), maxBiomass$speciesTemp)]
  SpMapping <- data.table(Sp = SpNames, species = name)
  names(GC$NonLinearModel) <- SpNames

  ## standAge originally calculated from fB$standAge, but this is vastly slower
  standAge <- standAge[standAge <= max(standAgesForFitting) & standAge >= min(standAgesForFitting)]
  predGrid <- as.data.table(expand.grid(Sp = SpNames, standAge = standAge))

  ## Predict from statistical fits to data
  #TODO: confirm that this should only predict for species of interest, even under focal and pairwise
  predGrid[, `:=`(
    predNonLinear = predict(GC$NonLinearModel[[unlist(.BY)]], .SD)
  ), by = "Sp", .SDcols = "standAge"]

  ## misses points past longevity -- have to expand explicitly the standAges for each "speciesCode"

  dt <- as.data.table(expand.grid(speciesCode = unique(fB$speciesCode), standAge = unique(predGrid$standAge)))
  #make Sp column with whether species is Sp1 or Sp2 - under single, it is only Sp1
  if (approach == "single") {
    dt[, Sp := "Sp1"]
  } else {
    set(dt, NULL, "Sp", gsub(".+_", "", dt$speciesCode))
  }

  #join predGrid so dt has the predicted biomass from data
  #next, scale simulated biomass based on difference in real and simulated max
  dt <- dt[predGrid, on = c("standAge", "Sp")]

  candFB <- fB[dt, on = c("standAge", "speciesCode", "Sp")] # exclude points past longevity?

  if (any(is.na(candFB$B))) {
    stop("error occurred joining factorial data with growth curve due to NA values of B. ",
         "Please debug factorial object -- check that param minCohortBiomass does not cause ",
         "removal of species prior to longevity")
    #this occurred once when longevity was accidentally created with values < standAgesForFitting
    #ultimately NA values passed in the predict downstream, which triggers an error
    #then with extremely low mortalityshape, B dropped to 1 before age 100
  }
  whNA <- which(is.na(candFB$B))
  set(candFB, whNA, "B", 0L)
  candFB[, `:=`(
    pixelGroup = pixelGroup[1],
    inflationFactor = inflationFactor[1]), by = "speciesCode"]

  #scale the simulated biomass (with maxB likely 5000) by the real max biomass in data
  scaleFactorNonLinear <- max(predGrid$predNonLinear)/maxBInFactorial
  stdevNonLinear <- sd(predGrid$predNonLinear)

  set(candFB, NULL, "BscaledNonLinear", candFB$B * scaleFactorNonLinear * candFB$inflationFactor)

  ## Curve matching - calcualte log-likelihood of each biomass increment based on non-linear curve
  ll <- candFB[, .(llNonLinear = sum(dnorm(x = BscaledNonLinear, mean = predNonLinear,
                                           sd = stdevNonLinear, log = TRUE))),
               .(pixelGroup)]
  ## Sort them so that best is on top
  setorderv(ll, "llNonLinear", order = -1L)
  # standardize the difference
  ll[, c("llNonLinDelta") := list(abs(llNonLinear - max(llNonLinear)))]
  set(ll, NULL, "llNonLinear", NULL)

  ## before the truncation below; `balanceGrowth` needs the likelihood away from the best fits
  llFull <- copy(ll)
  firstAge <- candFB[standAge == min(standAge), c("pixelGroup", "speciesCode", "inflationFactor")]

  #TODO: where does deltaDiff 2 come from?
  deltaDiff <- quantile(ll$llNonLinDelta, 0.25)
  ll <- ll[llNonLinDelta < deltaDiff]
  candFB <- candFB[ll, on = "pixelGroup"]
  varsToInteger <- c("BscaledNonLinear", "predNonLinear")
  set(candFB, NULL, varsToInteger, lapply(varsToInteger, function(v) asInteger(candFB[[v]])))

  ## Traits of each pixelGroup in a likelihood table
  traitsOf <- function(llTable) {
    rr <- firstAge[llTable, on = "pixelGroup", nomatch = NULL][, c("speciesCode", "llNonLinDelta", "inflationFactor")]
    SpMapping[fT[rr, on = c("speciesCode")], on = "Sp"]
  }
  ## Take the average of the best
  bestTraits <- traitsOf(ll)
  bestTraitsAll <- traitsOf(llFull)
  candFB <- SpMapping[candFB, on = "Sp"]
  rm(traitsOf, firstAge, llFull, fT, SpMapping, deltaDiff, fB)

  gc()
  return(list(bestTraits = bestTraits, bestTraitsAll = bestTraitsAll, fullData = candFB, ll = ll))
}

## The number of plot-years (unique plot x measurement year) that buildModels() fits each curve to:
## the smallest over the species fitted, i.e. all in `standData` except the co-dominant species that
## the "focal" approach pools as "Other", which are not fitted. 0 if there are none.
fittedPlotYears <- function(standData) {
  fitted <- standData[!is.na(speciesTemp) & speciesTemp != "Other"]
  if (nrow(fitted) == 0L) {
    return(0L)
  }
  plotYears <- unique(fitted, by = c("speciesTemp", "MeasureYear", "OrigPlotID1"))
  min(plotYears[, .N, by = "speciesTemp"]$N)
}
