## Everything in this file and any files in the R directory are sourced during `simInit()`;
## all functions and objects are put into the `simList`.
## To use objects, use `sim$xxx` (they are globally available to all modules).
## Functions can be used inside any function that was sourced in this module;
## they are namespaced to the module, just like functions in R packages.
## If exact location is required, functions will be: `sim$.mods$<moduleName>$FunctionName`.
defineModule(sim, list(
  name = "runIndex_Monitor",
  description = paste("Builds the multi-species annual report and regional gridded index",
                       "maps from models_Monitor's already-computed metaModel() prediction",
                       "rasters -- no new model fitting happens here. Extracted from the",
                       "former root-level runIndex.R script (see DECISIONS.md's 2026-09-28",
                       "\"runIndex_Monitor\" entry) so it gets SpaDES's own parameter",
                       "validation and an init-time check for whether the requested",
                       "indices/comparisons can actually be computed given which years'",
                       "metaModel() output actually exists."),
  keywords = c("bird monitor", "population index", "annual report", "regional index"),
  authors = structure(list(list(given = "Tati", family = "Micheletti", role = c("aut", "cre"),
                                 email = "tati.micheletti@gmail.com", comment = NULL),
                           list(given = "Lisa", family = "Hildebrand", role = "aut",
                                email = "lisa.hildebrand@ufz.de", comment = NULL)), class = "person"),
  childModules = character(0),
  version = list(runIndex_Monitor = "0.0.0.9000"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("NEWS.md", "README.md", "runIndex_Monitor.Rmd"),
  reqdPkgs = list("PredictiveEcology/SpaDES.core@development (>= 3.2.0)",
                   "terra", "mgcv", "geodata"),
  parameters = bindrows(
    defineParameter(".plots", "character", "screen", NA, NA,
                    "Used by Plots function, which can be optionally used here"),
    defineParameter(".plotInitialTime", "numeric", start(sim), NA, NA,
                    "Describes the simulation time at which the first plot event should occur."),
    defineParameter(".plotInterval", "numeric", NA, NA, NA,
                    "Describes the simulation time interval between plot events."),
    defineParameter(".saveInitialTime", "numeric", NA, NA, NA,
                    "Describes the simulation time at which the first save event should occur."),
    defineParameter(".saveInterval", "numeric", NA, NA, NA,
                    "This describes the simulation time interval between save events."),
    defineParameter(".studyAreaName", "character", NA, NA, NA,
                    "Human-readable name for the study area used - e.g., a hash of the study",
                          "area obtained using `reproducible::studyAreaName()`"),
    ## .seed is optional: `list('init' = 123)` will `set.seed(123)` for the `init` event only.
    defineParameter(".seed", "list", list(), NA, NA,
                    "Named list of seeds to use for each event (names)."),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    "Should caching of events or module be used?"),

    ## Species / years ---------------------------------------------------------------
    defineParameter("species", "character", NA_character_, NA, NA,
                    "Latin names of the FULL species roster the checkAllInputs polling",
                    "event waits on (e.g. sharedSpecies) -- no default (errors if unset).",
                    "Every one of these must have a complete metaModel() output before",
                    "the index/report computation actually runs."),
    defineParameter("indexSpecies", "character", NULL, NA, NA,
                    "NULL (default): use `species` -- every polled species is also",
                    "covered by the report/index. Otherwise a subset of `species` to",
                    "actually build the report/index for (e.g. a restricted test run)."),
    defineParameter("studyAreaSpec", "list", NULL, NA, NA,
                    "The study area (tools/sharedConfig.R: sharedStudyArea): list(label, countries, regions, shapefile). The regional index is computed inside it. NULL = Germany."),
    defineParameter("baselineYear", "numeric", 2005, NA, NA,
                    "Index baseline (2005 -- the first year with genuinely real",
                    "landscape-scale training data in this pipeline). Used by the",
                    "SBI/Analytical/MSI methods; the Chain method ignores it."),
    defineParameter("allYears", "numeric", NA_real_, NA, NA,
                    "Full year range to build the per-species/combined index time",
                    "series over -- no default (errors if unset); typically",
                    "predictionYears (see models_Monitor's parameter of the same name)."),
    defineParameter("currentYear", "numeric", NA_real_, NA, NA,
                    "The year this annual report is \"for\" -- no default (errors if",
                    "unset); typically max(habitatYears)."),
    defineParameter("outputTag", "character", "", NA, NA,
                    "\"\" (default): read metamodel_<label> and write annual_report / regional_index. A tag such as \"ens\" reads",
                    "metamodel_<label>_ens (the ensemble meta-model) and writes annual_report_ens / regional_index_ens, so the",
                    "two versions never overwrite each other."),
    defineParameter("groupSuffix", "character", "", NA, NA,
                    "Species GROUP of this run (2026-11-14; data/speciesGroups.csv, tools/sharedSpeciesGroups.R): \"\" (default, the group \"all\") = folder names as always.",
                    "\"_farmland\" etc. is added at the END of the folders the report and the regional index are written to (annual_report_<tag>_farmland, regional_index_<tag>_germany_farmland)",
                    "and to the community folder / replicate file of computeIndexUncertainty(), so a group never overwrites another. `species` must already be the species of the group."),
    defineParameter("restrictedYears", "numeric", NULL, NA, NA,
                    "NULL (default): skip the Chain-index robustness check. Otherwise",
                    "years with real (non-hindcast) ground truth (e.g. habitatYears) --",
                    "also computes the Chain index restricted to just these years."),
    defineParameter("changeThresh", "numeric", 0.05, NA, NA,
                    "Passed to computeChangeMaps() -- prevalence-change threshold."),
    defineParameter("extraIndexMethods", "character", character(0), NA, NA,
                    "v6 (2026-12-09): the Monitor reports ONE combined index, the MSI (DDA/PECBMS). Default character(0) = SBI, Analytical and Chain",
                    "are NOT computed. List any of \"SBI\", \"Analytical\", \"Chain\" here ONLY when they are explicitly asked for."),
    defineParameter("nBoot", "numeric", 999, NA, NA,
                    "Passed to computeCombinedIndex()/computeChainIndex() -- bootstrap reps."),
    defineParameter("nSim", "numeric", 1000, NA, NA,
                    "Passed to computeCombinedIndexMSI() -- Monte Carlo simulations."),
    defineParameter("useBootstrapSE", "logical", FALSE, NA, NA,
                    "Passed to computeAnnualReport() -- see its own docstring for the",
                    "spatial-SE-vs-bootstrap-SE tradeoff."),
    defineParameter("cellSizesM", "numeric", c(10000), NA, NA,
                    "Regional gridded-index cell sizes (m). Must match",
                    "sharedRegionalCellSizesM (sharedConfig.R, repo root)."),

    ## Cross-run automatic model selection ---------------------------------------------
    defineParameter("metaCandidatesRoot", "character", NULL, NA, NA,
                    "NULL (default): today's behavior -- one shared metaDir from this",
                    "run's own outputPath(sim), no scanning, no audit file. Otherwise a",
                    "path (e.g. \"outputs\") containing every run's output folder --",
                    "triggers auto-discovery of every completed metaModel() run for",
                    "each species across <metaCandidatesRoot>/*/metamodel_*/ (this run's",
                    "own output is naturally one such folder too), picks the best by",
                    "metaSelectionMetric, writes an audit CSV of every candidate",
                    "compared, and stages the winners before computeIndices runs. See",
                    "selectBestMetaPerSpecies()/buildResolvedMetaDir()."),
    defineParameter("metaSelectionMetric", "character", "D2", NA, NA,
                    "Which evalSDM() column (AUC/TSS/Kappa/Sens/Spec/PCC/D2/thresh)",
                    "decides the winner when metaCandidatesRoot is set. All columns are",
                    "logged in the audit regardless. Default D2 (explained deviance) --",
                    "matches the source paper's own scale-importance methodology and",
                    "metaModel()'s ridge-GLM family."),

    ## Scale resolutions (to reconstruct metamodelLabel(), must match models_Monitor's) --
    defineParameter("uncertaintyDir", "character", NULL, NA, NA,
                    "NULL (default): no uncertainty intervals. Otherwise models_Monitor's uncertainty folder",
                    "(outputs/<run>/uncertainty): after the normal index, computeIndexUncertainty() adds",
                    "species_index_uncertainty.csv and combined_index_uncertainty.csv (the MSI; SBI/Chain/Analytical only if listed in",
                    "extraIndexMethods; interval from the bootstrap replicates) next to the annual report's files and stitches the",
                    "community maps. See computeIndexUncertainty()."),
    defineParameter("uncertaintyOnly", "logical", FALSE, NA, NA,
                    "TRUE: run ONLY computeIndexUncertainty() (skip the baseline index; used by the cluster",
                    "chain after the uncertainty band jobs). Requires uncertaintyDir."),
    defineParameter("uncertaintyProbs", "numeric", c(0.05, 0.95), NA, NA,
                    "Percentiles of the interval (default 5th-95th = 90%); must match models_Monitor's."),
    defineParameter("uncertaintyAreaMeanFile", "character", "area_mean_replicates.csv", NA, NA,
                    "File of replicate area means read by computeIndexUncertainty(): area_mean_replicates.csv (all pixels",
                    "of the window) or area_mean_replicates_germany.csv (German pixels only)."),
    defineParameter("uncertaintyBands", "numeric", 16, NA, NA,
                    "Number of bands the uncertainty community pieces were written in; must match models_Monitor's."),

    defineParameter("climateResolutionM", "numeric", 50000, NA, NA,
                    "Must match models_Monitor's/dataPrep_Monitor's climateResolutionM."),
    defineParameter("habitatResolutionM", "numeric", 200, NA, NA,
                    "Must match models_Monitor's/dataPrep_Monitor's habitatResolutionM."),
    defineParameter("landscapeResolutionM", "numeric", 1000, NA, NA,
                    "Must match models_Monitor's/dataPrep_Monitor's landscapeResolutionM."),

    ## Cluster-run polling -- irrelevant for a normal single-session runMe.R run, where the
    ## very first checkAllInputs check passes immediately (see DECISIONS.md's 2026-09-28
    ## "runIndex_Monitor" entry for why: SpaDES processes same-time(sim) events in
    ## scheduling order, so loadOrder already puts this module's init after every one of
    ## models_Monitor's own events). Only exercised when models_Monitor was run as separate
    ## per-species-per-scale cluster tasks (tools/runClusterTask.R), which finish at
    ## unpredictable wall-clock times relative to each other. --------------------------
    defineParameter("pollIntervalSeconds", "numeric", 300, NA, NA,
                    "Real wall-clock seconds between checkAllInputs rechecks (Sys.sleep()",
                    "-- this pipeline's simulation timeunit is \"year\", already a",
                    "formality per runMe.R's own comment, so a real elapsed-time poll",
                    "can't be expressed as scheduling a future event some years later)."),
    defineParameter("pollTimeoutHours", "numeric", 6, NA, NA,
                    "After this many real wall-clock hours of polling, WARN (never stop)",
                    "which species are still missing a metaModel() output and proceed",
                    "anyway with whatever is available -- avoids polling forever on a",
                    "paid HPC allocation if a cluster task genuinely failed.")
  ),
  inputObjects = bindrows(
    #expectsInput("objectName", "objectClass", "input object description", sourceURL, ...),
  ),
  outputObjects = bindrows(
    createsOutput("annualReport", "list",
                  "computeAnnualReport()'s full return value -- speciesIndex,",
                  "combinedIndexMSI (and combinedIndex{SBI,Analytical,Chain[Restricted]} only if requested with extraIndexMethods; else NULL), srMap, changeMaps."),
    createsOutput("regionalIndex", "list",
                  "computeRegionalIndex()'s full return value -- gridded + smoothed",
                  "regional index rasters per cell size in cellSizesM.")
  )
))

doEvent.runIndex_Monitor = function(sim, eventTime, eventType) {
  switch(
    eventType,
    init = {
      if (identical(P(sim)$species, NA_character_)) {
        stop("runIndex_Monitor's species parameter must be supplied explicitly ",
             "(e.g. sharedSpecies from sharedConfig.R) -- no default.")
      }
      if (identical(P(sim)$allYears, NA_real_) || identical(P(sim)$currentYear, NA_real_)) {
        stop("runIndex_Monitor's allYears/currentYear parameters must be supplied ",
             "explicitly (e.g. predictionYears/max(habitatYears)) -- no default.")
      }
      if (isTRUE(P(sim)$uncertaintyOnly)) {
        if (is.null(P(sim)$uncertaintyDir)) stop("uncertaintyOnly = TRUE needs the uncertaintyDir parameter.")
        sim <- scheduleEvent(sim, time(sim), "runIndex_Monitor", "computeIndexUncertainty")
        return(invisible(sim))
      }
      mod$pollStartTime <- Sys.time()
      sim <- scheduleEvent(sim, time(sim), "runIndex_Monitor", "checkAllInputs")
    },

    checkAllInputs = {
      # ! ----- EDIT BELOW ----- ! #
      resolutionsM <- c(europe = P(sim)$climateResolutionM,
                         habitat = P(sim)$habitatResolutionM,
                         landscape = P(sim)$landscapeResolutionM)
      metaDir <- file.path(outputPath(sim), paste0(metamodelLabel(resolutionsM), if (nzchar(P(sim)$outputTag)) paste0("_", P(sim)$outputTag) else ""))

      # Whichever years the report/index actually needs real metaModel()
      # output for: currentYear + restrictedYears (allYears' broader series
      # tolerates gaps as NA -- see validateIndexYears() -- so isn't a
      # blocking readiness condition the way these are).
      requiredYears <- sort(unique(c(P(sim)$currentYear, P(sim)$restrictedYears)))
      ready <- checkAllSpeciesMetaReady(P(sim)$species, metaDir, requiredYears)

      if (!ready$allReady) {
        elapsedHours <- as.numeric(difftime(Sys.time(), mod$pollStartTime, units = "hours"))
        if (elapsedHours >= P(sim)$pollTimeoutHours) {
          warning("runIndex_Monitor: timed out after ", P(sim)$pollTimeoutHours,
                  "h waiting for metaModel() output -- proceeding with whatever ",
                  "species are ready. Still missing: ",
                  paste(ready$missing, collapse = ", "), call. = FALSE)
        } else {
          message("runIndex_Monitor: ", length(P(sim)$species) - length(ready$missing), "/",
                  length(P(sim)$species), " species ready -- rechecking in ",
                  P(sim)$pollIntervalSeconds, "s. Still missing: ",
                  paste(ready$missing, collapse = ", "))
          Sys.sleep(P(sim)$pollIntervalSeconds)
          sim <- scheduleEvent(sim, time(sim), "runIndex_Monitor", "checkAllInputs")
          return(invisible(sim))
        }
      }

      sim <- scheduleEvent(sim, time(sim), "runIndex_Monitor", "computeIndices")
      # ! ----- STOP EDITING ----- ! #
    },

    computeIndices = {
      # ! ----- EDIT BELOW ----- ! #
      resolutionsM <- c(europe = P(sim)$climateResolutionM,
                         habitat = P(sim)$habitatResolutionM,
                         landscape = P(sim)$landscapeResolutionM)
      metaDir <- file.path(outputPath(sim), paste0(metamodelLabel(resolutionsM), if (nzchar(P(sim)$outputTag)) paste0("_", P(sim)$outputTag) else ""))
      if (!dir.exists(metaDir)) {
        stop("runIndex_Monitor: no metaModel() output found at ", metaDir,
             " -- has models_Monitor's metaModel event run in this session?")
      }

      indexSpecies <- if (is.null(P(sim)$indexSpecies)) P(sim)$species else P(sim)$indexSpecies

      effectiveMetaDir <- metaDir
      if (!is.null(P(sim)$metaCandidatesRoot)) {
        selection <- selectBestMetaPerSpecies(indexSpecies, P(sim)$metaCandidatesRoot,
                                               P(sim)$metaSelectionMetric)
        effectiveMetaDir <- file.path(outputPath(sim), "metamodel_resolved")
        dir.create(effectiveMetaDir, recursive = TRUE, showWarnings = FALSE)
        auditPath <- file.path(effectiveMetaDir, "meta_model_selection_audit.csv")
        write.csv(selection$audit, auditPath, row.names = FALSE)
        buildResolvedMetaDir(selection$winners, effectiveMetaDir)
        message("runIndex_Monitor: auto-selected best metaModel() per species by ",
                P(sim)$metaSelectionMetric, " -- audit: ", auditPath)
      }

      validateIndexYears(species = indexSpecies, allYears = P(sim)$allYears,
                          baselineYear = P(sim)$baselineYear, currentYear = P(sim)$currentYear,
                          restrictedYears = P(sim)$restrictedYears, metaDir = effectiveMetaDir)

      reportDir <- file.path(outputPath(sim), paste0("annual_report", if (nzchar(P(sim)$outputTag)) paste0("_", P(sim)$outputTag) else "", P(sim)$groupSuffix))       # groupSuffix: "" = group "all" (as always)
      regionalDir <- file.path(outputPath(sim), paste0("regional_index", if (nzchar(P(sim)$outputTag)) paste0("_", P(sim)$outputTag) else "", P(sim)$groupSuffix))

      # Same GADM level-0 fetch/cache pattern as bootstrapMetaModelTrend()'s
      # (models_Monitor) -- avoids cells straddling the border silently
      # averaging in non-German source data.
      germanyBoundary <- NULL    # historical name: it is the study area (reporting area) now
      if (requireNamespace("geodata", quietly = TRUE)) {
        gadmCacheDir <- file.path(inputPath(sim), "predictors", "raw", "gadm")
        spec <- P(sim)$studyAreaSpec; if (is.null(spec)) spec <- list(label = "Germany", countries = "DEU", regions = NULL, shapefile = NULL)
        germanyBoundary <- buildStudyArea(spec, gadmCacheDir, "EPSG:3035")
      } else {
        warning("'geodata' package not installed -- computeRegionalIndex() will run ",
                "without a country boundary (cells near the border may average in ",
                "non-German source data).", call. = FALSE)
      }

      message("=== Annual report (", P(sim)$currentYear, ") ===")
      sim$annualReport <- computeAnnualReport(
        species = indexSpecies,
        baselineYear = P(sim)$baselineYear,
        currentYear = P(sim)$currentYear,
        allYears = P(sim)$allYears,
        metaDir = effectiveMetaDir,
        outputDir = reportDir,
        restrictedYears = P(sim)$restrictedYears,
        changeThresh = P(sim)$changeThresh,
        nBoot = P(sim)$nBoot,
        nSim = P(sim)$nSim,
        useBootstrapSE = P(sim)$useBootstrapSE,
        extraIndexMethods = P(sim)$extraIndexMethods)

      message("\n=== Regional index maps ===")
      sim$regionalIndex <- computeRegionalIndex(
        species = indexSpecies,
        years = P(sim)$allYears,
        baselineYear = P(sim)$baselineYear,
        metaDir = effectiveMetaDir,
        outputDir = regionalDir,
        cellSizesM = P(sim)$cellSizesM,
        countryBoundary = germanyBoundary)

      message("\nDone. Report -> ", reportDir, " | Regional maps -> ", regionalDir)
      if (!is.null(P(sim)$uncertaintyDir)) {
        sim <- scheduleEvent(sim, time(sim), "runIndex_Monitor", "computeIndexUncertainty")
      }
      # ! ----- STOP EDITING ----- ! #
    },

    computeIndexUncertainty = {
      indexSpecies <- if (is.null(P(sim)$indexSpecies)) P(sim)$species else P(sim)$indexSpecies
      message("=== Index uncertainty (bootstrap replicates) ===")
      computeIndexUncertainty(
        species = indexSpecies,
        uncertaintyDir = P(sim)$uncertaintyDir,
        reportDir = file.path(outputPath(sim), paste0("annual_report", if (nzchar(P(sim)$outputTag)) paste0("_", P(sim)$outputTag) else "", P(sim)$groupSuffix)),
        baselineYear = P(sim)$baselineYear,
        currentYear = P(sim)$currentYear,
        probs = P(sim)$uncertaintyProbs,
        nBands = P(sim)$uncertaintyBands,
        areaMeanFile = P(sim)$uncertaintyAreaMeanFile, groupSuffix = P(sim)$groupSuffix,
        extraIndexMethods = P(sim)$extraIndexMethods)
    },

    warning(noEventWarning(sim))
  )
  return(invisible(sim))
}

.inputObjects <- function(sim) {
  dPath <- asPath(getOption("reproducible.destinationPath", dataPath(sim)), 1)
  message(currentModule(sim), ": using dataPath '", dPath, "'.")

  # ! ----- EDIT BELOW ----- ! #

  # ! ----- STOP EDITING ----- ! #
  return(invisible(sim))
}
