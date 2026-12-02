Known issues: <https://github.com/PredictiveEcology/Biomass_speciesParameters/issues>

# Biomass_speciesParameters (development version)
* Growth curves are fitted within bounds (the models' own ranges for `k` and `p`; 0.1-2 x the largest biomass for `A`), and a fit whose optimum lies on a bound is rejected as not identifiable, so the species keeps averaged traits. Unbounded, such curves (e.g. a species whose youngest plots are already at the biomass plateau) either failed to converge or converged by luck of the random start values, so whether a species got fitted traits changed from run to run: over 18 study areas and 10 seeds, 7 species x area combinations were fitted in only some seeds, and some fits converged to parameters outside the module's ranges.
* `buildModels()` draws its random numbers (synthetic young stands, their spread, the fits' start values) from its own `seed` (default `1L`) and restores the caller's RNG state, so whether a species' curve can be fit no longer depends on random numbers used earlier in the simulation.

* A fitted species keeps the `longevity` it was given. `modifySpeciesTable()` fits a species' traits from the factorial curves at the grid longevities either side of its own, and then wrote the AIC-weighted mean of those grid longevities over the species' own, so the species ended up between its two grid neighbours, or at the grid's largest longevity if it lived longer than that. On *Biomass_speciesFactorial*'s "small" grid (125 to 525 in steps of 100), a 700-year species got 525, and a 250-year one a value between 225 and 325. Species without a fitted growth curve, and the other fitted traits, are unaffected. A warning names each fitted species whose longevity is outside the factorial's range of longevities: its traits, `inflationFactor` included, are those fitted at the grid's largest or smallest longevity only.
* `minimumPlots` now counts the plot-years (plot x measurement year) a growth curve is fitted to. It counted rows of species x plot-year: under "focal", a plot-year where another species was also co-dominant (> 20% of plot biomass) counted twice, once for the focal species and once for the pooled "Other", whose rows are not fitted; under "pairwise", every plot-year counted once per species of the pair. In one study area, black spruce had 42 by the old count but 25 plot-years on 17 plots. The default (50) is unchanged, so it is now stricter: the old count was up to twice the new one. "single" is unaffected.
* A study area in which no species gets a growth curve (every species below `minimumPlots`, or every fit failed) no longer stops the run. `modifySpeciesTable()` stopped with "non-existing column(s): cols[1]='species'", joining an empty trait table in `limitToSpeciesLongevity()`. The module now warns, naming each species and why, and continues as with `PSPdataTypes = "none"`: the species traits given as input are used unchanged.
* Species codes are matched whole when choosing the PSP plots of each fit. Matched as substrings, a code that is part of another (e.g. `Pice_eng` in `Pice_eng_gla`) drew the other species' plots, as "Other" under "focal", and a pair whose name is part of another pair's drew that pair's plots under "pairwise".
* `minDBH` had no effect, and now filters the PSP trees. `prepPSPaNPP()` filtered them after joining the plot table, whose `minDBH` column (each plot's own recorded minimum DBH, from PSPclean) masked the parameter, so each tree was compared with its plot's minimum only. A tree is now kept if its DBH reaches the larger of `minDBH` and its plot's recorded minimum, so the default, `minDBH = 0`, keeps the same trees as before. On one study area's PSP data, `minDBH = 9` now drops 21% of the BC tree measurements and 11% of the SK ones, 2% of their plot biomass (65% in BC stands up to 20 years old); the Alberta and NFI plots, whose recorded minimum DBH is 9.1 and 9 cm, are unchanged. Growth curves change only where `minDBH` is above some plots' recorded minimum.
* The README shows the module's events, the objects each reads and writes, and a figure per event, generated from the code (needs SpaDES.core 3.2.1.9068 or later; older versions leave them out).
* The message for species with too few PSP plots to fit said they keep their original parameters. They do not: `growthcurve`, `mortalityshape`, `mANPPproportion` and `inflationFactor` become the average of the fitted species with the same `hardsoft` value. The message now says so. No results change.
* Corrected the `species` input description (the module uses `species`, `longevity` and `hardsoft`, and replaces `growthcurve` and `mortalityshape` of the fitted species), and the name of the factorial module in the `cohortDataFactorial_path` and `speciesTableFactorial_path` descriptions (`Biomass_speciesFactorial`).
* `speciesFittingApproach = "all"` is removed. It was meant to pool all species into one fit and give every species the same traits, but it has stopped with an error (`object 'gcSpecies1' not found`) since December 2021, and the current fitting has no pooled fit to give it. It now stops at once with a message saying so; use `"focal"` (default), `"pairwise"` or `"single"`. An unknown value also stops with a clear message.

* Growth curves are fitted within bounds (the models' own ranges for `k` and `p`; 0.1-2 x the largest biomass for `A`), and a fit whose optimum lies on a bound is rejected as not identifiable, so the species keeps averaged traits. Unbounded, such curves (e.g. a species whose youngest plots are already at the biomass plateau) either failed to converge or converged by luck of the random start values, so whether a species got fitted traits changed from run to run: over 18 study areas and 10 seeds, 7 species x area combinations were fitted in only some seeds, and some fits converged to parameters outside the module's ranges.
* `buildModels()` draws its random numbers (synthetic young stands, their spread, the fits' start values) from its own `seed` (default `1L`) and restores the caller's RNG state, so whether a species' curve can be fit no longer depends on random numbers used earlier in the simulation.
# Biomass_speciesParameters 3.1.0

This release brings a new storage system for the module's large intermediate data, which is faster and uses much less memory during a run. A new "LANDIS mode" exports the fitted growth curves for each species in the form LANDIS-II Biomass Succession uses. An optional new setting gives all species one shared growth curve shape, so that no species wins only because of small differences in its fitted curve.

The module now uses the current format of the permanent sample plot data. In British Columbia, plots recorded as white spruce in the hybrid spruce zone are counted correctly when a project merges hybrid spruce with Engelmann spruce. A species that cannot establish anywhere in the study area no longer stops the run. Fitted species parameters will differ from earlier versions.

* `balanceGrowth = TRUE` no longer stops when a fitted species has no `speciesEcoregion` rows (e.g. it is below the ecoregion support threshold everywhere in the study area, as Betu_pap in several BC TSAs). Such a species cannot establish, so it is left out of the balance, keeps its fitted traits, and a message names it. (`3.0.2.9003`)
* Fixed two bugs in the 3.0.2.9001 additions, found in the first FIIS run with them. `relabelHybridSprucePSP` matched plots by the factor codes of `OrigPlotID1` (PSPclean returns a factor) instead of by name, so almost no BC plot got its BEC zone and none was relabelled. `medianMaxB` failed with `balanceGrowth = TRUE` when `maxB` is integer, because `median()` returns an integer for an odd number of rows and a double for an even number. (`3.0.2.9002`)
* BC interior (hybrid-zone) spruce PSPs are recorded as "Picea glauca", so they matched nothing, and were dropped, when the study area's `sppEquiv` has the hybrid spruce merged into Engelmann (`LandR.mergeHybridSpruce = "engelmann"`). New parameter `mergeHybridSprucePSP` (default: follow that option; NA or "white" for no relabel) relabels those BC records as "Picea engelmannii x glauca", so they count as `Pice_eng`. BC plots in the BEC zones of the new parameter `excludeBECzonesHybridSpruce` (default `BWBS`, `SWB`: boreal white spruce) are not relabelled. The BEC zones come from the new optional input `BECzonesBC`, else from the BC Data Catalogue (`bcdata`, added to `reqdPkgs`); if neither is available there is a warning and no relabel. (`3.0.2.9001`)
* Missing packages in `reqdPkgs`: added `dplyr`. (`3.0.2.9001`)
* New opt-in `balanceGrowth` (default `FALSE`, so nothing changes unless set), with `sharedGrowthcurve` and `targetK`: all fitted species get one `growthcurve`, and `mANPPproportion` is set so K = `mANPPproportion` * maxB^(1 - `growthcurve`) is equal across species, since under LandR competition any difference in K is winner-take-all while the per-species fitted `growthcurve` values are statistically indistinguishable. Both traits are then rounded to 3 decimals. The fit of the new values to the PSP data is returned in the new output `speciesBalanceCheck`, with a warning for species more than 2 log-likelihood units worse than their own best. (`3.0.2.9001`)

# Biomass_speciesParameters 3.0.2

* `cohortDataFactorial` and `speciesTableFactorial` are now local variables of `Init` instead of `mod$` objects. They were only ever used inside `Init`, but as `mod$` objects the ~9 GB stayed in the simList's `.modObjs` (and in every `Copy(sim)`) for the rest of the simulation.

# Biomass_speciesParameters 3.0.1

* new "LANDIS mode": added a `landis` parameter (default `FALSE`) that exposes the fitted, scaled non-linear biomass-over-age growth curves per species as a new output `speciesGrowthCurvesLandis` for use as inputs to LANDIS-II Biomass Succession; also added a `speciesGrowthCurvesPSP` output holding the PSP points behind the fitted curves.
* migrated to the new PSPclean data format and approach; trim extraneous columns and bump the PSPclean dependency accordingly.
* robustness and cleanup: added error checks, fixed a `Cache()` call, partial-match fixes, and `#nolint` tags; merged contributor PRs #53 and #54.

# Biomass_speciesParameters 3.0.0 (2025-11-17)

* major backend and tooling modernization: replaced the disk.frame intermediate-data backend with an arrow-based backend, swapped crayon for cli messaging, and moved from magrittr to the native `|>` pipe (reqdPkgs: added `arrow`, `cli`, `fs`; removed `disk.frame`, `crayon`, `magrittr`).
* reworked intermediate data storage: disk.frame objects written to `outputPath` (fix #49) with a `.df` extension, ahead of the arrow migration.
* changed the default `sppEquivCol` to "LandR".
* fixes: guard against an empty PSP study-area polygon, a deltaDiff-by-quantile height fix, a forest-plot subset fix, and a join issue arising from the source column.
* extensive vignette/Rmd rewrite plus CI updates to the render-module-rmd workflow.

# Biomass_speciesParameters 2.0.2 (2024-06-06)

* cache the `modifiedSpeciesTables` step (PR #47).
* consolidate all module functions into `init` (PR #46).

# Biomass_speciesParameters 2.0.1 (2024-05-31)

* "deGAMM": replaced the GAMM-based fitting with growth curves (gamms to gcs), removed `speciesGAMMs` from the simList, and renamed the related objects and functions (large `aNPPfunctions.R` rewrite).
* added New Brunswick (NB) PSP data support and removed ~200 lines of inlined PSP input.
* performance and RAM management: sample `standAge` from the factorial instead of `unique()` over ~280 million rows, skip sampling when the age vector is below the 1e5 sample size, and add `gc()` calls.
* fixes for age-1 stands, improved bad/no-data model detection, plotting fixes, metadata and checksum cleanup, and added Biomass_speciesFactorial to `loadOrder`.

# Biomass_speciesParameters 2.0.0 (2023-10-03)

* non-linear growth models (PR #21) with a switch to `focal` as the default fitting approach, and separation of the maxB correction from trait estimation.
* switched PSP data handling to disk.frame and adopted PSPclean@development.
* use the new `speciesTableFactorial` / Biomass_speciesFactorial factorial object, and derive `speciesTable` via LandR when not supplied.
* removed the spatExtent dependency ("no more spatExtent"); default `sppEquivCol` "Boreal".
* added a GitHub Actions workflow to build the Rmd; fixes for integer coercion, trait averaging for non-estimated species, and Gompertz/`gamm` predict depth.
