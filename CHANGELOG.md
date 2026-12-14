# Changelog

All notable changes are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow
[Semantic Versioning](https://semver.org/) with breaking contract changes
called out. Every contract is versioned on its own (`crn-craft.<kind>/<n>`).

## [Unreleased]

### Changed

- The optional jobs integration pins fcmaes-rust 0948cd0 (the head of its
  #97, after release 0.6.0, the commit that moves its own optimization-jobs
  pin there; the fcmaes crates are 0.6.0) and optimization-jobs f671922 (the
  head of its #53, after release 0.6.0, whose guide names the releases of
  11 and 14 December 2026; the job crates are 0.6.0), so both name one job
  API. The lockfile changes in their git packages and gains `base64`, `hmac`
  and `subtle`, which the 0.6.0 runner uses for signed uploads. Through a
  runner built at f671922 the acceptance campaign passes, and its report
  (`jobs-pin-f671922.json`) equals the ded566f report except for its
  protocol pins.
- The optional extras and CI use the optimizer releases of 27 November
  2026: `fit` installs `fcmaes-rust` 0.5.0 and `sqp-craft` 0.21.0 (were
  0.4.0 and 0.17.0), `publications` installs `fcmaes` 2.3.0 (was 2.2.0), and
  the install lines of the kk26 example and tutorial O2 name `fcmaes` 2.3.0.
  `tutorials/optimization/results/publications-smoke.json` records the
  versions of the run that produced it and is not regenerated.
- The optional jobs integration pins fcmaes-rust 2960f43 (main after
  release 0.5.0, the merge that moves its own optimization-jobs pin there;
  the fcmaes crates are 0.5.0) and optimization-jobs ded566f (main after its
  #50, whose guide names the releases of 27 November 2026; the job crates
  are still 0.5.0), so both name one job API. The lockfile changes only in
  their git packages. Through a runner built at ded566f the acceptance
  campaign passes, and its report (`jobs-pin-ded566f.json`) equals the
  2bfa8e4 report except for its protocol pins.
- The kk26 and O2c notes on the saved fits, tutorial O3's requirements and
  the optimization tutorials' README name fcmaes 2.3.0. Replaying the DE
  calls of kk26 and O3 under fcmaes 2.2.0 and 2.3.0 (60 seeded runs, a
  digest of every evaluated point) gives identical runs, so the saved fits
  stand.

## [0.10.1] - 2026-11-23

A correction release for long runs. No contract changes.

### Fixed

- A replicate of the hybrid method no longer fails with `CRN-R030`, "clock
  failed to advance", when one waiting time is below the resolution of the
  clock. At a late time this happened about once in 10⁹ events for a
  total rate of 10⁴ at t = 1000, so a long ensemble lost a replicate. Under
  `crn-craft.run/1.0` the event happens at the same representable time, as
  Static Direct has done since 0.7.0, and 1,000,000 such steps in a row
  still fail. The next-reaction method, the exact steps of tau-leaping,
  `thinning` and `mtdna_direct` had the same defect and follow the same
  rule. Runs that completed before are unchanged, and `rules-run` requests
  keep the strict clock.
- The hybrid method no longer fails with `CRN-R030`, "integration step
  underflows", when the horizon lies within four rounding units of an
  event (`crn-craft.run/1.0`).

## [0.10.0] - 2026-11-22

Optimization with fcmaes around the engine. Six lessons reconstruct
published optimization studies and report what reproduces and what does
not. A prepared projection gives parameter derivatives of its law and
Fisher information, and can be restricted to a retained set of states. The
optional diffsol workspace solves concentration models in batches. No
contract of an earlier release changes.

### Added

- `import crn_craft as crn` loads the modules `crn.sensitivities` and
  `crn.likelihood` (`crn.sensitivities.forward_sensitivities`,
  `crn.likelihood.histogram_score`), and their names are listed in the
  [Python API reference](docs/reference/python-api.md#likelihoods-and-sensitivities).
- The extra `publications` installs what optimization lessons C5 to C10
  import: fcmaes 2.2.0, SciPy, matplotlib, PyYAML and libSBML.
- Optimization lessons C5 to C10 (`tutorials/optimization`) reconstruct six
  published studies with fcmaes: distribution fitting, joint-count model
  selection, a virtual reactor Pareto search, Fisher experiment design, a
  PEtab calibration and a 36-parameter multi-condition fit. Each lesson
  states its check against the publication's own archive or tables, keeps
  the tables of its study run under `tutorials/optimization/results` and
  draws its figures from them (`tutorials/optimization/figures.py`).
  Searches write proposal traces, and `--resume-from` replays them and
  refuses a trace from another seed, optimizer, population, bounds or
  objective.
- Prepared projection accepts an optional retained set of count states.
  The sensitivity interface (`crn_craft.sensitivities`) propagates
  probability derivatives for piecewise-constant parameter bindings, with
  one sparse diagonal factorization shared across the forward directions,
  and starts from the prepared initial law.
- `crn_craft::concentration::Concentration` evaluates concentration
  right-hand sides with time-dependent formulas and readouts. The optional
  diffsol workspace has a concentration-only batch interface on it
  (`crn-craft.concentration-model/0.1`, `-request/0.1`, `-result/0.1`);
  a refused model or a failed case is reported with a diagnostic code.
- CI builds and tests the diffsol workspace, and runs the tutorial unit
  tests, the smoke presets of eight lessons and the figure redraw.

### Documentation (tutorials)

- The README states three application scenarios for AI agents: reviewing
  publications, running and evaluating research experiments, and designing
  and executing optimizations over simulation parameters.
- The tutorials are two groups with their own folders and numbers:
  simulation tutorials S1 to S7 in `docs/tutorials/simulation` (chapters
  12, 16, 17, 19, 20, 21 and 22 until 0.9.0) and optimization tutorials O1
  to O3 in `docs/tutorials/optimization` (chapters 13, 18 and 23), with
  the page of the ten lessons C1 to C10 (chapter 24). The user guide is
  chapters 1 to 13: model files are chapter 12 and R is chapter 13
  (14 and 15 until 0.9.0). `docs/tutorials.md` lists every tutorial with
  source and outcome. The old paths are stubs, the old addresses of the
  site redirect, and
  [the migration page](docs/guide/migrating.md#tutorials-renumbered-in-0100)
  has the table. Entries below this release use the old numbers.

### Documentation (guide and examples)

- Chapter 19: the Figure 1C plot names its lines (this guide's runs, the
  closed form in the deterministic panel) and its points (the authors'
  archived curves with the upper bound of their standard error) in a
  legend, and the page explains them. The example README separates running
  from drawing: `study.py --figures` and `mutations.py figure` draw the
  saved tables unless `--output` or `--results` names the folder of a run,
  and both scripts print that command after a run.

## [0.9.0] - 2026-11-22

Scheduled experiments and probability laws. Runs follow a protocol of
timed edits, count changes, partitions and fixed delays under the new
contracts `crn-craft.run/1.1` and `crn-craft.result/1.1`; `run/1.0`
requests and their results are unchanged. A prepared finite state
projection solves time-dependent and stationary laws for many parameter
vectors on one enumerated state graph, entirely in Rust. Spatial
compartments, likelihood readouts and a reader for a subset of SBML and
SED-ML experiment files are added. All XML is read through one guard,
which closes a hole of 0.8.1: `import_sbml` expanded the entities of a
UTF-16 document without a byte order mark.

### Added

- `crn-craft.run/1.1` and `crn-craft.result/1.1`: native linear Static
  Direct and Next Reaction runs follow a protocol of timed parameter edits,
  count changes and binomial partitions, and fixed-delay completions whose
  busy owners cancel them on loss. Reports at a boundary see the committed
  counts. Runs carry the sampler identities `rules-protocol-direct/1`,
  its Ziggurat variant and `rules-protocol-next-reaction/1`. Other methods
  are refused with `CRN-R020`, and `run/1.0` requests are unchanged. Python:
  `crn.Protocol`, the `protocol=` argument of `crn.ensemble`.
- The Python projection API (`prepare_fsp`, `stationary_fsp`) reuses the
  state graph for time-varying distributions, scheduled probability
  updates and stationary laws. The native engine (`crn_craft::projection`)
  lowers the model, enumerates the states, assembles the generator,
  applies interventions with exact binomial partitions and propagates the
  law by uniformization, by a variable-order implicit integrator
  (`solver="bdf"`, the default: NDF of orders 1 to 5 after Shampine and
  Reichelt, `rtol = tolerance`, `atol = 1e-4 * tolerance`) and by an
  adaptive exponential midpoint rule. `stationary_fsp` finds the closed
  communicating classes and solves the anchored balance equations
  natively. Sparse LU factorizations (faer) are refused with `CRN-E070`
  above `max_factor_bytes` (a keyword of `solve` and `stationary_fsp`,
  default 2 GiB). For BDF, `max_work` counts generator-vector products,
  solves and numeric factorizations. SciPy (the `likelihood` extra) is
  needed only by the binomial-detection and fluorescence readouts of
  `crn_craft.likelihood`. `Model.fsp` is unchanged. Forced segments
  report no integration error estimate. Native refusals cross the binding
  as `CRN-E070` (budgets, work, integrator, memory) and `CRN-E071`
  (inputs the projection cannot represent).
- `crn_craft.likelihood`: count, summed, joint and censored observations,
  binomial detection, binned fluorescence, grouped histogram scores with
  the effect of missing probability bounded separately, and a mean score.
- `SpatialModel` lowers fixed-volume compartments with local reaction
  templates, directed transport, reflecting ends and fixed-count reservoirs
  to count reactions. `spatial_turnover` is an exact sampler of the
  two-genotype chain of guide chapter 19 only; it matches the generic
  engine within a predeclared bound and runs the 500-region fiber about
  five times faster than the fastest generic method.
- `crn.read_experiment` and the `crn-craft-experiment` command run a
  documented SBML L3 and SED-ML L1V3/L1V4 subset from local files or
  COMBINE archives, with bounded, UTF-8-only input and model sources
  confined to the archive or folder. CI replays a pinned published
  oscillator archive and an official stochastic test case.

### Changed

- **New dependency (Python extension only):** the extension module is
  built with the Rust crate faer 0.24 (MIT) and its dependencies for the
  sparse LU of the projection; it is compiled without default features
  (no rayon thread pool) and needs no system BLAS or LAPACK. The engine
  crates (`crn-craft`, `crn-craft-cli`, `crn-craft-rules`) do not depend
  on it. The wheel grows by about 0.6 MB. The dependency gate audits the
  extension's crates and their licenses
  (`validation/dependency-policy-python.json`).

### Fixed

- `import_sbml` refuses UTF-16 and UTF-32 documents (`CRN-E090`). Such a
  document without a byte order mark hid its DTD from the check, and its
  entities were expanded.
- One XML guard reads every document: `import_sbml`, the SBML and SED-ML of
  `read_experiment` and the archive manifest share one set of checks, and
  `validation/check_importers.py` fails if another module parses XML.
  Messages that existed are unchanged. Newly refused (`CRN-E090`): elements
  nested deeper than 256 levels, in every document; in `import_sbml`, a
  declared encoding other than UTF-8 over UTF-8 bytes (the parser
  reinterpreted them) and a `str` or `None` argument (it raised
  `TypeError`); in `read_experiment`, an element other than `model`,
  `notes` or `annotation` below the `sbml` root (it was ignored). A
  `memoryview` is read instead of raising `AttributeError`.

### Documentation (guide and examples)

- Guide chapter 19: eight exact 500-region fibers of Figure 2E, simulated with `spatial_turnover`, are saved (`results/exact-wave-fibers.csv`). With the chapter's estimator they give 0.160 µm/day (99% interval 0.064–0.199): inconclusive against the archived 0.190 µm/day and against the approximate cohorts. The exact 800-fiber run is outstanding, at an estimated 55 to 65 CPU-hours with `study.py --source-chain --wave-sampler local`.
- Guide chapter 21: the scheduled-protocol form of the tracked lineage (`protocol_lineages`) is checked against the mean and variance recurrences across divisions. The chapter's results still come from the segmented implementation.
- Guide chapter 23: `examples/yeast_rna_fit/native_fit.py` replays both salt doses for total and joint counts at the archived vectors with the prepared projection (2.04125 and 2.65027 nats per cell). Its short total-RNA searches return their archived starting vector and are a test of the plumbing, not fits; the 15-coefficient joint refit is not completed.
- `examples/delayed_feedback/study.py` compares the spectral peak of a delayed negative-feedback model between the native scheduler and an independent one; with 12 paths per sampler it detects only large period changes.
- Guide chapter 19, extension (pages 19b and 19c): the 40- and 80-year runs of the de novo study for the denser mutant, run on a second machine with `mutations.py run --size full --years 40|80 --case main`, are added to the saved tables (both cohorts of each, failed ones kept); two of their fibers replay bit for bit on another host. At 80 years the refit cohort is compatible with the 10% band (111 of 1,024 regions) and an affected region holds 108 mutant types (95% bootstrap over fibers 95–119) of 44 copies each, at a deletion probability 84 to 3,300 times the paper's estimate for human fibers. At 40 years the calibration failed by the predeclared rule (0 and 32 of 1,024 regions affected; the 32 are one fiber), so no statement is made. At these ages whole fibers are affected or not, so the region-based protocol has about 32 effective units; pages 19c and 19b state this limit. The figure plots types per affected region against age, and `validation/check_mtdna_spread.py` checks the eleven cohorts and the generated tables.
- Guide chapter 19, extension (page 19b): a second calibration design for the de novo study, declared before any of its runs, for lifespans at which whole fibers are affected or not. `mutations.py run --design fibers` makes the fiber the sampling unit: 16, 32 and 128 fibers per fit value, stage-2 value and validation cohort; an interval of `m` from a bootstrap over fibers; a cohort is compatible if the fiber-bootstrap interval of its prevalence contains 10% and at least 10 fibers hold an affected region; one refit; own seeds and tables (`de-novo-fibers-*.csv`); a calibration that ends with a failed fit still simulates a 128-fiber fallback cohort at the last stage-2 point closest to 10%, labeled "calibration failed, fallback cohort" (on synthetic whole fibers its true prevalence has a median of 8.9%, range 4.4–21.8%). The default `--design regions` and the saved tables of the first design are unchanged. `length` gains `--years`, `--workers`, checkpoints and a summary row, for a predeclared 128-region control at 80 years. On synthetic fibers that are affected whole (`mutations.py coverage`, `results/review-fiber-fit-coverage.csv`), the fiber-bootstrap interval of `m` covers the true value in 81% of 400 calibrations against 23.5% for the regression that treats regions as independent; that is below the predeclared 90%, mostly because 11% of the fits fail; end to end, 84% of the calibrations reach a compatible cohort with a median error of 1.5% in `m`. A tested change of the failed-fit rule reached 0.8975 and was not adopted under its 0.90 rule. The 40- and 80-year runs of this design (about 13 to 24 and 27 to 47 CPU-hours) and the control (about 12) are outstanding. `validation/check_mtdna_spread.py` checks the bootstrap laws on hand-checkable fibers, a small fiber-design run and the table on page 19b.

## [0.8.1] - 2026-11-21

A documentation and packaging release. The engine, the crates, the Python
API and every contract are those of 0.8.0. The guide gains seven case studies
that reconstruct published stochastic models (chapters 17 to 23), each with a
runnable example, saved results and an offline check; chapter 17 uses the
conventions confirmed by an author of its papers. The `fit` extra installs
fcmaes-rust 0.4.0.

### Changed

- The optional jobs integration (`integrations/jobs`) pins optimization-jobs `2bfa8e4` (the merge of release 0.5.0; the tag `v0.5.0` is on `df7c55d`, whose shared files are the same; the job crates are 0.5.0) and fcmaes-rust `eba5f46` (main after release 0.4.0, the merge that moves its own optimization-jobs pin there; the fcmaes crates are 0.4.0), so both name one job API. The lockfile changes only in their git packages. `validation/check_jobs.py` records the new revisions. Through `optimization-run` 0.5.0 it passes all 15 rows, 17 jobs and 18 manifests ([jobs-pin-2bfa8e4.json](validation/campaign/jobs-pin-2bfa8e4.json)); the report equals the 41d5f00 report except for the three recorded pins.
- The `fit` extra installs fcmaes-rust 0.4.0 (was 0.2.1); SciPy and SQP-craft keep their pins. fcmaes-rust 0.3.0 and 0.4.0 keep BiteOpt's seeded results. The parameter-optimization benchmark (`validation/parameter-optimization`) keeps 0.2.1, the version of its recorded 0.6.0 measurement, and `tutorials/optimization/results/verified.json` stays the record of its 0.2.1 runs.
- CI runs the fitting scripts of guide chapter 13 with fcmaes 2.2.0 (was 2.1.0); their BiteOpt (`bitecpp`) and Python DE runs are not affected by its changes.

### Documentation (guide and examples)

- Guide chapter 17 (four pages): comparing neutral drift, a size-based replication advantage and transcription-linked replication at a matched 10% COX-negative prevalence, reconstructing Kowald & Kirkwood (2014), *PNAS* 111:2972–2977, Figures 2 and 3, and Kowald, Dawson & Kirkwood (2014), *J. Theor. Biol.* 340:111–118, Figures 2 to 7. The single-cell models run on CRN-craft (`tree`, `static_direct`, `hybrid`, `thinning`); the tissue study runs on a C++17 reference sampler local to `examples/kk14` (no engine change). The saved full tier (12 fits, 20,000 validation cells each) gives 1.26 mutant lineages per affected three-year cell (years of 360 days) for the transcription mechanism against 34.7 for drift and 29.3 for the size advantage; the earlier draft tier is kept with its four rows outside the target band. All reconstruction choices are listed on one page. `validation/check_kk14.py` (in CI, normally and under `-O`) checks the deterministic targets, exact count laws, thread replay, native lineage marking and the generated table.
- Guide chapter 18 (four pages): inferring the mutation probability, selection advantage and advantageous fraction of mtDNA deletion mutants from cell snapshots, and their takeover times, reconstructing Kowald & Kirkwood (2026), *npj Aging* 12, Equation 7, Figures 5 and 6 and Tables 2 and 3. The six-reaction Moran step runs on CRN-craft (`static_direct`, FSP); the 1,000-copy forward law, the cohorts and the hourly ATP model run on a C++17 library local to `examples/kk26` (no engine change). In 40 cohorts of 10,000 cells per regime every true value lies in its 95% interval; the baseline intervals are narrower than the published ones and the published means are shifted, for reasons not known. The fits search a box around the truth on a spline of precomputed curves; four refits in much wider boxes without the spline, a ten-fold optimizer budget and whole-box spline checks (`examples/kk26/review.py`) did not change the fits. All reconstruction choices are listed on one page. `validation/check_kk26.py` (in CI, normally and under `-O`) checks exact laws in a seven-copy cell, thread replay, the takeover chain, the saved evidence and the generated table.
- Guide chapters 19 to 23: five case studies that reconstruct published stochastic models from the papers and the authors' archived data, each with a three-size study driver (`study.py --size quick|draft|full`), saved result tables, predeclared review runs (`review.py`, `results/review-*.csv`), a page of reconstruction choices and limits, and an offline check in CI (normally and under `-O`) that guards the exact small laws, the reference readers, the saved results and the tables on the pages. The reference tables derived from the authors' data keep the terms of their sources (`THIRD_PARTY_NOTICES.md`).
  - Chapter 19 (two pages, `examples/mtdna_spread`): spatial spread of mtDNA deletions, Insalata et al. (2022), *PNAS*, Figures 1C and 2E. Fresh 2,000-path ensembles reproduce the three archived neutral day-700 means of the two-region model within simultaneous 99% intervals. The wave speed of fresh 500-region cohorts from an approximate stepping scheme is 0.13 to 0.16 µm/day against 0.190 µm/day from the authors' two archived profiles; every interval excludes the archived value, an unresolved discrepancy. The exact 800-fiber run is outstanding.
  - Chapter 19, extension (pages 19b and 19c, `examples/mtdna_spread/mutations.py`): the paper's model has no de novo mutations, which page 19 now states; at the suggestion of an author of the papers behind chapters 16 and 17, de novo deletions are added to the survival-of-the-densest chain (Figure 2 parameters, 32 regions, 3 years of 360 days), with an exact lineage sampler checked against the same reactions in CRN-craft. Fitted so that about 10% of regions hold at least 60% mutants, an affected region holds about 1,460 mutant types (equal density: about 820; isolated regions: about 270), against 35 for drift and 1.26 for transcription-linked replication in chapter 17; at 10 years about 820 (chapter 17's drift: 9.5). An extension of the guide, not a result of the paper.
  - `examples/mtdna_spread/mutations.py run --workers N` simulates the fibers of the de novo study in `N` processes; every fiber has its own seed and checkpoint, so the result tables do not depend on `N`, apart from the measured seconds.
  - Chapter 20 (two pages, `examples/mtdna_network`): mitochondrial network state and genetic drift, Aryaman et al. (2019), *Genetics*, Equation 13 and Figure 2E–H, time in days. In three predeclared conditions the early slope of the heteroplasmy variance over Equation 13 lies inside 0.80–1.20 with simultaneous 99% intervals; 38 of 39 condition intervals do, and a rerun of the remaining one contains 1. The 0–2 day window tests the hazards and the estimator, not the fast-switching assumption.
  - Chapter 21 (four pages, `examples/mtdna_bottleneck`): the mtDNA bottleneck in mouse development, Johnston et al. (2015), *eLife*, Figure 3 and the HB measurements of Figure 4. Approximate Bayesian computation at distance 40 with a six-phase birth–death–partition model. The reconstructed copy-number band is three times wider than the published envelope from day 70, and its median at day 100 is 23 times below the published curve, an unresolved discrepancy. Twelve of 15 independent HB groups lie inside their group-sized prediction bands.
  - Chapter 22 (one page, `examples/two_stage_expression`): protein distributions of the two-stage expression model, Shahrezaei & Swain (2008), *PNAS*, Figure 1B–D. Two distributions with mean 50, the exact finite-lifetime law against the negative binomial of Equation 9, checked against an independent stationary master-equation solver and four 10,000-cell ensembles. The published Figure 1D values agree with the reconstruction in bits and are about 1.47 times larger in nats; the unit is not stated in the paper and the figure's axis was not inspected.
  - Chapter 23 (four pages, `examples/yeast_rna_fit`): fitting yeast STL1 RNA count distributions with fcmaes, Munsky et al. (2018), *PNAS*, Figures 2 and 4D–E, with a C++17 master-equation solver local to the example (fixed build flags). A fit to the count histograms scores 2.038 nats per cell on all usable cells against 2.397 for a fit to the means. Both fits search a box centered on the authors' archived fit; a review search on the 0.2 M data from a box two decades wide without that vector reaches the same score. The spatial result and the transcription-site prediction recompute the authors' archived parameter vector.
- Guide chapter 17 follows three points confirmed by an author of the papers (personal communication, November 2026): mutant templates can mutate, a cell whose ATP reaches zero keeps its ATP and copy counts for the rest of the simulation, and the tissue study counts 360 days per year. The full tier was refitted and rerun on the 360-day year (lifespans of 1,080 to 28,800 days; 12 fits, 20,000 validation cells each, seed 20261121); a 365-day year is a sensitivity. At three years an affected cell holds 34.7 mutant lineages under drift, 29.3 under the size advantage and 1.26 under transcription-linked replication (PNAS: 1.26). The deterministic size results are reported in hours with both year conversions; the size paper's printed 19.33 years matches 365 days, an open question. `validation/check_kk14.py` checks the year length of the saved fits and the deterministic rows of the page.

## [0.8.0] - 2026-11-17

Answers to feedback from a researcher who reproduced a published mtDNA drift
study with 0.7.1: the Python builder writes species with attributes and
observables, the largest clone is an observable (`max_count`), long runs need
no raised limits, an incomplete ensemble warns, and pair rules such as "x
replaces y" are neutral. The guide has a new chapter 16, the researcher's
tutorial re-creating Figure 1 of the study (a draft for the author's review).

### Engine: added

- Observables of `crn-craft.model/1.0` have a new reduction, `max_count`: the largest count times weight over the matching instances, for example the size of the largest clone, at every report time. It runs on every method (tree, static methods, the generated event loop, ODE kinetics with its gradient). Older model versions refuse it with `CRN-E003`; the `rules-model` schema is unchanged.

### Engine: fixed

- Pair rules (two identical patterns) whose products depend on which molecule is `x`, such as "x replaces y", now assign `x` and `y` at random when the two molecules come from different instances, under `crn-craft.run/1.0` (sampler `chacha8-u53/rules-direct/3`). Before, `x` was always the molecule whose instance came earlier in the engine's internal order, so such a rule favored older instances: in a neutral two-clone test one clone took over in every replicate. Rules with label-independent products (`x.size + y.size`, both molecules kept), pairs over species without attributes (one instance) and requests before `run/1.0` keep sampler version 2 and their streams byte for byte; the classification is part of version 3. A `crn-craft.model/1.0` document is needed (the Python builder writes one whenever it uses species with attributes). Exact-law check: 80 comparisons against the FSP law and a sample reference of an equivalent counts network, 0 failures; the 0.7.1 CLI fails 64 of them ([RESULTS.md](validation/merge/RESULTS.md), "0.8 pair labels").

### Engine: changed

- Under `crn-craft.run/1.0`, kept final instances (`keep_instances`) are no longer reserved before the run as `keep_instances × max_instances × (8 × attributes + 48)` bytes, which refused, for example, 3,000 kept cells with the default `max_instances` (16.8 GB) although each cell held about 40 instances. The run estimates them as replicates finish and drops them early (`output_limit`, `CRN-R045`) only once they cannot fit `max_output_bytes` (estimate above twice the budget; the estimate is under twice their JSON); otherwise the exact size check at the end decides, as before. `max_instances` then bounds only the instances alive in one replicate. Requests before `run/1.0` keep the reservation.
- The reservation error (`CRN-R020` at `/budget`) itemizes the replicate records, the in-flight paths (worker threads), the kept paths, the kept instances (before `run/1.0`) and the trackers and logs, and its hint names the largest part.

### Changed

- The optional jobs integration (`integrations/jobs`) pins optimization-jobs `41d5f00` (main after 0.4.1: command jobs may declare a progress file; the job crates are still 0.4.1) and fcmaes-rust `e996062` (main after 0.3.0, the merge that moves its own optimization-jobs pin there; the fcmaes crates are still 0.3.0), so both name one job API. `validation/check_jobs.py` records the new revisions. Through `optimization-run` at 41d5f00 it passes all 15 rows, 17 jobs and 18 manifests ([jobs-pin-41d5f00.json](validation/campaign/jobs-pin-41d5f00.json)); the report equals the 78970a2 report except for the three recorded pins.
- The optional jobs integration (`integrations/jobs`) pins fcmaes-rust `64e11b3` (release 0.3.0: a cancel or deadline now stops running retries instead of letting them spend their budget) and optimization-jobs `78970a2` (tag `v0.4.1`). `validation/check_jobs.py` records the new revisions. Through `optimization-run` 0.4.1 it passes all 15 rows, 17 jobs and 18 manifests ([jobs-pin-78970a2.json](validation/campaign/jobs-pin-78970a2.json)). The report equals a rerun with the old pins and `optimization-run` 0.4.0 on the same tree ([jobs-pin-12f9d57-at-0.7.1.json](validation/campaign/jobs-pin-12f9d57-at-0.7.1.json)) except for the three recorded pins. Its objectives differ from the older `jobs-pin-12f9d57.json`, which predates the 0.7.0 engine changes.

### Added (Python package)

- **Species with attributes in the builder** (`crn.Model` and
  `crn.rules.Model`): `add_species(name, attributes=[...])` declares a
  species whose molecules carry attributes, and `add_initial(name, count,
  **attributes)` gives its molecules at time 0 (repeated calls with the
  same values add up; counts may be parameter expressions). Every species,
  with attributes or not, keeps an observable of its count under its name.
- **Reactants and products for such species:** `crn.pattern(species,
  where=None, factor=None, label=None)` as a reactant (a plain name is any
  molecule, labeled `x` and `y` as before); `crn.copy(label, **overrides)`
  and `crn.new(species, **attributes)` as products. Pattern and product
  dictionaries of the model document are accepted too. Unknown labels,
  unknown or missing attributes, a bare product name of a species with
  attributes, a whole-propensity string with `where` or `factor` and two
  different patterns over one species are refused when the reaction is
  added, with a message that names the fix. A mapping of species with
  `attributes` is refused (one call per species with attributes).
- **`crn.mass_action(expression)`**, a rate per combination of reactant
  molecules given as an expression (the rule's `rate`); a plain string
  stays the whole propensity.
- **`add_observable(name, species, where=None, weight=None, reduce="sum",
  label=None)`** with the reductions `sum`, `distinct`, `max`, `min` and
  `max_count` (the largest copy number among the matching instances).
- `crn.rules.Model` writes `crn-craft.model/1.0` as soon as a model uses a
  call new in this release (a species with attributes, `add_initial` with
  attributes, `add_observable`, `crn.pattern`, `crn.copy`, `crn.new`), so
  `crn.rules.ensemble` runs it under `crn-craft.run/1.0` with the engine's
  random pair labels; models built with the calls of 0.7.1 keep the 0.6.0
  versions, and a rules-model document of `from_dict` keeps its version
  until such a call edits it.
- `Model.from_dict` keeps documents with attributes and filtered
  observables editable (also documents without a count observable per
  type, which stay without it); `crn.Model.from_dict` also edits
  `rules-model/0.1` and `0.2` documents without an ATP block.
- **`crn.IncompleteEnsembleWarning`** (a `UserWarning`): `simulate()` and
  `CompiledLoop.verify` warn when replicates end on a budget or fail, with
  the count per termination and the argument to raise for each (and when a
  result exceeded `max_output_bytes`). Canceled runs and stopped replicates
  are not reported. The package registers the filter `"always"` for it at
  import, after any other filter, so a loop over batches reports every
  batch and a filter of the user still wins. `strict=True` on `ensemble`
  and `prepare` (both namespaces) raises **`crn.IncompleteEnsembleError`**
  (a `RuntimeError`) instead, with `counts` and the `result`;
  `bind_parameters` keeps it.

### Changed (Python package)

- **Budgets of `crn.ensemble` and `crn.rules.ensemble`:** `max_events`
  defaults to 10⁸ (was 10⁶), and `max_sampling_steps` defaults to `None`,
  16 random words per allowed event (was 8 × 10⁶), so raising `max_events`
  alone is enough for a long run; an explicit value wins. `max_events=None`
  removes the event and sampling limits: the request records 2⁶⁴ − 1, so it
  still replays exactly; pair it with `wall_time_s`. Requests written with
  the defaults change, so their `run_sha256` changes; runs that completed
  before give the same numbers. `max_events=1_000_000,
  max_sampling_steps=8_000_000` writes the 0.7.1 request. Budgets outside
  [0, 2⁶⁴ − 1] raise `ValueError`, and a `bool` for a budget (`max_events`,
  `max_sampling_steps`, `max_instances`, `max_output_bytes`, `threads`,
  `wall_time_s`) raises `TypeError`, before the engine sees them. The command
  line and `prepare` use the budgets of the request as written.

### Documentation (Python package and guide)

- Guide chapter 16, a contributed tutorial by Axel Kowald (draft for the author's review): re-creating Figure 1 of Kowald & Kirkwood (2013), *Aging Cell* 12:728–731, with a lumped two-reaction model (`static_direct`, `compile_loop`), a sweep with logistic regression, and the clone model built with the builder (`max_count`). The script `examples/kk13/kowald_kirkwood_2013.py` runs it in three sizes and stores its results; `validation/check_kk13.py` checks the quick size and the tables.
- Chapter 14 builds a model with attributed species (an mtDNA clone model
  with `new_id()`, `distinct` and `max_count` observables) entirely with the
  builder; hand-written documents follow as the special case. Chapter 3
  explains the new budgets, `max_events=None` and the warning; chapters 2,
  12e and 13, troubleshooting, migrating and the Python API reference are
  updated.

## [0.7.1] - 2026-11-14

The documentation is rebuilt around one user guide, and builder-built
models run faster and can use the fast path `mtdna_direct` (see
**Changed**).

### Documentation

- **One user guide** (`docs/guide/`) replaces `docs/tutorial.md` and
  `docs/mtdna-user-manual.md`: install, a first model, ensembles, results,
  speed, stop conditions and event logs, methods, reproducing published
  results, continuous variables, the command line, analysis and
  import/export, the mtDNA case study, fitting, model files and attributes,
  R, troubleshooting and migrating. Every model is built with
  `crn.Model`/`add_species`/`add_reaction`; model files are one late
  chapter. Every runnable block is checked in CI by
  `validation/check_guide.py`, normally and under `python -O`.
- **New pages:** a task index (`docs/howto.md`), a landing page
  (`docs/index.md`) and a comparison with GillesPy2 and rebop
  (`docs/comparison.md`), whose speed figures come from committed
  measurements, including a new one of rebop 0.10.0 on this engine
  (`validation/merge/rebop-comparison-0.7.json`).
- **Sorted by reader:** `docs/reference/`, `docs/developer/`,
  `docs/evidence/`, `docs/history/`. Every old path keeps a page that
  points to the new one.
- **Python API reference** generated from the docstrings
  (`validation/make_python_reference.py`; CI fails when it is stale).
- **A documentation site** built with mdBook (`book.toml`,
  `docs/SUMMARY.md`, `.github/workflows/docs.yml`), deployed from `main`
  to GitHub Pages.
- The README starts with a working example.
- The frozen 0.6.0 manual (`validation/compat/manual-0.6.0.md`) still runs
  in CI.
- The mtDNA case study (pages 12 to 12e) and the fitting chapter's scripts
  (`examples/mtdna/fit_*.py`) run the builder model on `mtdna_direct`; the
  ATP model and the compiled loop keep their own methods. Docstrings that
  were missing or stale are completed (`PreparedEnsemble`, `ImportFailure`,
  the importers' return value, the speed of `mtdna_direct`), and the crates'
  doc comments link the new documentation paths.

### Changed

- Faster whole-rule propensities and expression rates, with every result
  unchanged byte for byte: a subexpression that several rate programs of
  one model share (the vacancy term of a builder-built model) is computed
  once per event, programs use fused steps, products of a value with
  constants and counts run without the interpreter, and stops of the form
  `T > 0 && P >= f * T` over sums of observables have their own form. The
  builder form of the guide's three-class mtDNA model runs Static Direct
  2.7 times faster (68.4 against 186.7 ns per event), within 1.4 times the
  model file's time per event under Static Direct (see
  `validation/merge/RESULTS.md`, "E1").
- `mtdna_direct` certifies the builder form of the three-class model
  (attribute-free species, whole-rule propensities, the takeover stop over
  sums of counts) in `crn-craft.run/1.0` requests and runs the fast path
  with the file form's sampler identity; the builder form's kernel equals
  the file form's, so its draws do too, and it takes the file form's time
  (0.97 times). Requests of the `rules-run` versions keep the fallback with
  `CRN-R051`. An exact-law check of the builder form under `mtdna_direct`
  passed (120 comparisons, 0 failures).
  **This is the one case in which a 0.7.0 result does not replay byte for
  byte:** a `run/1.0` request that names `mtdna_direct` for a builder-built
  three-class model ran the Static Direct fallback in 0.7.0 (sampler
  `chacha8-u53/rules-static-direct/1`, with the warning `CRN-R051`) and
  runs the fast path now (`chacha8-u53-ziggurat/rules-mtdna-direct/1`).
  The request hash is the same; the paths are other samples of the same
  law, and the sampler in the result says which one ran. Every other
  stored request gives the bytes of 0.7.0.

## [0.7.0] - 2026-11-12

One engine. The network engine and the rules engine are merged into a
single engine in the `crn-craft` crate: every network model converts to a
rules model, and one event loop, one expression language, one random
number generator (ChaCha8) and one set of contracts serve both. The new
contracts are `crn-craft.model/1.0`, `run/1.0`, `result/1.0`, `check/1.0`,
`fsp-result/1.0`, `analysis/1.0`, `archive/1.0`, `archive-check/1.0`,
`import/1.0`, `report/1.0` and `describe/1.0`. Every rules document of 0.6.0 (`rules-model` 0.1–0.4,
`rules-run` 0.1–0.6) replays byte for byte. Results of the 0.6.0 network
engine do not replay; they are reproduced in law, not in bytes (see
**Migration**). New features: quantile statistics and the median, saving
results as markdown or JSON (`Result.save`), the network engine's event
selectors for Static Direct, higher-order rules, and limits 16 to 64 times
larger.
FSP, network analysis, ODE right-hand sides and GillesPy2 export now work
on rules models. The CLI gate of the merge timed the best unified method
against the best 0.6.0 method on twelve models: within 1.25× on each,
between 0.66× and 1.20×. On an mtDNA workload (the three-class CME model
through `crn_craft.rules`) 0.7.0 takes 0.72× to 1.00× the time of 0.6.0, with
identical results.

### Added

- **Quantile statistics.** `outputs.quantiles` in `run/1.0`: up to 16
  probabilities in (0, 1). The result's `statistics.quantiles` holds, per
  report time and observable, NumPy's default quantile (type 7, equal bit
  for bit). Python: `ensemble(..., quantiles=...)`,
  `prepare(..., quantiles=...)`, `result.statistics["quantiles"]` (a dict
  of DataFrames) and `result.statistics["median"]`.
- **Saving results.** `Result.save(path, *, paths=True)` writes a markdown
  report (`.md`) or a JSON report (`.json`, `crn-craft.report/1.0`).
  `crn_craft.load_report(path)` reads the JSON report back. `Result.model`
  and `Result.request` give the documents a result came from.
- **Selectors.** `method.selector` for `static_direct` in `run/1.0`:
  `linear` (the scan of every rules-run version), `composition_rejection`,
  `sorting`, `rssa_cr` and `auto`. `auto` is the default in `run/1.0`. It
  chooses RSSA-CR from 8 channels when no rate reads two or more species
  (from 128 channels when the populations start small),
  composition–rejection from 128 channels, and the linear scan otherwise;
  `describe()["selectors"]["auto"]` lists the thresholds.
- **Higher-order rules.** A pattern `count` (1 to 2,147,483,647) in
  `model/1.0`, for attribute-free types. `rate` gives rate × Π C(n, k).
  `static_direct`, `next_reaction`, `tau`, `hybrid` and generated event
  loops run them; `tree`, `mtdna_direct`, `binomial` and rates kernels
  refuse them (`CRN-R020` at `/method`). `add_reaction` takes three or more
  reactant molecules.
- **Larger limits** in `model/1.0`: 4,096 types, 16,384 parameters, 4,096
  observables and 65,536 rules; the static methods accept 4,096 instance
  tuples and 65,536 channels. The `rules-model` versions keep their limits.
- **Conversion.** `crn-craft convert MODEL` and `crn_craft.convert(model)`
  turn any network model into `model/1.0`. Hill laws become stable-form
  propensities and reserved function names are renamed. Networks without
  reactions and population limits are refused with `CRN-R016`.
- **Analysis on rules models.** FSP (a `run/1.0` request with method
  `fsp`, `Model.fsp(...)`, result `fsp-result/1.0`), conservation laws and
  structure (`crn-craft analyze`, `Model.analyze()`, `analysis/1.0`), ODE
  right-hand sides and Jacobians (`Kinetics::from_bytes`, `crn-diffsol`)
  and GillesPy2 export (`crn-craft export MODEL gillespy2`,
  `Model.to_gillespy2()`) read every model version. A model whose set of
  species is not closed is refused with `CRN-R017`.
- **Archives for rules runs.** `crn-craft run MODEL REQUEST --archive DIR`,
  `PreparedEnsemble.archive`, `crn_craft.rules.verify_archive`; contracts
  `archive/1.0` and `archive-check/1.0`, read by `crn-craft verify`.
- **Python.** The rules API at the top level (`import crn_craft as crn`:
  `crn.Model`, `crn.ensemble`, `crn.prepare`, `crn.compile_loop`,
  `crn.convert`, `crn.check`, `crn.describe`, `crn.load_example`, ...),
  `Model.from_dict`,
  `crn.read_sbml` and `crn.read_bngl` (returning a `Model`), and
  `python -m crn_craft` with the native commands.
- **Command line.** `crn-craft run` and `crn-craft check` for every model
  version, and `crn-craft describe` with `describe/1.0` and one kind per
  schema (`crn-craft describe run-1.0`).

### Changed

- `crn_craft.rules` keeps its names, defaults, documents and results; the
  top level has the same names with the 1.0 defaults. A Static Direct
  request that it writes
  as `run/1.0` (because of `quantiles=` or a `model/1.0` model) names
  `"selector": "linear"`, so adding quantiles never changes the paths. The
  top-level `crn.ensemble` writes `model/1.0` and `run/1.0` and leaves the
  selector to `auto`; the top-level `crn.compile_loop` and `crn.loop_source`
  build for that `model/1.0` document, while `crn_craft.rules.compile_loop`
  builds for the bytes as given.
- `crn-craft rules` and `crn-craft rules-check` are now `crn-craft run` and
  `crn-craft check`; the old names stay as aliases.
- `crn-craft describe` and `crn_craft.describe()` return `describe/1.0`,
  the same document from both. The rules engine's 0.6.0 fields are under
  `legacy.rules`. `crn_craft.rules.describe()` reports `"crate":
  "crn-craft"`. The `--version` milestone is `unified-engine`.
- A network model given to a rules command is refused with `CRN-E033` at
  `/schema` (0.6.0: `CRN-E003`).
- Static Direct under `run/1.0` accepts a positive wait too small to move
  the clock; 1,000,000 such steps in a row fail with `CRN-R030`. Every
  `rules-run` version keeps 0.6.0's strict rule.
- The importers (`crn_craft.importers.import_sbml`, `import_bng_net`,
  `crn-craft-import`) return `crn-craft.import/1.0` with a `model/1.0`
  model. Rate constants are strings in `report["model"]["rules"][i]["rate"]`.
- Jobs (`crn-job-worker`, `app.crn.fit-moments`, `app.crn.circuit-score`)
  are at problem version 3. They take `model/1.0` models, and their
  objective values differ from version 2 (another engine and random
  stream).
- The crate `crn-craft-rules` is a deprecated facade that re-exports
  `crn_craft::rules`.

### Removed

- The network engine of 0.6.0: its event loops (Direct, cached Direct,
  composition–rejection, sorting Direct, RSSA-CR, next reaction and the
  network tau leap), the xoshiro256++ stream and the `fast` policy. Its
  algorithms live on as selectors of the one engine; see **Migration**.
- Commands `simulate`, `simulate-cached`, `ssa`, `tau` and `fsp` (now usage
  errors, `CRN-E031`). `check MODEL RUN` with a network `run/0.1` request
  now answers `check/1.0` with `CRN-E033`, and `verify` refuses
  `archive/0.1` directories with `CRN-E065`.
- Schemas `run`, `result`, `result-v1`, `ssa-run`, `ssa-result`,
  `tau-request`, `tau-result`, `archive`, `archive-check`, `check`,
  `fsp-result`, `analysis` and `analysis-v1` (all 0.x). The `state` schema
  stays (`crn-craft analyze MODEL STATE` reads it), and so does the network
  `model` schema: network `model/0.1` files are still read through the
  converter.
- Python: the top-level network functions (`run_spec`, `simulate`,
  `prepare` for network runs, `ssa_spec`, `simulate_ssa`, `prepare_ssa`,
  `prepare_parameters`, `mass_action_kernel_source`, `tau`, `fsp`,
  `model_bytes`), the classes `PreparedRun`, `PreparedSsaRun`,
  `ParameterTemplateRun` and `BoundParameterRun`, the packaged network
  models, and the native functions behind them.
- Rust: the modules `simulation`, `tau`, `network`, `parameters`,
  `codegen`, `validate`, `contracts` and `next_reaction` (its clock heap is
  `rules::clocks`); everything in `ssa` except `exponential_from_words`;
  `CheckReport`, `CompiledNetwork`, `parse_model`, `parse_run`,
  `check_bytes`, `check_files` and `describe_network` at the crate root;
  the 0.1 archive types and functions (`simulate_files`,
  `simulate_cached_files`, `verify_archive`, `validate_result`); the 0.1
  FSP result types and `fsp::solve`; the network sampling helpers in
  `sampling`; `Kinetics::compile`. `ModelRef`, `Ensemble` and `Statistic`
  moved into `crn_craft::rules` unchanged.
- The example network files moved to `models/legacy/`; `models/examples/`
  holds their converted `model/1.0` files.

### Known limitations

- Speed. On the twelve gate models the unified engine's best method takes
  between 0.66× and 1.20× the time of 0.6.0's best (`validation/merge/RESULTS.md`).
  The larger generic workloads remain 5–18 % slower, mainly because ChaCha8
  costs more per random word than 0.6.0's xoshiro256++. Single timings on
  the measuring host vary by up to 1.5×.
- Tau leaping on networks with about a thousand channels is far slower than
  Static Direct: each attempted leap evaluates every channel. Use
  `static_direct` (with `auto` or `rssa_cr`) there.
- `bind_parameters` prepares the whole model again for each candidate
  (about 0.1 ms per call on a 12-species model). On small, short runs this
  is 1.5× slower than 0.6.0's parameter templates.
- Generated event loops run the linear scan only, and refuse models whose
  generated source would exceed 1 MiB.

### Migration

Rules documents and `crn_craft.rules` code of 0.6.0 run unchanged with the
same results. For network-engine users:

**Results.** Network-engine results of 0.6.0 do not replay byte for byte:
the network loops and xoshiro256++ are gone. The unified engine samples the
same laws. A law gate checked it over 4,814 comparisons on twelve models,
including FSP references, with 0 failures, for every selector. (The first
RSSA-CR run failed on one model, where a step's wait could not move the
clock; with the clock rule above, the rerun with the declared seeds passed.)

**Python** (top level, `import crn_craft as crn`):

| 0.6.0 | 0.7.0 |
| --- | --- |
| `crn.load_example(name)` (network bytes) | `crn.load_example(name)` returns a `crn.Model` of the converted model |
| `crn.run_spec(...)` + `crn.simulate(model, run)` | `crn.ensemble(model, end=..., report_times=..., replicates=..., method="static_direct").simulate()` |
| `crn.prepare(model, run, cached=...)` | `crn.prepare(model, request)` with a rules or `run/1.0` request |
| `crn.ssa_spec`, `crn.simulate_ssa`, `crn.prepare_ssa` | `crn.ensemble(..., method="static_direct", selector=...)` or `method="next_reaction"` |
| `crn.prepare_parameters(model, request)`, `ParameterTemplate.bind(values)` | `crn.ensemble(...)` then `run.bind_parameters({name: value})` |
| `crn.mass_action_kernel_source(model)` | `crn.loop_source(model)`, `crn.compile_loop(model)` |
| `crn.fsp(model, run)` | `model.fsp(end=..., report_times=..., bounds={...})` |
| `crn.tau(model, request)` | `crn.ensemble(..., method={"kind": "tau", "epsilon": ...})` |
| `crn.analyze(model)` | `crn.Model(...).analyze()` or `crn.load_example(name).analyze()` (`analysis/1.0`) |
| `crn.check(model, run)` (`check/0.1`) | `crn.check(model, request)` (`check/1.0`) |
| `crn.model_bytes(document)` | `crn.rules.model_bytes(document)` |

**Command line:**

| 0.6.0 | 0.7.0 |
| --- | --- |
| `crn-craft simulate MODEL RUN DIR`, `simulate-cached` | `crn-craft convert MODEL > model.json`, then `crn-craft run model.json request.json --archive DIR` |
| `crn-craft ssa MODEL REQUEST` | `crn-craft run` with `"method": {"kind": "static_direct", "selector": ...}` or `next_reaction` |
| `crn-craft tau MODEL REQUEST` | `crn-craft run` with `"method": {"kind": "tau", "epsilon": ...}` |
| `crn-craft fsp MODEL RUN` | `crn-craft run MODEL REQUEST` with method `fsp` |
| `crn-craft check MODEL [RUN]` (`check/0.1`) | `crn-craft check MODEL [REQUEST]` (`check/1.0`) |
| `crn-craft verify DIR` of an `archive/0.1` | rerun with `crn-craft run ... --archive DIR`; `verify` reads `archive/1.0` |
| `crn-craft rules`, `rules-check` | `crn-craft run`, `check` (aliases kept) |

**Contracts:** `model/0.1` → `model/1.0` (by `crn-craft convert`);
`run/0.1`, `ssa-run/0.1`–`0.4`, `tau-request/0.1` → `run/1.0`;
`result/0.1` and `0.2` (the schemas `result-v1` and `result`),
`ssa-result/0.1`–`0.4`, `tau-result/0.1` → `result/1.0`; `fsp-result/0.1`
→ `fsp-result/1.0`; `check/0.1` → `check/1.0`; `analysis/0.1` and `0.2`
→ `analysis/1.0`; `archive/0.1`, `archive-check/0.1` → `archive/1.0`,
`archive-check/1.0`; `describe/0.11` → `describe/1.0`. The `rules-*` contracts are unchanged; `model/1.0`
means what `rules-model/0.4` means.

**Rust:**

- `crn_craft_rules::X` → `crn_craft::rules::X`. The old paths still compile
  through the deprecated facade crate.
- Struct literals gain fields: `Method::StaticDirect { .., selector: None }`,
  `Outputs { .., quantiles: None }`, `Statistics { .., quantiles: None }`,
  `RulesCheck { .., run_sha256: None }`.
- `crn_craft::describe()` is `describe/1.0`.
- `Kinetics::compile(&contracts::Model)` → `Kinetics::from_bytes`, which
  reads every model version; the public fields `Kinetics::model` and
  `Kinetics::network` are gone (use `species()`, `initial()`,
  `parameter_values()`).
- The analysis functions take a `&crn_craft::rules::FlatView`.
- `parameters::ParameterTemplate` → `rules::prepare(model,
  request)?.bind_parameters(&values)`.
- `crn_craft::tau::poisson_with` → `crn_craft::sampling::poisson_with`.

## [0.6.0] - 2026-11-10

Two small Python changes from user feedback on 0.5.0, and R documentation.
`Result.paths` is ordered (replicate, time, variable), like
`event_columns()`; this breaks code that indexes the 0.5.0 array by
position (see **Migration**). `rules.Model.set_stop` sets a builder model's
stop condition. `docs/using-from-r.md` shows CRN-craft from R through
reticulate. The engine, the contracts and stored models are unchanged.

### Added

- Python: `rules.Model.set_stop(condition)` sets the model's stop condition
  (the rules-model `stop` field), an expression over parameters and species
  counts such as `"I == 0"`; `set_stop(None)` removes it. A `Model` is not
  a dictionary, so `model["stop"] = ...` raises `TypeError`; the manual's
  troubleshooting section now says so. Models without a stop write the same
  bytes as before.
- `docs/using-from-r.md` and `examples/r/sir.R`: CRN-craft from R through
  reticulate (setup, an SIR ensemble with a stop and kept paths as an R
  array, event logs, pitfalls such as integer counts and length-1 vectors),
  tested with R 4.3.3 and reticulate 1.47.0; linked from the README, the
  Python README and the mtDNA manual.

### Changed

- **Breaking (Python):** `Result.paths` has the dimensions
  `("replicate", "time", "variable")`, the order of `event_columns()`, instead
  of 0.5.0's `("time", "variable", "replicate")`. Code that selects by name
  (`sel`, `mean("replicate")`) is unchanged; code that indexes positions or
  uses `.values` changes. `result.paths.transpose("time", "variable",
  "replicate")` gives the 0.5.0 order. Coordinates, values, attrs,
  `paths_frame()` and `to_xarray()` are unchanged. The conversion is as fast
  as before or faster (`validation/mtdna/python-results-timing.json`,
  re-measured): 0.046 s and 0.21 s for 4,000 cells with 37 and 155 reports.

### Migration

| 0.5.0 | Now |
| --- | --- |
| `result.paths.values[t, v, r]` | `result.paths.values[r, t, v]` |
| `result.paths.sel(variable="X").to_pandas()` (times × cells) | the same call gives cells × times; add `.T` for the old shape |
| `result.paths.transpose("replicate", "time", "variable")` | `result.paths` |
| `model.to_dict()` edited to add `"stop"` | `model.set_stop(...)` (the dictionary still works) |

## [0.5.0] - 2026-11-08

Python ergonomics and two engine extensions from user feedback on 0.4.0.
Compiled event loops (`rules.compile_loop`) now cover string rates and
every other model Static Direct runs, byte-identical and 2.0–2.2× faster
than the interpreter on the builder's SIR model. rules-model/0.4 adds
independent continuous variables, which `hybrid` integrates once per run
for all replicates (2.8× on an eight-compartment forcing). In Python,
`add_species` and `add_parameter` take mappings, `add_ode` (also
`add_ODE`) replaces `add_continuous`, and kept paths and event logs are
xarray DataArrays, which makes xarray a required dependency; see
**Migration**. Stored models and requests replay byte-identically.

### Added

- Compiled loops for string rates. `generate_rules_loop` (and so
  `rules.compile_loop` and `rules.loop_source`) now emits every model that
  Static Direct runs: expression rates, whole-rule `propensity` rules (the
  string rates of `rules.Model.add_reaction`), and `distinct`, `max` and
  `min` observables besides constant and vacancy rates and sums. The
  emitted code performs the interpreter's floating-point operations in the
  same order (the same `libm` functions, NaN through comparisons, logic
  and `if`, short-circuit `&&` and `||`, NaN-keeping `min` and `max`), so
  results stay byte-identical. Models whose loops were already supported
  generate the same source as before. The remaining refusals, `CRN-R020`
  at `/method`: methods other than `static_direct` (and so models only
  another method runs: continuous variables, ATP blocks, instances that
  change identity) and loops over 1 MiB of source. On the builder SIR model
  (N = 10,000, 2,000 replicates) the compiled loop was 2.00× faster than
  the interpreter with inverse waits and 2.18× with Ziggurat waits, end to
  end from Python (declared target 1.5×;
  `validation/rules/compiled-loop-string-rates.json`). Six new checked-in
  loops in `crates/crn-craft-rules/tests/generated/` and four new models in
  `validation/check_compiled_loop.py` cover 1 and 2 threads, both waiting
  times, trackers, event logs, stops and budgets.
- `crn-craft.rules-model/0.4`: rules-model/0.3 plus an optional boolean
  `independent` on a continuous variable (default `false`). An independent
  variable's `initial` and `derivative` may read only parameters and other
  independent variables (`CRN-R012` at the derivative's path otherwise);
  the field in a 0.1–0.3 document is refused with `CRN-R015`. `hybrid`
  integrates the independent subsystem once per prepared run over
  [0, end], at the request's tolerances with the same Dormand–Prince 5(4)
  pair, and every replicate and thread reads it from that dense output, so
  results stay independent of `threads`; each replicate integrates only the
  dependent variables and the integrated propensity. A `stop` bound on an
  independent variable ends every running replicate at the same time. The
  shared solve runs during preparation (for every `bind_parameters`
  candidate too), bounded by the step budget, not by `wall_time_s` or the
  cancel file. Validation (`validation/hybrid/RESULTS.md`, sections C–E,
  declared before the first run): four exact-law gates (Gompertz mortality,
  a dependent variable reading an independent one, a stop bound, an
  eight-compartment pulse; largest D 0.0046 against ε 0.0150), four
  two-sample tests of `independent: true` against `false` (p ≥ 0.345), and
  2.77× faster on the pulse model (declared target 2×). The rules-model
  schema gains 0.4; the native `describe` lists it in `accepted_models`.
- Python: `rules.Model.add_species` and `add_parameter` take a mapping,
  `add_species({"S": 999, "I": 1})` and `add_parameter({"gamma": 0.01,
  "beta": 2e-4})`, declared in mapping order as one call each would; an
  invalid entry declares nothing. `add_parameters` is the same method.
- Python: `rules.Model.add_ode(name, initial, derivative, *,
  independent=False, lower_bound=None, on_bound="stop")`, also named
  `add_ODE`. `independent=True` writes `"independent": true` and makes the
  builder write rules-model/0.4; without independent variables the builder
  writes the same rules-model/0.3 bytes as 0.4.0.
- Python: `Result.paths_frame()` and `Result.event_frame(replicate=None)`
  return the DataFrames that `paths` and `event_columns` returned in 0.4.0.
- `examples/mtdna/14_independent_ode.py`, a daily rhythm as two
  independent ODEs on the three-class model; user-manual sections on
  compiled string rates and independent ODEs, and on what `compiled=` on
  `rules.ensemble` and `rules.prepare` does against `simulate(compiled=)`.

### Changed

- **Breaking (Python):** `Result.paths` is an xarray DataArray with
  dimensions `("time", "variable", "replicate")`: report times ×
  observables (continuous variables last) × kept replicates, float64, NaN
  after a budget stop. Its `attrs` hold `sampler`, `method` (JSON text),
  `root_seed`, `model_sha256` and `run_sha256`, all storable in netCDF.
  Converting 4,000 cells with every path kept took 0.06 s (37 reports) and
  0.30 s (155 reports), as long as the 0.4.0 frame
  (`validation/mtdna/python-results-timing.json`).
- **Breaking (Python):** `Result.event_columns()` returns a DataArray with
  dimensions `("replicate", "entry", "variable")`, NaN-padded to the
  longest log, with the coordinates `time`, `rule` (−1 for a leap, −2 as
  padding), `rule_name` and `length`; `event_columns(id)` returns one
  replicate's log with dimensions `("entry", "variable")`.
- Python: xarray (≥ 2024.6) is a required dependency; the
  `crn-craft[xarray]` extra still installs, and `to_xarray()` no longer
  raises `ImportError`.
- README: links the [overview of the 18 related repositories](https://github.com/dietmarwo/fcmaes-rust/blob/main/docs/repositories.md).
- The optional jobs integration (`integrations/jobs`) pins optimization-jobs `12f9d57` (its 0.4.0 release `602d31a` plus documentation-only changes) and fcmaes-rust `f764a75`, whose crates are unchanged since `583f33a` apart from that pin. `validation/check_jobs.py` records the new revisions; its rerun against a runner built at `12f9d57` matches the review report except for these pins (`validation/campaign/jobs-pin-12f9d57.json`).

### Fixed

- Documentation that described 0.3 or pre-0.6 behaviour as current:
  - The crate READMEs' `Cargo.toml` snippets now use `"0.4"`; `"0.3"` resolved to 0.3.x, which lacks rules-run/0.6 and `compile_loop`.
  - The performance analysis no longer calls `rules.compile_loop` unreleased.
  - The kernel checklist labels its 69/135 ns and 1.12× figures as measured with the pre-0.6 default (inverse waits, per-event trackers).
  - The technical report gives the native discovery version per release.
  - The user manual shows `add_continuous`'s bound arguments as keyword-only.
  - The tutorial notes that next reaction defaults to `fast=False`.

### Deprecated

- Python: `rules.Model.add_continuous` emits a `DeprecationWarning`; use
  `add_ode` (or `add_ODE`), which takes the same arguments and
  `independent=`. It keeps working and writes the same document.

### Migration

Python code written for 0.4.0:

| 0.4.0 | Now |
| --- | --- |
| `result.paths`, a DataFrame | `result.paths_frame()`; `result.paths` is a DataArray |
| `result.paths.loc[3]` | `result.paths.sel(replicate=3)`, or `result.paths_frame().loc[3]` |
| `result.paths["mutants"].unstack("time")` | `result.paths.sel(variable="mutants").to_pandas().T` |
| `result.event_columns()`, `event_columns(id)`, DataFrames | `result.event_frame()`, `event_frame(id)`; `event_columns` returns DataArrays |
| `pip install "crn-craft[xarray]"` | `pip install crn-craft`: xarray is required |
| `Model.add_continuous(...)` | `Model.add_ode(...)` with the same arguments |

Stored rules-model 0.1–0.3 files and rules-run 0.1–0.6 requests keep their
meaning and replay byte-identically, and `bind_parameters` keeps their
model hashes, run hashes and result bytes (tested against values recorded
before the change).

## [0.4.0] - 2026-11-06

Faster generic Static Direct for Python: new defaults in rules-run/0.6
(Ziggurat waits and sparse trackers, 1.17× per event on the three-class
mtDNA model) and an opt-in compiled event loop (`rules.compile_loop`,
byte-identical to the interpreter, 2.2× on that model). Together 7.0 s →
2.6 s on the 1000-cell case of the performance analysis. Python
`static_direct` results use a different random stream by default; see
Migration.

Static Direct gets faster defaults in a new request version. Stored
rules-model 0.1–0.3 files and rules-run 0.1–0.5 requests keep their meaning
and replay byte-identically; Python's `method="static_direct"` now samples
with a different use of the random stream (see **Migration**).

### Added

- `crn-craft.rules-run/0.6`: the fields of 0.5, with new `static_direct`
  defaults. An absent `waiting_time` selects Ziggurat waits, and an absent
  `sparse_trackers` integrates every eligible tracker (an unweighted
  single-class count without a first-passage predicate) over its constant
  spans; without an eligible tracker the run integrates per event and does
  not warn. Explicit `waiting_time: "inverse"` and `sparse_trackers: false`
  restore the 0.5 default; an explicit `sparse_trackers: true` without an
  eligible tracker still warns with `CRN-R051`. The result is
  rules-result/0.3, whose shape is unchanged; its `method` echoes the
  request, and `sampler` names what ran. Every other method, including
  `hybrid` and the Static Direct fallback of `mtdna_direct` (inverse waits,
  per-event trackers), runs as under 0.5. The rules-run schema gains 0.6.
- On the 1000-cell three-class case of `examples/mtdna/performance.py`
  (two threads, two count trackers), the 0.6 default took 41.6 ns per event
  against 48.8 for the 0.5 default, 1.17× faster against a declared 1.10×
  target (`validation/mtdna/static-direct-defaults-timing.json`). It passed
  the K = 20 master-equation gate of the Ziggurat sampler with and without
  eligible trackers, and the worker-replay and event-log integral checks
  (`validation/mtdna/gates-static-direct-defaults.json`,
  [log](docs/campaign/static-direct-defaults-log-2026-11-06.md)).
- Discovery: the rules entry of the native CLI's `describe` gains
  `accepted_requests` (rules-run/0.1 to 0.6) and
  `static_direct_defaults_request`, so the native CLI reports
  `crn-craft.describe/0.13`; core and Python `describe/0.10` are unchanged.
- Tests: stored requests of every version from 0.1 to 0.5 replay to recorded
  result hashes (`crates/crn-craft-rules/tests/stored`); the generated event
  loop and kernel replay the 0.6 default byte for byte.
- `validation/check_mtdna.py --section generic` runs only the Ziggurat and
  sparse-tracker gate; `validation/benchmark_static_direct_defaults.py`
  times the two defaults.
- Opt-in compiled Static Direct event loops from Python, off by default.
  `crn_craft.rules.compile_loop(model, *, cache_dir=None, cargo="cargo",
  source=None, progress=True)` writes a small Cargo project around the
  generated rules loop, builds it with the user's Rust toolchain (1.85 or
  newer) against `crn-craft-rules` at exactly the installed version, from
  crates.io or from a checkout (`source=` or `CRN_CRAFT_SOURCE`), and
  returns a `CompiledLoop` (`fingerprint`, `path`, `version`, `cached`,
  `build_seconds`, `log`). `rules.ensemble(..., compiled=loop)`,
  `rules.prepare(..., compiled=loop)` and `simulate(compiled=loop)` run
  Static Direct requests in that program as a subprocess, with results
  byte-identical to the interpreter's; `CompiledLoop.verify(run)` checks a
  request both ways. Builds are cached in the user cache directory
  (`cache_dir=`, `CRN_CRAFT_CACHE_DIR`), keyed by the loop fingerprint, the
  installed version, `rustc -vV`, the target and Rust flags, and share one
  Cargo target directory; every call checks the program against the
  interpreter before returning it. `rules.loop_source(model)` returns the
  generated source without cargo. Refusals: `CRN-R020` at `/method` for
  other methods and for models the generator refuses, `CRN-R020` at
  `/model` for other model bytes and bound candidates, `ValueError` for
  `callback` and `batch_callback`, and `rules.CompiledLoopError` (reason
  `cargo_missing`, `build_failed` with the log path, or `mismatch`). It
  serves the rules-run/0.6 defaults and every explicit option. On the
  1000-cell three-class workload with two threads, end to end from Python,
  it was 2.21× faster than the interpreter under the 0.6 default (Ziggurat
  waits, sparse trackers) and 1.86× with inverse waits and per-event
  trackers (declared target 1.5×); the first build took 42 s on the two-CPU
  host. See
  `docs/decisions/compiled-rules-loop-python-2026-11-06.md` and
  `validation/mtdna/compiled-loop-python.json`.
- `validation/check_compiled_loop.py`, run in the `python` CI job against
  the checkout: byte-identical results over 1 and 2 threads, both waiting
  times, both tracker policies, event logs, the takeover stop, budgets and
  a cancel file, and every refusal. `validation/benchmark_compiled_loop.py`
  times the route. `validation/check_manual.py` runs manual blocks that
  call `compile_loop` against the checkout (`CRN_CRAFT_SOURCE`) and skips
  them without cargo unless `--require-cargo`.

### Changed

- The Python extension encodes rules results with
  `bindings/python/src/rules_payload.rs`, which compiled loops share; the
  bytes are unchanged.
- CI: `retry-runner-shortage.yml` reruns the failed jobs of a release or CI
  run when every job that did not succeed was cancelled before a runner picked
  it up (hosted macOS arm64 shortage), up to three attempts. A release is no
  longer held back until someone reruns it by hand.
- Python: `rules.ensemble` writes rules-run/0.6 for `static_direct`, given
  as a name or as a dictionary; options a dictionary leaves out take the 0.6
  defaults. Results carry `metadata["method"]` (rules-result/0.3).
  `rules.prepare` keeps the version of the request it is given.
- Rust: `RunVersion` gains `V06`; code that matches it exhaustively needs a
  new arm. A `Method::StaticDirect { waiting_time: None, sparse_trackers:
  None }` means the defaults of its request's version.
- The mtDNA user manual, the performance analysis, the rules guides and the
  READMEs describe the new defaults; the manual examples that use
  `static_direct` show their new output.

### Migration

- **Python `static_direct` results change.** The same seed gives other
  cell-by-cell numbers, with the same distribution: sampler
  `chacha8-u53-ziggurat/rules-static-direct-sparse-trackers/1` with an
  eligible tracker, `chacha8-u53-ziggurat/rules-static-direct/1` without.
  Tracker integrals can also differ in their last bits. To reproduce the
  numbers of 0.3.0, pass
  `method={"kind": "static_direct", "waiting_time": "inverse", "sparse_trackers": False}`;
  the sampler is then `chacha8-u53/rules-static-direct/1` again. The result
  document is rules-result/0.3 instead of 0.2 and adds `method`; frames,
  paths and observations equal those of 0.3.0.
- **JSON and Rust requests** of rules-run/0.1 to 0.5 are unchanged. A
  request moved to 0.6 without options gets the new defaults; add
  `"waiting_time": "inverse", "sparse_trackers": false` to keep the old
  numbers.
- **`mtdna_direct` fallback.** A model `mtdna_direct` does not certify still
  runs Static Direct with inverse waits and per-event trackers. Its numbers
  equal those of the explicit options above, no longer those of Python's
  `method="static_direct"`.

## [0.3.0] - 2026-11-06

The answer to the first user feedback on the 0.2.0 Python interface, from a
researcher simulating mtDNA mutant models: six findings, fixed in the
increments I1–I7 of [the plan](docs/history/plan-0.3.0-feedback.md). Python results
become pandas DataFrames, which breaks code written for the NumPy results of
0.2.0; see **Migration** below. Stored rules-model 0.1/0.2 files and
rules-run 0.1–0.4 requests keep their meaning and replay byte-identically.

### Highlights

- **Continuous variables** (rules-model/0.3, I5): ODEs between events that
  rule rates read, with optional lower bounds that stop or clamp, simulated
  by the new approximate `hybrid` method at declared tolerances
  (rules-run/0.5, rules-result/0.3). The ATP model is now an ordinary model
  file, `models/rules/mtdna-three-class-atp-continuous.rules.json`; the
  legacy `atp` block and exact `thinning` keep working (finding 5).
- **`crn_craft.rules.Model`** (I4): build models from Python with
  `add_reaction(rate, reactants, products)`, as in rebop; a number is a
  mass-action constant, a string the whole propensity, backed by the new
  whole-rule `propensity` of rules-model/0.3 (finding 6).
- **pandas results** (I3): records, rule counts, statistics, paths, trackers
  and event logs are DataFrames; `keep_paths="all"` keeps every replicate and
  `Result.to_xarray()` returns the paths as a Dataset (finding 2).
- **Event logs fit the default budget** (I2): the reported 50-entry mutation
  log for 400 cells of the three-class model is admitted under the Python
  default of 64 MiB, and the `CRN-R020` message names the bytes needed and
  the fix (finding 3).
- **A runnable manual** (I1, I7): every Python block of the mtDNA user manual
  runs on its own and is checked against its printed output in CI; rule
  names are on prepared runs and results (finding 4).
- **Method guidance** (I6): the docs lead with the generic methods;
  `mtdna_direct` is documented as an opt-in fast path with its requirements
  and fallback (finding 1).

### Added

- rules-model/0.3 (I4, I5): a rule gives exactly one of `rate` (per reactant
  tuple) and `propensity` (its whole rate over parameters and observables;
  `CRN-R013` for both or neither, `CRN-R015` before 0.3). A propensity
  applies while each reactant pattern can take a distinct molecule, picks
  molecules uniformly, and fails the replicate with `CRN-R030` at
  `/rules/i/propensity` when negative or not finite. Every method samples
  propensities; the static methods need each reactant type to lower to one
  tuple (`CRN-R020` at `/method` otherwise), `mtdna_direct` falls back to
  Static Direct with `CRN-R051`, and the generated Rust kernels and loops
  refuse them.
- rules-model/0.3 `continuous` variables `{name, initial, derivative,
  lower_bound?, on_bound?}` with `on_bound` `"stop"` or `"clamp"` (I5).
  Rates and propensities may read them; the stop, observables, patterns,
  products and trackers may not (`CRN-R012`, `CRN-R020`). Results list them
  as observable columns after the model's observables.
- Method `hybrid` (rules-run/0.5, `{"kind": "hybrid", "rtol", "atol"}`, I5):
  integrated propensities (Davis 1984; Alfonsi et al. 2005) with the
  Dormand–Prince 5(4) pair, Hairer–Nørsett–Wanner step control and dense
  output; event times, reports and bound crossings located by the Illinois
  method. Sampler `chacha8-u53/rules-approximate-hybrid-dopri54/1`, listed
  as approximate. Its result is `crn-craft.rules-result/0.3`: rules-result/0.2
  plus `method` (with the tolerances) and `continuous` (the column names).
  Only `hybrid` runs continuous variables (`CRN-R020` at `/method` for every
  other method); it refuses ATP models and models that do not lower.
- `models/rules/mtdna-three-class-atp-continuous.rules.json`, the ATP model
  with the continuous variable `ATP` (I5).
- Python `crn_craft.rules.Model` with `add_parameter`, `add_species`,
  `set_initial`, `add_reaction(rate, reactants, products, name=None)`,
  `add_continuous`, `to_dict` and `to_json`; `rules.ensemble` and
  `rules.prepare` accept a `Model` (I4, I5). `method="hybrid"` writes
  `rtol=1e-6` and `atol=1e-9` unless given and selects rules-run/0.5.
- `PreparedEnsemble.rule_names` and `Result.rule_names` (I1);
  `Result.rule_events`, `Result.paths`, `Result.to_xarray()` and
  `event_columns()` without a replicate for every logged event (I3).
- Validation: `validation/check_manual.py` (every manual block, I1),
  `validation/check_builder.py` (18 predeclared z tests against exact means
  and rebop 0.10.0, all passed; [results](validation/builder/RESULTS.md), I4)
  and `validation/check_hybrid.py` (five DKW gates against exact laws and four
  predeclared two-sample tests against exact thinning on the ATP model, all
  passed at 400 and 4,000 replicates per arm;
  [results](validation/hybrid/RESULTS.md), I5). CI runs all three in the
  Python job, normally and under `-O`, and installs `rebop==0.10.0` there.
  `validation/check_installed.py` checks the builder, the pandas results,
  the reported event-log request at the default budget and a small `hybrid`
  run from the installed wheel (I7).
- Examples `examples/mtdna/04_callback.py`, `05_structure.py`,
  `12_builder.py` and `13_continuous_atp.py`; manual chapters on
  continuous variables (10) and on building models in Python (12) (I1, I4,
  I5, I6, I7).

### Changed

- Python results are pandas objects (I3); pandas (`>=2.0,<4`) is a required
  dependency and xarray an optional extra (`crn-craft[xarray]`). See
  **Migration**.
- The native CLI's discovery is `crn-craft.describe/0.12` (I7): its rules
  entry (`dynamic_species`) gains `hybrid_request` and `hybrid_result`, lists
  `hybrid` among the methods and approximate methods and
  `crn-craft.rules-model/0.3` among the accepted models. The core and Python
  `describe()` stay at `describe/0.10`.
- The `CRN-R020` reservation message itemizes replicates × bytes per
  replicate (log entries × bytes per entry, plus trackers), the total and
  `max_output_bytes`; its hint names the smallest `max_output_bytes` that
  admits the request (I2). The reservation and admission checks run after
  lowering, so only the order of diagnostics for requests with several
  errors can change.
- The manual, `docs/mtdna-rules.md`, `describe` and the `rules.ensemble`
  docstring lead with the generic methods; `mtdna_direct` and the generated
  Rust loops are described as opt-in, with what each requires and gains,
  and the performance analysis says which numbers depend on the fast path
  (I6). The manual's chapters 12–18 are now 13–19.
- The rules-model, rules-run and rules-result schemas gain the 0.3, 0.5 and
  0.3 shapes; the descriptions of other fields change in places (I2, I4, I5).

### Fixed

- An event log of 50 mutation events for the three-class model was refused
  with `CRN-R020: observation reservation exceeds budget` above 263 cells
  under the Python default budget (I2, finding 3). Each log entry is now
  bounded by the model's own sizes (the three-class model reserves 721
  bytes per entry instead of 5,088), never above the 0.2.0 bound, so no
  previously admitted request is refused. The 64 MiB default stays.
- The manual's chapter 7 callback used `names` without defining it, and the
  chapter 5 snippet used `result` from an earlier block (I1, finding 4).
  Every block now runs on its own.

### Migration

Python code written for the NumPy results of 0.2.0:

| 0.2.0 | 0.3.0 |
| --- | --- |
| `result.records` was a dict of NumPy arrays | a DataFrame, one row per replicate, indexed by replicate id (`records.index`, name `replicate`); `records["id"]` is gone |
| `records["rule_events"]` (a replicates × rules matrix) | `result.rule_events`, a DataFrame with one column per rule name |
| `statistics["mean"][:, names.index("N")]` | statistics are DataFrames indexed by report time with one column per observable: select by name, `statistics["mean"]["N"]` |
| `event_columns(id)` returned arrays `time`, `rule`, `observables` | a DataFrame indexed by `entry` with `time`, `rule`, `rule_name` and one column per observable; `event_columns()` gives every log, indexed by (`replicate`, `entry`); the old matrix is `event_columns(id)[list(metadata["observables"])].to_numpy()` |
| `tracker_columns(i)` returned arrays with `id` | a DataFrame indexed by replicate id |
| `keep_paths=True` kept one replicate | `keep_paths=True` (or `"all"`) keeps every replicate; write `keep_paths=1` for one |
| `metadata["paths"]` rows | `result.paths`, indexed by (`replicate`, `time`) |
| NumPy arrays | `.to_numpy()` on any frame or column; integer termination codes are `records["termination"].cat.codes` |

- **Silent break:** `termination` is categorical with names, so
  `records["termination"] == rules.TERMINATIONS.index("stopped")` is `False`
  for every replicate under pandas, with no error. Compare with the name,
  `records["termination"] == "stopped"`.
- **New dependency:** pandas is installed with the package. Environments
  that install the wheel with `--no-deps` must install pandas themselves.
- **Contracts:** `crn-craft.rules-model/0.3`, `crn-craft.rules-run/0.5` and
  `crn-craft.rules-result/0.3` are new. Stored rules-model 0.1/0.2 files and
  rules-run 0.1–0.4 requests keep their meaning and replay byte-identically;
  0.1–0.4 requests still return rules-result/0.1 or 0.2. A model cannot
  have both `atp` and `continuous` (`CRN-R015`).
- **Schema:** `rate` is no longer a required property of a rule in the
  rules-model schema, since a 0.3 rule may give `propensity` instead. The
  engine still rejects a 0.1 or 0.2 rule without `rate` (`CRN-E003`), but a
  tool that validates such files only against the schema no longer catches
  it.
- **Discovery:** clients of the native CLI's `describe` must accept
  `crn-craft.describe/0.12` and the new rules entries; core and Python
  discovery are unchanged at 0.10.
- **Rust (`crn-craft-rules`):** `Method` gains `Hybrid { rtol, atol }`,
  `RunVersion` gains `V05` and `ResultVersion` `V03`, so exhaustive matches
  need the new arms. `RulesResult` gains `method` and `continuous`, the
  model gains `continuous`, and a rule's `rate` is now `Option<String>`
  next to the new `propensity: Option<String>`.

## [0.2.0] - 2026-11-04

The first release: the crates `crn-craft`, `crn-craft-rules` and
`crn-craft-cli` on crates.io and the Python package `crn-craft` on PyPI, with
abi3 wheels for CPython 3.10+ on Linux x86_64, Windows x64 and macOS
x86_64/arm64 and a source distribution. The Python bindings, the diffsol
integration and the job worker stay source-only workspaces. The development
iterations that make up this release follow.

### Highlights

- Exact SSA: legacy checked Direct and dependency-cached Direct archives, and
  `direct`, `cached_direct`, `direct_cr`, `sorting_direct` and `rssa_cr` with
  inverse or Ziggurat waits (`crn-craft.ssa-run/0.3`), where `fast`, emulating
  JumpProcesses.jl, is the default and `fast: false` the checked policy, plus
  Gibson–Bruck next reaction (`crn-craft.ssa-run/0.4`, checked policy).
- Sparse finite state projection, explicitly approximate Poisson leaping,
  network analysis with conservation laws and cone enumeration.
- Experimental rules engine for dynamic, attributed species (native CLI and
  Python `crn_craft.rules`), with exact-law gates for mtDNA and aggregation
  models: parallel ensembles, event trackers and callbacks, Static Direct,
  next reaction, a specialized fixed-population mtDNA sampler, approximate tau
  and binomial steps, ATP-coupled thinning and generated Rust kernels.
- Python bindings with prepared simulations, reusable parameter templates,
  trajectory diagnostics and strict SBML/BioNetGen import subsets; optional
  diffsol BDF with forward sensitivities; fcmaes job applications.
- Optimization tutorials C1–C4 and measured comparisons with GillesPy2 and
  Catalyst/JumpProcesses.
- Packaging: `python-release.yml` builds and tests every wheel and the source
  distribution with the installed-package acceptance and publishes a `v*` tag
  to PyPI through Trusted Publishing; `publish-crates.yml` verifies the three
  crates from their own archives and publishes them in dependency order.
  `scripts/package_version.py` and `scripts/check_release.py` check versions,
  crate metadata and lockfiles. The manual `wheels.yml` workflow is replaced.
- Generated Rust event loops for Static Direct rules models (Rust only), and
  user guides for mtDNA mutant accumulation: a user manual, an optimization
  tutorial with fcmaes and a performance analysis, with runnable examples.
- Archives record `cargo_lock_sha256` from a build-script hash of the lockfile
  (the packaged crate's own, or the checkout's root one) instead of
  `include_bytes!` of a path outside the crate, which no packaged crate could
  build. Checkout builds record the same hash as before; see
  `docs/archive-contract.md`.

### Generated rules loops, API documentation and user guides

#### API documentation

- Every public item of `crn-craft` and `crn-craft-rules` is documented, with
  crate landing pages, module docs and doc examples for the main entry
  points; both crates warn on missing docs. Generated JSON schemas gain the
  same text as `description` entries; their shapes are unchanged.

#### Release fixes

- The PyPI description says correctly that the rules engine ships in the
  wheel as `crn_craft.rules`; its command-line tools are in the native CLI.
- The mtDNA manual explains that the wheel and `crn-craft-cli` both install a
  `crn-craft` command, and that only the native one has the rules commands.
- `validation/check_installed.py` checks the installed rules engine against
  the immigration-death law and across thread counts.
- The wheel and crate packaging workflows also run on pull requests that
  change crate sources.

#### Added

- mtDNA documentation:
  - `docs/mtdna-user-manual.md`: every application scenario, from takeover
    statistics and trackers to event logs, callbacks, the clone and ATP
    models, sweeps, the CLI and Rust.
  - `docs/mtdna-optimization-tutorial.md`: fitting `mu` and `sm` to
    heteroplasmy distributions with fcmaes, covering noise, common random
    numbers, staged refinement, held-out checks and parallel evaluation.
  - `docs/mtdna-performance-analysis.md`: methods, threads, copy number,
    observation, interfaces, other models, comparisons and study sizing.
  - Runnable scripts in `examples/mtdna/`, with timings in
    `validation/mtdna/user-scenarios-timing.json`.

- Generated rules event loops (Rust only): `generate_rules_loop` emits the
  whole Static Direct event for a lowered model with constant or vacancy
  rates and sum projections, and `execute_with_rules_loop` runs it through
  the new `RulesLoop` trait and `LoopHost`. Results are byte-identical to
  `execute` for every Static Direct request on the same model bytes. On the
  128-cell mtDNA probe it was 2.3× faster than the interpreter under
  Ziggurat waits and sparse trackers and within 1.36× of `mtdna_direct`.
  New example `generate_rules_loop`, tests with ten checked-in loops and
  `validation/check_generated_loop.py`. See
  `docs/decisions/generated-rules-loop-2026-11-03.md`.

#### Changed

- Comparison documents state that they were measured on development builds
  of 2 November, before the 0.2.0 release, and name the engine changes since.
  Wording that predates the release is corrected: `fast` is the default of
  `ssa-run/0.3`, the legacy `simulate` commands are labeled checked rather
  than default, and the status lines no longer say nothing was published.
  The GillesPy2 figure's legend is regenerated from the same report.
- Generated rules loops emit every stop predicate, not only the guarded
  fraction form, with the bytecode's semantics. An undefined value still
  reaches the interpreter's diagnostic. With the stop
  `N > 0 && mutants / N >= 0.9`, the mtDNA probe's loop went from 90 to
  53 ns per event. Existing loops must be regenerated, because the emitted
  source, and so the fingerprint, changes.
- Static Direct finds the smallest positive rate while summing in networks
  of at least 32 channels instead of testing every rate in a second pass.
  Results are byte-identical; the 96- and 512-channel probe networks ran
  1.25× and 1.34× faster. `validation/probe_structural_rules.py` gains the
  512-channel workload.

#### Validation

- A compact, table-driven loop layout for densely coupled networks above
  1 MiB replayed byte for byte but reached only 1.15× over the interpreter
  on a 256-channel network (criterion 1.25×), and was not adopted. Fusing the
  minimum into unrolled loops slowed them down. Both are recorded in
  `validation/mtdna/generated-loop-followups.json`, with the compact patch
  under `validation/mtdna/followup-attempts/`.
- Recorded a loop of structural changes meant to close the gap between
  generic Static Direct and `mtdna_direct`: inline rate factors, a fused
  total and resolution check, exact incremental sum projections and a
  grouped evaluator. None met its declared criterion, so samplers,
  identities and contracts are unchanged. The probe is
  `validation/probe_structural_rules.py`; the results and attempt patches
  are under `validation/mtdna/`. See
  `docs/decisions/generic-rules-structural-2026-11-03.md`.

### mtDNA ensembles and faster generic rules

#### Changed: documentation for both engines

- `docs/architecture.md` rewritten for the fixed-network and rules engines; discovery versions, method lists, diagnostics (`CRN-E067`, `CRN-R031`, `CRN-R051`) and status lines updated across README, AGENTS.md and docs/.
- Fixed: `rules.ensemble` with trackers but no method raised `KeyError`.

#### Changed: faster generic rules simulation (S1–S6)

- Static Direct, next reaction, ATP thinning and the leap methods cache rule rates and shared vacancy bases, recompute only the channels and observables an event affects, defer report-only observables, keep the live-instance count incrementally and evaluate the stop and predicates from compiled bytecode. Existing requests return byte-identical results.
- `rules-run/0.4` adds two opt-ins on `static_direct`: `waiting_time: "ziggurat"` and `sparse_trackers: true`. Each has its own sampler identity; the result stays `rules-result/0.2`. If no tracker is eligible, `sparse_trackers` reports the default identity and `CRN-R051`.
- `generate_rules_kernel` emits a Rust kernel for one closed model with constant or vacancy rates. `execute_with_rules_kernel` runs it under the Static Direct scheduler with byte-identical results. It refuses kernels generated for other model bytes or by another generator version, because the fingerprint covers the emitted source. Rust only; it is not available from Python.
- [docs/developer/specialized-kernels.md](docs/developer/specialized-kernels.md): when a model-specific kernel is worth it, and the review checklist. Review log: [docs/campaign/fast-generic-rules-review-log-2026-11-03.md](docs/campaign/fast-generic-rules-review-log-2026-11-03.md).

#### Added: mtDNA ensembles, event observation and alternative rules methods (A0–A6)

- Three-class mtDNA fixtures (`models/rules/mtdna-three-class*.rules.json`) with independent CME gates, and a usage guide in [docs/mtdna-rules.md](docs/reference/methods.md).
- `crn_craft.rules`: prepared parallel rules ensembles from Python with read-only NumPy record columns, cooperative cancellation, budgets, `bind_parameters` candidates, live and batch event callbacks, trackers (crossings, episodes, extrema, integrals, first passage) and a bounded event log. The Rust `EventObserver` interface exposes the same committed events.
- Rules methods: `static_direct`, `mtdna_direct` (exact grouped Direct for the fixed three-class model, with an explained Static Direct fallback, `CRN-R051`), `next_reaction` (Gibson–Bruck), approximate `tau` and `binomial`, and `thinning` for the ATP-coupled model (`rules-model/0.2` `atp` block).
- Contracts: `rules-run/0.2` (method, trackers, event log) and `0.3` (adds `mtdna_direct`) answer with `rules-result/0.2`; `rules-model/0.2` adds `atp`. `rules-run/0.1`, `rules-model/0.1` and the tree method keep their meaning and result bytes, and reject the new fields even when empty or null. Network `ssa-run/0.4` is 0.3 plus the `next_reaction` aggregator (checked policy and inverse waits only) and answers with `ssa-result/0.4`.
- Discovery: core and Python `describe/0.10`, native CLI `describe/0.11`, with the 0.4 request default and the rules methods.
- Migration: stored requests of earlier versions are unchanged. `crn.ssa_spec(aggregator="next_reaction")` writes 0.4 with `fast=False`; other aggregators still get 0.3. A present `method`, `event_log`, `trackers` or `atp` must hold a value; `null` is rejected.
- Review log: [docs/campaign/mtdna-a0-a6-review-log-2026-11-03.md](docs/campaign/mtdna-a0-a6-review-log-2026-11-03.md).

### Alternative exact SSA methods and the Julia-gap campaign (`0.2.0-dev.1`)

#### Changed: `fast` is the default (`crn-craft.ssa-run/0.3`)

- New request version `crn-craft.ssa-run/0.3` with the same fields as 0.2; `method.fast` defaults to `true`. It answers with `crn-craft.ssa-result/0.3`, which always states `method.fast`. Set `"fast": false` for the checked exact policy (ChaCha8 words, lost-increment and 53-bit resolution checks, stop polls before every random word). `fast` must be a boolean; `null` is rejected.
- `crn.ssa_spec` writes 0.3 requests and now defaults to `fast=True`; pass `fast=False` for the checked policy. Non-boolean values raise `TypeError`.
- Migration: stored `ssa-run/0.1` and `0.2` requests keep their meaning and return the same bytes as before (0.1 rejects `fast`, 0.2 keeps it off unless set). Python callers that relied on the old default get different (equally exact) paths unless they pass `fast=False`; the checked replay evidence scripts now pass it explicitly. With the same seed, a 0.3 request with `fast` on reproduces a 0.2 request with `fast: true`, and a 0.3 request with `fast: false` reproduces a 0.1 request; only the schema strings, `method.fast` and `run_sha256` differ.
- Discovery: core and Python `describe/0.8`, native CLI `describe/0.9`; `alternative_exact_ssa.fast` lists the default per request version.

#### Added: simulator optimization tutorials (contributed by Astra)

- Four lessons in [tutorials/optimization](tutorials/optimization/README.md) with native bindings, independent moment, BDF, generator and finite-state checks, disjoint validation and bounded smoke and study presets. SSA runs use the default `fast` policy; C1's `--include-checked` adds a checked arm and every row records policy, sampler and request schema.
- Review fixes: C3's cross-backend control uses its own seeds instead of the training seed that selected the design, a horizon whose spectral grid contains the 20-unit target period, and per-path oscillatory fractions; C1 records the training loss of the true rates and whether a fit stayed at its truth-derived start; C2 reports local condition numbers and a terminal-product twin instead of a dimension-bound rank, and treats failed native solves as undefined points; C4 reports each kernel's exact-law optimum. Options a chapter does not use are rejected, summaries carry a run state, and `results/verified.json` is written by `record.py` from complete runs. The C3 reference (fcmaes-rust `crn_reference`) takes the initial state from the request and rejects unknown fields.

#### Added: dynamic, attributed species (experimental rules engine, K0/K1)

- New crate `crn-craft-rules` and CLI commands `rules-check` and `rules`: species types with numeric attributes, instances created and removed on the fly, rule schemata over zero to two reactant patterns with product-form propensities, observables (`sum`, `distinct`, `max`, `min`), `new_id()` clones, random product attributes and stop conditions. Contracts `crn-craft.rules-model/0.1`, `rules-check/0.1`, `rules-run/0.1`, `rules-result/0.1`; the native CLI's discovery moves to `describe/0.8` (core and Python stay at 0.7). Reference: `docs/rules-language.md`.
- K1 gates (`validation/check_rules.py`, CI job `rules`): 30 exact-law comparisons over 100,000 replicates per fixture pass (largest distance 0.0034 against a bound of 0.0074), including Kowald's fixed-population mtDNA model and constant and multiplicative aggregation; all six wrong-law power checks reject. After an independent review, identical-pattern pairs use exact pair trees (sampler `chacha8-u53/rules-direct/2`), statistics stream in replicate order with admission limits, and overflows and undefined conditions fail instead of passing silently; the gates were rerun unchanged.

#### Added: reusable parameter bindings and generated kernels (imported, by Astra)

- `parameters::ParameterTemplate` (Rust) and `crn.prepare_parameters` (Python) compile a model's topology once and bind parameter vectors or exact name maps per candidate; each binding keeps byte snapshots for replay. Optional `codegen::mass_action_source` / `crn.mass_action_kernel_source` emit a Rust propensity kernel for `ssa::execute_with_kernel`, guarded by `CompiledNetwork::topology_sha256`. Results are byte-identical to fresh preparation. See `docs/reusable-parameters.md` and the optimization comparison with rebop.
- Review fixes: generated kernels fall back to the new `CompiledNetwork::propensity_in_scheduler_state` instead of the state-scanning `propensity` (a 1,500-reaction review model went from about 40 s to 4.2 s with `direct`); ordinary preparation again checks admission before compiling the dependency graph (`CRN-E060` before `CRN-E040`, as before the import); binding mismatches are `CRN-E014` with missing and unknown names, invalid Python seeds `CRN-E020`; Python `bind` rejects sets and turns float overflow into `CrnError`.

#### Measured: fast mode versus Julia at one and eight threads

- `docs/comparison-julia-8-threads.md`: same-host measurement of the ten `fast` configurations against five JumpProcesses 10.0.1 methods on W1–W7, original and 256-path batches, at one and eight workers (2,240 timed observations; 6,514 terminal-marginal checks passed). Geometric mean of best fast / best Julia: 0.69x (original) and 1.04x (256 paths) at eight workers; 1.15x and 1.12x at one worker (derived on import from the same observations), replacing the earlier serial projection of 1.02x. The harness and raw evidence were not part of the import; all summary statistics were recomputed from the reported observations.

#### Added: the `fast` switch (`crn-craft.ssa-run/0.2`)

- `method.fast` (default `false`) emulates JumpProcesses.jl: Xoshiro256++ words per replicate, running totals without lost-increment or 53-bit resolution checks, and stop polls every 256 event-loop iterations. New methods run 1.09–4.3x faster with it; it passes its own 210-comparison exact-law gate, now also in CI.
- `ssa-run/0.2` and `ssa-result/0.2`; 0.1 requests are still accepted, reject `fast`, and return byte-identical results. Discovery moves to `describe/0.7`. Python: `crn.ssa_spec(..., fast=True)`.
- Benchmarks time CRN-craft with `fast` and report the checked default alongside: the GillesPy2 comparison was rerun (fast cached Direct 1.5–8.2x and the best fast method 2.9–9.2x faster than GillesPy2's C++ solver on W1–W4); the Julia comparison gained a projected `fast` table (geometric mean 1.02x).

#### Imported: ten further Julia-gap iterations (C01–C10, by Astra)

- Kept C05 (lower-bound reuse), C06 (shared exact custom-law ranges) and C09 (compiled elementary mass-action kernels); same-host geometric-mean gap to Julia 1.54x to 1.44x. Evidence in `validation/julia-gap10/`.

#### Added (imported acceleration patch)

- `crn-craft.ssa-run/0.1` and `crn-craft.ssa-result/0.1` with `direct`, `cached_direct`, `direct_cr`, `sorting_direct` and `rssa_cr` aggregators, inverse or Ziggurat (Julia 1.13.3 tables, MIT) waits, and the `ssa` command in both CLIs; discovery `describe/0.6` lists them under `alternative_exact_ssa`.
- Reusable prepared handles in Python: `crn.prepare`, `crn.prepare_ssa`, `crn.ssa_spec`, `crn.simulate_ssa`.
- `docs/comparison-catalyst-jumpprocesses.md` on seven workloads, with the evidence in `validation/ssa-acceleration/`.

#### Performance (declared in docs/decisions/julia-gap-2026-11-02.md)

- Kept: ChaCha8 AVX2 dispatch (A02), exact Hill-rate memo by regulator count (A03, W3 about 2x on every method, legacy included), cached composition envelope (A05), sums-only lazily checked rate tree (A06), and one word for composition member and acceptance (A08; DirectCR and RSSACR sampler version 2, 210/210 exact-law checks).
- Rejected and reverted with evidence in `validation/julia-gap/`: A01 (poll per loop), A04 (redundant RSSACR evaluation), A07 (additions-only ordered sums), A09 (batched tree rebuild), A10 (bucket buffer policy).
- DirectCR, SortingDirect and RSSACR 1.07–2.4x faster than the import, cached_direct 1.01–2.05x; projected gap to JumpProcesses 1.11–1.83x (geometric mean 1.46x, from 2.02x measured). Legacy Direct and cached results are byte-identical.

#### Fixed

- SortingDirect no longer fails a replicate when its ordered scan sum rounds one ulp below the tree total; the threshold is redrawn.
- The alternative-SSA output budget is applied once, to the `ssa-result` JSON, instead of after a legacy archive allowance.
- `python -m crn_craft ssa` exits 1 for rejected or incomplete runs and reports diagnostics like the native CLI; `prepare`/`prepare_ssa` convert non-JSON native errors to `CrnError`.
- The native CLI `--version` milestone matches `describe`; the notices no longer point to a file that does not exist here.

### Campaign review and performance iterations P11–P20 (`0.2.0-dev.1`)

#### Performance (declared in docs/campaign/performance-p11-p20.md)

- P11: Direct selects the channel by binary search over the prefix sums recorded during the strict sum.
- P12: `simulate-cached` resumes the strict sums at the lowest changed channel (1.59x on the sparse 66-reaction network).
- P14: one scheduler poll per event; P16: per-worker buffers reused across replicates.
- P17, P18: FSP skips exact-zero rows, then stores the generator by column and fuses the series accumulation (W8b 2.34x against P10, bitwise identical probabilities).
- P19: tau leaping draws leap means above 16 with Hörmann's PTRS; the algorithm identifier becomes `/0.3` (W9 312x).
- Rejected and reverted with evidence: P13 (skip bitwise-unchanged rates) and P20 (single archive serialization). P15 (flat save buffers) gave no speedup and is kept as the memory-accounting fix.
- Final source: `simulate` 1.4–2.0x faster than 5a07334 on the frozen workloads, `simulate-cached` 2.1–3.3x faster than `simulate` on the 12- and sparse 66-reaction networks; all SSA digests unchanged.

#### Fixed

- A negative count from firing is reported as `CRN-E043`, not as a population-limit stop.
- Saved states use one flat buffer per path, so the published memory reservation is an upper bound (it was exceeded for many save points).
- FSP enforces `max_output_bytes` on the exact serialized size (`CRN-E070`) and sums the omitted series weight explicitly.
- Tau leaping caps leap means at 10^7, uses its own random-stream domain, accepts `--cancel-file`, and its CGP factors are tested.
- `sampled_first_passage` reports only grid-supported bounds; `oscillation` needs 16 samples after burn-in and handles constant series.
- Importers reject BioNetGen fixed species, missing SBML stoichiometry or units, `fast` reactions, identifier collisions and pathological literals within one second (`CRN-E090`).

#### Added

- `docs/comparison-gillespy2.md` and `validation/compare_gillespy2.py`: CRN-craft against GillesPy2 1.8.3 on W1–W4 (`simulate-cached` 1.1–3.3x faster than its C++ solver, 43–126x faster than its NumPy solver), with equivalence checks against each other and exact laws.
- README banner and an index linking every Markdown document.
- Python: Ctrl-C cancels native calls; `cancel_file=` for `simulate`, `fsp` and `tau`; `CrnError` with parsed diagnostics; `__version__`; Python CLI `--version`, `--cancel-file` for `fsp`/`tau` and native-CLI output formatting.
- `docs/tutorial.md` with screenshots and figures generated by `examples/tutorial/make_assets.py` and checked by `validation/check_tutorial.py`; `docs/architecture.md`; `docs/technical-report.md`.
- CI job building the wheel and running the Python, importer, tutorial and installed-package checkers normally and under `-O`.
- Two mutation-gate mutants for the lost-increment checks of the prefix-sum and resumed-sum passes (45 in total).
- `validation/benchmark_iterations.py` (paired iteration timings) and `validation/compare_tau_samplers.py`.

### Iteration 4 / M2 (`0.1.0-dev.4`)

#### Added

- Implement Direct SSA for existing count propensities, exact save-time boundaries and absorbing states.
- Pin ChaCha8 streams and owned uniform/wait/channel mappings; reject unresolved dynamic ranges and clock stagnation.
- Add bounded ordered parallel ensembles, reproducible mean/sample variance and mean SE.
- Enforce event/population/deadline/output/workspace limits and cooperative API/file cancellation; retain every replicate's accounting and withhold partial-ensemble statistics.
- Emit result 0.2 and checksummed archive 0.1; add `simulate`, `verify`, generated schemas and migration notes. Preserve result-v1 and existing inputs/analysis/export.
- Add the predeclared 300,000-path analytic campaign, independent scalar RNG and trajectory oracles, archive-corruption tests and nine new source mutants.
- Preserve all three iteration-3 review regressions and the 17-mutant baseline. No FSP or comparative performance claim.
- Review tests for lost positive increments and underflowed waits at the sampler boundary, retained-trajectory IDs, existing and live cancel files, tampered partial-evidence archives and the archive byte budget, and CLI `simulate`/`verify` exit codes. Eight probe mutants had passed every delivered test.
- `validation/check_cme.py`: four 100,000-path fixtures with second-order, Hill and Michaelis–Menten channels against exact master-equation laws (12 DKW tests, family alpha 0.001, declared in `docs/decisions/iteration-04-review-cme.md`). It runs in CI normally and under `-O`.
- Nine review mutants in the mutation gate, now 35.

#### Fixed

- `--cancel-file` no longer slows simulation about tenfold, and a wall-time limit no longer doubles the cost per event. Every poll used to stat the file, which costs about a microsecond against roughly 100 ns per event for small models, and read the clock. A per-worker poller now reads the cancellation flag at every poll and the wall clock and cancel file at every 64th poll, the file at most once per millisecond. A found file cancels all workers, and a worker keeps an observed stop. Numerical results are unchanged.

### Iteration 3 / M1b (`0.1.0-dev.3`)

#### Added

- Exact nonnegative conservation-cone rays with deterministic work/ray caps, checked i128 arithmetic and explicit unavailable statuses.
- Effective initial-class bounds that resolve the reviewed mixed-sign-basis gap when cone enumeration completes.
- Reaction complexes, linkage/strong/terminal classes, weak reversibility and structural deficiency, with iterative graph walks.
- GillesPy2 1.8.3 elementary mass-action Python export, explicit homodimer conversion, collision-free aliases and unsupported-feature diagnostics.
- Independent support-enumeration/reachability oracle for 300 seeded networks, real target propensity/SSA-smoke checks and seven additional source mutants.
- Tests and mutants for gcd reduction of combined cone rays, a caller ray cap below the number of initial orthant rays, and linkage classes joined only through converging edges, which three probe mutants had passed; the structure oracle gains the `primitive_combination` model.

#### Changed

- Analysis advances to 0.2; `analyze-v1` preserves 0.1. Discovery advances to 0.3; export starts at 0.1. Model/run/check/result/state schemas remain unchanged.
- W001 suppression uses exact cone bounds when available and retains sound basis bounds on unavailable outcomes.
- CI covers structure/oracle checks under normal Python and `-O`, 17 mutants after a passing baseline, and optional pinned reference validation.

#### Limits

- Cone enumeration can grow exponentially; size alone does not ensure completion. No partial cone is labelled complete.
- Export supports mass-action reactant order at most two, no population safety limits and exactly representable initial counts up to 2^53. It is for reference SSA, not target ODE semantics or CRN-craft budget/range equivalence.
- Direct SSA and all CRN-craft simulation remain M2 or later.

### Iteration 2 / M1a (`0.1.0-dev.2`)

#### Added

- Immutable compiled networks, sparse stoichiometry, reactant gates and propensity dependency graphs.
- Checked mass-action, Hill activation/repression and Michaelis–Menten evaluation using pinned pure-Rust libm 0.2.15; atomic i64 reaction updates.
- `analyze MODEL [STATE]`, new state/analysis 0.1 schemas, exact checked small-network conservation with explicit cap/overflow status and initial-class bounds.
- Independent 200-network Fraction/Decimal oracle, source mutation tests, numerical edge/atomicity regressions, documentation and retained evidence.
- Tests for the `log1p` Hill path near x = k, for weight division in conservation bounds and for binomial symmetry at high reactant orders, which three probe mutants had passed.

#### Changed

- Discovery is `crn-craft.describe/0.2` and advertises implemented rate evaluation; model/run/check/result 0.1 contracts are unchanged.
- Analyzer growth warnings are suppressed only by proven initial-class bounds. Structural `check` semantics are unchanged.
- CI includes the independent network oracle normally and under `-O`, source mutation checks and network tests in the LF checkout job.
- The mutation check runs the unmutated suite first and requires it to pass, then runs seven mutants.

#### Limitations

- No scheduler, RNG, SSA/FSP/ODE, linkage classes, expression AST, exporters or ecosystem integrations yet.
- Conservation uses checked i128 within 64 species / 256 reactions; its nonnegative basis heuristic is not a complete bound solver.
- f64 propensity evaluation is tested against declared tolerances, not certified correctly rounded or cross-platform identical.

### Iteration 1 / M0 (`0.1.0-dev.1`)

#### Added

- M0 Rust workspace with strict model/run contracts and reserved result envelope.
- JSON duplicate-key, unknown-field, domain, identity, budget and truncation checks.
- Structured `describe` and `check` CLI commands with explicit unavailable simulation status.
- Generated schemas, complete examples, negative fixtures and regression/acceptance suites.
- Local validation evidence, CI configuration, revised plan and agent/release documentation.
- Tests for unsupported run versions, methods and aggregators, and for both sides of the JSON nesting limit.
- Tests for both sides of the population-limit, FSP-bound and minimum-output-budget rules, which three probe mutants had passed.
- A CI job that checks out the repository with `core.autocrlf=true` and runs the contract suite on it.

#### Changed

- CI cancels superseded runs and runs the dependency gate once, normally and under Python `-O`, comparing the two reports.
- `SOURCE_MANIFEST.json` from the delivery archive is not tracked; git history identifies the files.

#### Fixed

- Decimal literals parse to the correctly rounded double (serde_json `float_roundtrip`). The default parser read about a quarter of random literals one ulp away, including shortest round-trip forms such as `3.983236103458967e-14`.
- Text files keep LF line endings in every checkout (`.gitattributes`), so exact-byte model hashes hold under Git for Windows' `core.autocrlf=true`.
- The nesting-limit hint states the rule the parser applies: depth at most 48, with the root at depth 0.

#### Limitations

- No propensity evaluator, network analyzer, SSA, FSP, ODE, bindings, importers or ecosystem worker yet.
- No simulator correctness, throughput or biological validation is claimed.

### 0.2.0-dev.1 campaign

- Sparse reachable FSP with escaping sink, stable split uniformization and separate error accounting.
- Exact dependency-cached Direct with original ordered streams/results; external cancellation checkpoint.
- Isolated Python ABI3 package, trajectory diagnostics and strict SBML/BioNetGen import subsets.
- Native fcmaes job applications, fixed/disjoint seed accounting and actual shared SDK/runner acceptance.
- Optional diffsol BDF, analytic Jacobians/forward sensitivities and global-to-SQP fitting.
- Experimental non-negative Poisson leaping with explicit approximate request/result schemas.
- Ten performance experiments and same-host reference/quality evidence; no package publishing.

[Unreleased]: https://github.com/dietmarwo/CRN-craft/compare/v0.10.1...HEAD
[0.10.1]: https://github.com/dietmarwo/CRN-craft/compare/v0.10.0...v0.10.1
[0.10.0]: https://github.com/dietmarwo/CRN-craft/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/dietmarwo/CRN-craft/compare/v0.8.1...v0.9.0
[0.8.1]: https://github.com/dietmarwo/CRN-craft/compare/v0.8.0...v0.8.1
[0.8.0]: https://github.com/dietmarwo/CRN-craft/compare/v0.7.1...v0.8.0
[0.7.1]: https://github.com/dietmarwo/CRN-craft/compare/v0.7.0...v0.7.1
[0.7.0]: https://github.com/dietmarwo/CRN-craft/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/dietmarwo/CRN-craft/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/dietmarwo/CRN-craft/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/dietmarwo/CRN-craft/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/dietmarwo/CRN-craft/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/dietmarwo/CRN-craft/releases/tag/v0.2.0
