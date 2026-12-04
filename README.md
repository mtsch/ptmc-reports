# PTMC review reports

Review of `ParallelTemperingMonteCarlo.jl`: PR 82 merged with draft PR 88 (feature/tools).

- `report/ptmc_review.pdf`: compiled report covering correctness, equilibration times and performance.
  Build it with `latexmk -pdf ptmc_review.tex` inside `report/`. Needs pgfplots.
- `scripts/t/distribution_tests.jl`: proposed distribution tests.
- `scripts/eq/`: equilibration experiments and analysis (see the report's appendix).
- `scripts/perf/`: performance benchmarks and prototypes.

Run the scripts with `julia -t 4 --project=<path to ParallelTemperingMonteCarlo.jl>` from inside their own directory.
