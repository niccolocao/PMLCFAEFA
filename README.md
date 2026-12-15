# PMLCFAEFA: Julia algorithms behind an R interface

This draft converts the three provided Julia modules into a package that can be
called **from R without installing Julia on the end user's machine**. The
Julia source code is maintained in `julia/source/`; the preparation script adapts the
module import paths and adds a restart limit to the generated compilation copy.

**Status: experimental. Version 0.1.8 calls the compiled Julia model in the R process. A native crash can terminate R or RStudio, and numerical equivalence with the original Julia implementation is not yet validated.** The original
algorithms contain a large number of model branches. The initial build targets
64-bit Linux; Windows and macOS would need separate compiled distributions
and testing. Do not publish or rely on this package for statistical results
until numerical equivalence has been checked against the Julia originals.

## Repository structure

- `julia/source/*.jl`: Julia model sources, including the EM diagnostics changes
- `julia/PMLRBridge/src/PMLRBridge.jl`: C-callable Julia wrapper
- `scripts/prepare.jl`: copies the source into the Julia package, adapts module imports, and instantiates locked dependencies
- `scripts/build.jl`: compiles the Julia project to a relocatable library bundle
- `Rpkg`: R package with a registered `.Call` native interface
- `.github/workflows/build-linux.yml`: manual or tag-triggered Linux bundle build

## Building (on a Linux developer or CI machine)

Install **Julia 1.11.4**, **R**, a C compiler, and a usable compiler toolchain
first. Then execute from the repository root:

```bash
./scripts/build-linux.sh
R CMD INSTALL PMLCFAEFA_0.1.8.tar.gz
Rscript scripts/smoke.R
```

The first command installs Julia package dependencies, compiles the library
using PackageCompiler, and builds an R source tarball that **includes** the
Julia runtime. It may require substantial time, disk, and memory.

## Installation for an R user without Julia

Transfer `PMLCFAEFA_0.1.8.tar.gz`, generated above or downloaded from the
GitHub Actions build artifacts, to a compatible **64-bit Linux** machine.
Install it using:

```r
install.packages("PMLCFAEFA_0.1.8.tar.gz", repos = NULL, type = "source")
library(PMLCFAEFA)
PMLR_status()
```

The user does **not** need a separate Julia installation. Because this first
package release is installed from an R source archive and has a C extension,
the target machine still needs an R-compatible C toolchain. A future Linux
binary build would eliminate that requirement as well. The Julia runtime is
bundled, not eliminated.

## Example R call

```r
library(PMLCFAEFA)
set.seed(123)
X <- matrix(sample(1:4, 60 * 6, replace = TRUE), 60, 6)
ics <- cbind(intercept = 1, x1 = rnorm(60))

fit <- PMLcfaefa(
  X = X, q = 2, K = 2, c = 4, ics = ics,
  tol = 1e-6, maxit = 100, maxNumRestart = 3,
  replix = 3, fixthrehsolds = 0, latentmeans = 1,
  verbose = TRUE
)
print(fit)
head(fit$raw)
```

This is an **API illustration**, not a validated example. The original
optimizer may fail to converge on random toy responses. The R function
returns the original flattened numeric result in `fit$raw`, plus a
`status_code` and a `restart_count` taken from the last two values.
Parameter extraction should be implemented only after each model branch has
been checked for consistent output indexing.

## Build through GitHub Actions

The repository lives at https://github.com/niccolocao/PMLCFAEFA and retains
its existing GPL license. Use **Actions → Build Julia library and R package
(Linux) → Run workflow**. After a successful run, download the
`PMLCFAEFA-linux-r-package` artifact and install the bundled R archive on a
compatible 64-bit Linux system. The bundle includes the Julia runtime and
does not require a separate Julia installation.

## Design limitations

- The R interface supports the main `PMLcfaefa` function, not every export from
  the three Julia modules.
- Custom `parametr` initialization is supported for `latentmeans = 1, fixthrehsolds = 0` only.
- Model calls run inside the current R process. A native crash can terminate R or RStudio.
- The bundled Julia runtime initializes once per R session.
- The bridge returns the raw flat vector; validated statistical post-processing
  is a separate step.
- Installation via GitHub source with `remotes::install_github()` **alone**
  does not work because the Julia bundle is generated during CI and excluded
  from version control. Install a built archive instead.
- Separate platform-specific builds are required for Windows, macOS and
  different processor architectures. Linux binary compatibility also depends
  on system-level libraries and build environment.
- Some original simulation helpers contain hardcoded absolute paths. The
  current bridge does not expose these helpers.

## Upstream code modifications during preparation

`PMLCFAEFA.jl` is preserved verbatim under `julia/source/`. The generated
module changes `using MixCFAEFA, Sgr, ...` to relative imports and replaces
`while code_error == 0.0` with an iteration-limited condition. When the
maximum restart count is reached without a nonzero status, a Julia exception
is returned to R instead of a potentially infinite loop.

## References

- PackageCompiler libraries: https://julialang.github.io/PackageCompiler.jl/stable/libs.html
- PackageCompiler API: https://julialang.github.io/PackageCompiler.jl/stable/refs.html
- Writing R Extensions: https://cran.r-project.org/doc/manuals/r-release/R-exts.html
## EM iteration diagnostics

`PMLcfaefa(..., verbose = TRUE)` enables iteration messages. The default
is `verbose = FALSE`. Each EM iteration reports the composite
log-likelihood (`logCL`), the actual stopping metric (`delta_stop`),
its absolute counterpart (`delta_abs`), the Aitken metric
(`delta_aitken`), tolerance and whether the objective increased.
The default `latentmeans = 1, fixthrehsolds = 0` branch stops on
absolute `abs(logCL_current - logCL_previous)`, while other branches
also consider relative and Aitken differences. The source replaces
obsolete Optim `f_tol` and `outer_f_tol` settings with supported
`f_reltol` and `outer_f_reltol` options to suppress repeated warnings.

The native interface has changed. Rebuild and reinstall version 0.1.8;
older compiled libraries cannot be used with the updated R interface.

## Optional ordinal pair probability caching (version 0.1.6)

With `latentmeans = 1` and `fixthrehsolds = 0`, use `fast = TRUE` to
calculate the bivariate probabilities once for each observed category
combination in the M-step objective. The original observation order in
the objective and the original analytical gradient are **preserved**.
The default `fast = FALSE` retains the unmodified objective evaluation.

The earlier implementation aggregated the analytical gradient and could
change the limited-memory optimizer's trajectory despite algebraic
equivalence. This has been removed. Tests with the same Julia starting
parameters confirmed zero objective difference, zero gradient difference,
and identical model parameters across three EM iterations in the tested
synthetic configuration. Full empirical BFI-42 equivalence and end-to-end
speedups have not been established.

Set `verbose = TRUE` to see `PML restart` followed by every EM iteration,
including `iter=0` (initial observed composite log-likelihood), `logCL`
(which should not decrease), `negLogCL` (which should not increase),
iteration changes and elapsed M-step time. Convergence is checked against
the actual preceding likelihood, never an arbitrary fixed value.

Example:

```r
fit <- PMLCFAEFA::PMLcfaefa(
  X, q = 5L, K = 1L, c = 5L,
  ics = cbind(1, scale(age)),
  L_str = L_str,
  latentmeans = 1, fixthrehsolds = 0,
  fast = TRUE, verbose = TRUE
)
```

## Verbose initializations (version 0.1.6)

When `verbose = TRUE`, the Julia implementation reports each of the
`replix` random initializations inside every restart. The console shows
`initialization=i/replix`, the start and end of the preliminary E-step
and M-step, optimizer evaluations, elapsed times, and the composite
log-likelihood used to select the starting point. The optimizer's own
iteration trace is enabled, without changing its objective or gradient.
Only after these preliminary steps does `EM iter=0` appear.

With 42 items, the first initialization can be slow. When the initial E-step
is in progress, no EM iteration has completed yet. `fast = TRUE` does not
skip these initializations. The output can be long with
`verbose = TRUE`.

## Reproducible initialization (version 0.1.7)

Use `seed = 123L` to set Julia's random generator immediately before the
model call. R's `set.seed()` controls R data generation, not Julia's starts.
The default `seed = NULL` preserves previous behavior.

For `latentmeans = 1, fixthrehsolds = 0`, pass `parametr = theta0` to
start EM from the supplied finite numeric vector in the original Julia
parameter order. The expected length is
`(c-1)*p + p + q*(q-1)/2 + (c-3)*p + p*K - K*(K-1)/2 + p + K + ncol(ics)`.
This bypasses random initializations and runs a single EM attempt with
no random restarts; `replix` and `maxNumRestart` do not affect that attempt.
The output remains the same raw-vector format, with restart count zero.
Other branches reject custom vectors rather than silently ignoring them.
The original Julia EM, E-step, M-step, and optimization settings are unchanged.

## Locked model dependencies (version 0.1.8)

The Linux build uses Julia 1.11.4 and a committed model Manifest.toml derived
from the reference Julia environment. All required direct and transitive
model dependencies retain their reference versions and source tree hashes.
The build instantiates the manifest without updating it. PackageCompiler
2.4.5 is installed separately as a build tool. Unrelated packages from the
reference environment are not bundled. The statistical source, native bridge,
R interface and result format are unchanged from 0.1.7. Numerical agreement
with the reference environment must still be verified.

## Reference release 0.1.8: no optimizer time limit

All active M-step Optim.Options calls explicitly set `time_limit = Inf`.
The original numerical tolerances, optimizer iteration limits, EM stopping
rules, model dependencies, interface and package version are unchanged.
The old archive with finite time limits remains separately identified in
the v0.1.8 release for reproducibility. The modern v0.1.9 release is unaffected.

## Additional optional acceleration (reference version 0.1.8)

`fast_gradient = TRUE` caches unweighted probability and density terms in the
analytic M-step gradient, for each item pair and observed category combination.
The original per-person posterior weights, divisions, multiplications and
accumulation order are retained. `fast_estep = TRUE` caches the unweighted
bivariate probabilities in the E-step, preserving person-specific mixing
probabilities and posterior calculations. Both options default to FALSE,
can be used independently of `fast`, and support mixing covariates. They are
restricted to `latentmeans = 1, fixthrehsolds = 0`. Cache lifetime is one
parameter evaluation; neither option changes optimizer or EM tolerances.

```r
fit <- PMLcfaefa(X, q = 2L, K = 1L, ics = ics,
                 fast = TRUE, fast_gradient = TRUE, fast_estep = TRUE)
```

The release workflow checks exact equality of the E-step, objective,
gradient and EM output against the previous 0.1.8 source and between
acceleration modes, including cases with covariates, before replacing
the published archive. Test coverage is not a proof of equality for every
possible dataset or parameter value. The previous no-time-limit build is
retained in a separately named archive.
