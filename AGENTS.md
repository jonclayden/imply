Notes for AI agents: what isn't obvious from the code, its comments or the README.

## Scope

`imply` sits **below** the rest of the R imaging stack. File formats belong in packages above it, and anatomical conventions (codes such as `"LAS"`, or RAS world space) in `imply.neuro`: orientation here is only ever signed world-axis indices. What the values at a location mean is for client packages to model. Dependencies are kept tight, and R 4.2 is supported.

## Design

- Dense, sparse and packed images share one set of engines, through accessors that differ only in how they read a value. A new representation needs a new accessor, not new kernels.
- Runtime types are dispatched **once**, at the R boundary. Kernels are fully typed, with no per-element branching or virtual calls.
- Geometry is composed, not inherited, as `denseImage` must have `array` as its parent. `resolveGeometry()` alone decides the precedence of constructor arguments.
- Packed and sparse images may have a `layout`, mapping their axes (the *view*) to storage. Stored order must never leak through the ordinary interface; `storedValues()` is the one deliberate exception. Dense images never have a layout, because base R indexes them in memory order.
- Indexing a packed or sparse image must not materialise it.
- The viewer knows nothing about anatomy: packages above supply the `orientation` and `axisLabels`. It draws on **one canvas** in one coordinate system, never with `layout()`, so that it works on any device and in shiny.
- `voxelApply()` calls the function even at a sparse image's absent locations. Skipping them is what `mask =` is for.

## Invariants

- **`imapply()` is bit-identical to `base::apply()`**, except where it routes to a compiled reduction. Those differences are deliberate and documented in `?imapply`, so do not add fallbacks to reproduce base R's quirks. `R/reduce.R` explains what is routed and why.
- **Nothing inside `parallelFor` may touch the R API.** Allocate beforehand and write through raw pointers.
- **Nothing is threaded, or forked again, in a forked process**, because libdispatch crashes there. See `Fork.h`.
- **Call back into R with `Rcpp::Rcpp_fast_eval`, never `Rf_eval`**, so that a jump out of the function unwinds the C++ stack.
- Accessors over integer and logical data return a raw `int`, in which `NA` is an ordinary number. Translate it when widening.

## Traps

- S7 class names are package-qualified, so `inherits(x, "denseImage")` is `FALSE`. Use `isDenseImage()` and friends.
- S7 cannot usefully dispatch on the `Ops` group here, so operators are registered individually, from `.onLoad`.
- `[<-` methods are named functions registered with `S3method()`, because S7's own registration fails `R CMD check` on R 4.2.
- Use `S7::S7_data()` to strip S7's attributes, never a hand-written list, and do not call `S4_register()`, which fails for these classes.
- C++ reads S7 properties as plain attributes, so renaming one can break it (see `spatialOf()`).
- `src/Makevars` is generated from `src/Makevars.in`, and `configure` from `configure.ac`.
- The user's shell is fish, which mangles backslashes in `Rscript -e '...'`. Use a script file.

## Conventions

- lowerCamelCase in both languages, except UpperCamelCase for C++ types. C++17.
- A clean `R CMD check` has at most the CRAN incoming NOTE.

## Testing

- Prefer comparison with a reference (`base::apply()`, or the equivalent dense image) to fixed expected values. For memory and speed, test ratios.
- Never compare a routed `sum`, `mean` or `sd` with base R using `expect_identical()`. It may pass on Apple silicon, where long double is just double, but fail on x86. To test the general engine, wrap the function, as in `function (v) sum(v)`, which avoids routing.
- Do not raise a real `SIGINT` in the suite: it kills the test process.
