

[![CRAN version](http://www.r-pkg.org/badges/version/imply)](https://cran.r-project.org/package=imply) [![CI](https://github.com/jonclayden/imply/actions/workflows/ci.yaml/badge.svg)](https://github.com/jonclayden/imply/actions/workflows/ci.yaml) [![status](https://tinyverse.netlify.app/badge/imply)](https://tinyverse.netlify.app)

# imply: Efficient Generalised Images for R

The `imply` package provides data structures for *generalised images* – two- or three-dimensional rasters that may hold a vector or time series at each location rather than a single intensity — together with infrastructure for applying functions to them in a memory-efficient and optionally parallelised fashion. The primary use case is medical imaging, but nothing in the package assumes this explicitly. The name is a portmanteau of "image" and "apply", and follows in the footsteps of influential packages like [`plyr`](https://cran.r-project.org/package=plyr).

This is a general infrastructure package that has no dependency on any specific file format, although there is support for image geometry characteristics such as pixel/voxel sizes and transforms to represent a real-world spatial embedding. Parsing file formats, and interoperating with other image classes, are out of scope, and left to more specialised packages.

There is also no viewer, as conventions vary by application. [`RNifti::view()`](https://cran.r-project.org/package=RNifti) is one option for medical images; the standard `image()`, or [`mmand::display()`](https://cran.r-project.org/package=mmand), can be used for typical 2D bitmaps.

Key features include

- modest dependencies, including [`Rcpp`](https://cran.r-project.org/package=Rcpp) and [`RcppArray`](https://cran.r-project.org/package=RcppArray) for the C++ back-end and [`S7`](https://cran.r-project.org/package=S7) for modern R class types;
- three [storage representations](#image-types) — an ordinary R array, a masked sparse form, and a narrow packed form — served by **one** apply engine, so a kernel written
  once runs unchanged whichever way the data happens to be held;
- results that match, rounding error and a few edge cases aside, between the package's [`imapply()` function](#applying-and-reducing-functions) and `base::apply()`, but with significantly less peak memory usage, which is particularly important for large images;
- easy [parallelism](#parallelism) using the standard `parallel` package, libdispatch (a.k.a. Grand Central Dispatch) or OpenMP, plus progress reporting; and
- a [C++ API](#c-api) exposing its core engine to other packages.

The package is in an early stage of development, and its interface may change in subsequent releases. The current release can be installed from CRAN:


``` r
install.packages("imply")
```

The latest development version can be installed from GitHub using the `remotes` package:


``` r
## install.packages("remotes")
remotes::install_github("jonclayden/imply")
```

## Image types

`imply` supports three storage representations:

| | class | storage | good for |
|---|---|---|---|
| dense | `denseImage` | an ordinary R array, any storage mode | general use; anything not covered below |
| sparse | `sparseImage` | a bit mask over spatial locations, plus values packed in location order | images that are mostly zero outside a mask, such as data masked to a region of interest |
| packed | `packedImage` | a raw vector reinterpreted as a narrower integer or floating-point type than R usually supports | large images where the values are not all needed as `double` at once |

The back-end allows functions applied to images to target all of these image forms efficiently without specialisation for each type.

Every image holds an `imageGeometry`, which describes the spatial grid it is sampled on: the extent of the grid (and so how many of the leading dimensions are spatial), the size of a voxel, the 4x4 affine matrix mapping voxel to world coordinates, and the unit of measurement. The latter can be ignored where it isn't important. A `denseImage` wraps an array with a geometry attached.


``` r
library(imply)

data <- array(rnorm(4 * 5 * 6 * 10), dim = c(4, 5, 6, 10))
image <- denseImage(data, voxelSize = c(2, 2, 2.5), spatial = 3)
image
## Dense image: 4 x 5 x 6 x 10 (double)
##   Spatial dimensions : 4 x 5 x 6
##   Voxel size         : 2 x 2 x 2.5 (unit unknown)
##   Values per location: 10
```

Here the image is 4 x 5 x 6 spatially, with a ten-point time series at each location — `spatial = 3` says so explicitly, though it would have been inferred anyway, since `spatial()` defaults to the first three dimensions or however many there are, whichever is fewer.


``` r
dim(image)
## [1]  4  5  6 10
spatial(image)
## [1] 3
voxelSize(image)
## [1] 2.0 2.0 2.5
worldTransform(image)
##      [,1] [,2] [,3] [,4]
## [1,]    2    0  0.0    0
## [2,]    0    2  0.0    0
## [3,]    0    0  2.5    0
## [4,]    0    0  0.0    1
```

Voxel size and world placement are stored, and can be set, independently of one another, so replacing one never has to touch the other — see `?geometry`. `fromVoxel()` and `toVoxel()` convert points between voxel and world space using the composed transform, using the usual R one-based coordinates for voxels.


``` r
fromVoxel(c(1, 1, 1), image)
##      [,1] [,2] [,3]
## [1,]    0    0    0
toVoxel(fromVoxel(c(1, 1, 1), image), image)
##      [,1] [,2] [,3]
## [1,]    1    1    1
```

`geometry()` extracts the geometry itself, which is useful on its own to describe a grid that no image occupies yet, such as the target of a resampling. Every geometry function accepts either an image or a bare geometry.


``` r
grid <- geometry(image)
grid
## Image geometry: 4 x 5 x 6
##   Spatial dimensions : 4 x 5 x 6
##   Voxel size         : 2 x 2 x 2.5 (unit unknown)
centre(grid)
## [1] 3.00 4.00 6.25
extent(grid)
## [1]  8 10 15
sameGeometry(grid, imageGeometry(c(4, 5, 6), voxelSize = c(2, 2, 2.5)))
## [1] TRUE
```

Because a `denseImage` is a plain array underneath, ordinary R operations work on it directly. Elementwise arithmetic and comparison give another image with the same geometry, whereas indexing returns a plain array, since an arbitrary subset has no well-defined geometry of its own.

### Converting between representations

`asSparse()`, `asDense()` and `asPacked()` convert freely between the three representations; `asDense()` also promotes a plain array to a `denseImage`, without touching data already in one.


``` r
sparse <- asSparse(image > 2)
sparse
## Sparse image: 4 x 5 x 6 x 10 (logical)
##   Spatial dimensions : 4 x 5 x 6
##   Voxel size         : 2 x 2 x 2.5 (unit unknown)
##   Values per location: 10
##   Locations stored   : 29 of 120 (75.8% sparse)
sparseness(sparse)
## [1] 0.7583333
```

A sparse image's mask can be recovered as a logical array with `mask()`, and its stored values as a matrix with one column per present location with `maskedMatrix()`. Because a `sparseImage` stores its values already packed that way, this does not involve a copy.


``` r
mask(sparse)[1:2, 1:2, 1]
##       [,1] [,2]
## [1,]  TRUE TRUE
## [2,] FALSE TRUE
dim(maskedMatrix(sparse))
## [1] 10 29
```

`asPacked()` narrows storage to a narrow integer or `float32` type, choosing a slope and intercept automatically so the type's whole range is used.


``` r
packed <- asPacked(image, type = "int16")
packed
## Packed image: 4 x 5 x 6 x 10 (int16)
##   Spatial dimensions : 4 x 5 x 6
##   Voxel size         : 2 x 2 x 2.5 (unit unknown)
##   Values per location: 10
##   Scaling            : value = stored * 0.000107171 + 0.298598
##   Storage            : 2,400 bytes, against 9,600 as double
```

`asDense()` unpacks whichever compact representation it is given, so code that just wants ordinary values need not ask which one it has:


``` r
unpacked <- asDense(packed)
range(as.array(unpacked) - as.array(image)) # narrowing loses some precision, but very little
## [1] -5.334240e-05  5.350487e-05
```

Sparse and packed images can also be indexed directly, without being unpacked. `[` reads only the values asked for and returns a plain array, as for a dense image. `[<-` writes into the image in its own representation: a packed image keeps its existing scaling and refuses a value it cannot represent, rather than rescaling everything, and a sparse image adds or drops locations so that its mask stays accurate.

`storageType()` reports `"double"`, `"integer"` and so on for anything that is not a packed image, and the packed type otherwise, so it can be used without first checking which kind of image is in hand. `isDenseImage()`, `isSparseImage()` and `isPackedImage()` (and the umbrella `isImage()`) are the best way to test for image types.


``` r
storageType(image)
## [1] "double"
storageType(packed)
## [1] "int16"
isPackedImage(packed)
## [1] TRUE
```

A `geometry` argument, accepted by all three constructors and by `asDense()`/`asSparse()`/`asPacked()`, carries geometry over from an existing image, or a bare geometry, when only the data is changing. The grid must match the leading dimensions of the data.


``` r
doubled <- denseImage(as.array(image) * 2, geometry = image)
voxelSize(doubled)
## [1] 2.0 2.0 2.5
```

### Orientation

`worldAxes()` reports which world axis each spatial axis runs along, as a signed integer: `c(-1, 2, 3)` means the first index increases along the negative first world axis, and the others along the positive second and third. `reorient()` permutes and reverses axes to match another such order, by default all positive and in order, keeping every voxel where it is in world space. For packed and sparse images this changes only how the image's axes map onto its storage, so no data are moved; a dense image, being a plain array, is copied. imply attaches no meaning to the world axes, so domain conventions such as neuroimaging's anatomical orientation codes are left to packages built on it.


``` r
tilted <- asPacked(denseImage(data, worldTransform = diag(c(-2, 2, 2.5, 1))), "float32")
worldAxes(tilted)
## [1] -1  2  3
aligned <- reorient(tilted)
worldAxes(aligned)
## [1] 1 2 3
identical(aligned@values, tilted@values) # the same bytes, viewed differently
## [1] TRUE
```

## Reading and writing image data

imply knows no file formats, but it does know how to turn a stream of bytes into an image and back. A `storageDescriptor()` says how the values are stored: their type, byte order, offset, scaling and axis order. A format package parses its own header into one, and `readImageData()` and `writeImageData()` do the rest, through R connections, so gzipped streams need nothing special.


``` r
file <- tempfile(fileext = ".gz")
descriptor <- storageDescriptor("int16", endian = "big", offset = 16)
used <- writeImageData(image, file, descriptor) # chooses a scaling, and says what it chose
readImageData(file, used, dim(image), geometry = image)
## Packed image: 4 x 5 x 6 x 10 (int16)
##   Spatial dimensions : 4 x 5 x 6
##   Voxel size         : 2 x 2 x 2.5 (unit unknown)
##   Values per location: 10
##   Scaling            : value = stored * 0.000107171 + 0.298598
##   Storage            : 2,400 bytes, against 9,600 as double
```

By default the result is packed if the stored type allows, keeping the file's own narrow representation, or sparse if a `mask` is given, in which case the dense array never exists. Individual volumes can be read on their own, without reading the rest.


``` r
dim(readImageData(file, used, dim(image), as = "dense", volumes = c(1, 5)))
## [1] 4 5 6 2
```

## Applying and reducing functions

`imapply()` is the memory-efficient analogue of `apply()` from the `base` package: it gives the same answer for the same `margin`, with minor exceptions (see `?imapply`), but gathers each sub-array directly through the image's strides rather than permuting the whole array into a fresh copy first.


``` r
totals <- imapply(image, 4, sum)
totals
##  [1]  13.1653065  -7.9258345  11.3782881  -6.8365127  -2.9111387 -18.8599395
##  [7]  -0.4747438   7.4987982 -12.3572488 -10.5496616
```

Three further verbs differ only in how much of the *space* is handed to the function at a time — a single location, a line, or a slice — with the values held at each location always travelling along with it. For the image above with dimensions 4 x 5 x 6 x 10 (the first three spatial), `voxelApply()` calls the function with 10 elements each time, `lineApply(... axis = 1)` passes a 4 x 10 matrix and `sliceApply(... axis = 3)` passes a 4 x 5 x 10 array.


``` r
means <- voxelApply(image, mean)
means # a single value per location comes back as an image, with the same geometry
## Dense image: 4 x 5 x 6 (double)
##   Spatial dimensions : 4 x 5 x 6
##   Voxel size         : 2 x 2 x 2.5 (unit unknown)

lineMeans <- lineApply(image, rowMeans, axis = 1)
dim(lineMeans)
## [1] 4 5 6

sliceMeans <- sliceApply(image, mean, axis = 3)
sliceMeans # likewise one value per slice, placed at the centre of each slice
## Dense image: 6 (double)
##   Spatial dimensions : 6
##   Voxel size         : 2.5 (unit unknown)
as.vector(sliceMeans)
## [1] -0.028966835 -0.074629673  0.013742921 -0.078449109 -0.006249744
## [6]  0.035189006
```

`voxelApply()` accepts a `mask` – a logical array, an image, or any numeric array where non-zero elements are selected — and visits only those locations, leaving `fill` (`0` by default) everywhere else. The loop runs over a packed matrix of just the selected columns.


``` r
masked <- voxelApply(image, mean, mask = sparse)
masked[1:2, 1:2, 1]
##            [,1]        [,2]
## [1,] -0.1243711  0.05416769
## [2,]  0.0000000 -0.17414455
```

For a long-running call, `progress = TRUE` draws a text bar showing percentage complete and throughput in voxels per second. Alternatively, passing a function with arguments `done` and `total` allows you to report however you like.


``` r
voxelApply(image, slow_function, progress = TRUE)
##   |======================            | 62%  1.4M voxels/s
```

### Reductions

A handful of summary functions — `min`, `max`, `range`, `which.min`, `which.max`, plus `sum`, `mean`, `prod`, `var`, `sd`, `any`, `all` and `countNA` — can be computed without calling back into R at all, using `imreduce()`:


``` r
imreduce(image, 4, "range")
##           [,1]      [,2]      [,3]      [,4]      [,5]      [,6]      [,7]
## [1,] -2.214700 -2.888921 -2.403096 -3.008049 -2.528501 -2.939774 -2.596111
## [2,]  2.401618  2.497662  2.649167  2.165369  3.810277  2.675741  2.349493
##           [,8]      [,9]     [,10]
## [1,] -2.402231 -2.996949 -3.213189
## [2,]  3.055742  2.401222  2.185438
```

`imapply()` recognises the base equivalents of `min`, `max`, `range`, `which.min`, `which.max`, `any`, `all`, `sum`, `mean` and `sd`, and routes them to `imreduce()` automatically for double-precision data (and, for `any` and `all`, integer and logical data). The last three can differ from the result of `apply()` very slightly, by an amount comparable to rounding error, because R accumulates using the `long double` type internally. If you need exactly the same result, wrap the function, as in `imapply(x, margin, function(v) mean(v))`.


``` r
identical(imapply(image, 4, max), imreduce(image, 4, "max"))
## [1] TRUE
```

## Parallelism

Work is parallelised in one of two ways, according to what is being run. Compiled reductions run concurrently in-process, using Grand Central Dispatch or OpenMP where available. The `parallelBackend()` function identifies which is in use in the current build.

An R function passed to `imapply()` and its variants cannot run on a worker thread — R's interpreter is not reentrant — so that work is instead parallelised by forking the R session using the `parallel` package, which is unavailable on Windows (`canFork()` reports whether it is available). Pass a `threads` argument to any
apply or reduce call, or set it globally via the `imply.threads` option:


``` r
options(imply.threads = 4)
```

## C++ API

The apply/reduce engine, the accessors that let one kernel body read dense, sparse and narrowly-stored images alike, and the voxel-to-world geometry machinery behind `worldTransform()` and friends, are all available to other packages' compiled code. Everything under `inst/include/` is header-only, so using it costs nothing to link against. The C++ headers include comments explaining their purpose and usage.

```
LinkingTo: imply
```

in a package's `DESCRIPTION` is enough; there is no library to link, and only the one header to include.

```c++
#include "imply.h"
```

The pieces most likely to be wanted from outside are as follows.

- **`Raster<D>`** — an *n*-dimensional index space with general strides, split at a runtime `spatial` index into leading spatial dimensions and trailing value dimensions. `FixedRaster<D>` keeps extents and indices on the stack when the dimensionality is known while compiling; `DynamicRaster` covers other cases.
- **`OffsetWalker`** — odometer traversal of an arbitrary subset of an image's dimensions, yielding memory offsets one addition at a time with no allocation. This is what lets a sub-array be gathered without permuting the whole image first.
- **`ImageSpace`** and **`Affine`** — voxel-to-world geometry, matching the R `imageGeometry` class, with the point conversions and rounding strategies that go with it, and no dependency on any file format.
- **`parallelFor`** — divides a range into chunks and runs them concurrently using libdispatch, OpenMP or a plain loop, whichever was compiled in. Nothing passed to it may touch the R API, allocate R objects, or draw from R's RNG, none of which are thread-safe.
- **`dispatchType`**, **`dispatchNarrowType`** and **`dispatchDims`** — the R-boundary switches from a runtime `SEXP`'s storage mode (or dimensionality) to a compile-time type tag, meant to be called exactly once per entry point so that everything below it is fully typed.
- **`DenseAccessor`**, **`SparseAccessor`** and **`NarrowAccessor`**, plus **`LocationMask`** — an `operator[]` over a plain pointer, a masked and packed array, or narrow storage, respectively, sharing one interface so that a kernel written against it serves all three without modification.
- **`Sink`**, **`VectorSink`**, **`TypedSink`** and **`ListSink`** — preallocated result accumulation for a per-call loop, falling back to a list only once a result turns out not to fit a plain vector.
- **`ViewMap`** — how an image's axes map onto its storage, as signed strides and a base offset. This is what lets a packed or sparse image be reoriented without moving any data, and it is what the engines take in place of computing strides themselves.
- **`StrideIterator`** — a random-access iterator over a strided run of values, for handing a line of a dense image straight to a standard algorithm rather than gathering it into a buffer first.

A kernel that sums a numeric vector, written once against the shared accessor interface, therefore works whether the underlying storage is a plain R vector or something more compact. For example

```c++
// [[Rcpp::depends(imply)]]
#include "imply.h"
#include <Rcpp.h>

using namespace imply;

// One kernel body serves dense, sparse and narrow storage alike;
// only the accessor differs
template <typename Accessor>
double sumOver (const Accessor &values, const Extent n)
{
    double total = 0;
    for (Extent i = 0; i < n; i++)
        total += static_cast<double>(values[i]);
    return total;
}

// [[Rcpp::export]]
double denseSum (Rcpp::NumericVector x)
{
    DenseAccessor<double> accessor(REAL(x));
    return sumOver(accessor, Rf_xlength(x));
}
```

Here the templated `sumOver()` kernel function can handle any of the image representations, but only has to deal with indexing over an array of doubles. The `denseSum()` function shows an example of it being applied to a dense image.
