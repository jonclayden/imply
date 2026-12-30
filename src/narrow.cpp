#include <Rcpp.h>

#include <algorithm>

#include "imply/Raster.h"
#include "imply/Storage.h"
#include "imply/Dispatch.h"
#include "imply/RImage.h"
#include "imply/Narrow.h"
#include "imply/View.h"

using namespace imply;

// Range and integrality of the data, which is what decides whether a scaling
// is needed. Missing values are ignored here and reported separately
// [[Rcpp::export]]
Rcpp::List valueRange (Rcpp::RObject x)
{
    double low = R_PosInf, high = R_NegInf;
    bool integral = true, missing = false, any = false;

    dispatchType(x, [&](auto tag, auto *data) -> SEXP {
        typedef decltype(tag) Tag;

        if constexpr (Tag::kind == StorageType::complex)
            Rcpp::stop("Complex data cannot be stored in a narrow type");
        else
        {
            const R_xlen_t n = Rf_xlength(x);
            for (R_xlen_t i=0; i<n; i++)
            {
                const typename Tag::Type value = data[i];
                if (Tag::isNA(value))
                {
                    missing = true;
                    continue;
                }

                const double asDouble = static_cast<double>(value);
                if (!R_FINITE(asDouble))
                {
                    missing = true;
                    continue;
                }

                any = true;
                if (asDouble < low) low = asDouble;
                if (asDouble > high) high = asDouble;
                if (integral && asDouble != std::floor(asDouble))
                    integral = false;
            }
        }
        return R_NilValue;
    });

    if (!any)
    {
        low = 0.0;
        high = 0.0;
    }

    return Rcpp::List::create(Rcpp::Named("low") = low,
                              Rcpp::Named("high") = high,
                              Rcpp::Named("integral") = integral,
                              Rcpp::Named("missing") = missing);
}

// [[Rcpp::export]]
Rcpp::List calibrateStorage (std::string type, double low, double high, bool integral)
{
    const Calibration result = calibrateFor(narrowTypeFromName(type), low, high, integral);
    return Rcpp::List::create(Rcpp::Named("slope") = result.slope,
                              Rcpp::Named("intercept") = result.intercept);
}

// Convert native R data into narrow storage, held as a raw vector. A value out
// of range is clamped, which suits an automatic scaling, where it can only be
// due to rounding error; or, if strict, refused
// [[Rcpp::export]]
Rcpp::RawVector packNarrow (Rcpp::RObject x, std::string type, double slope = 1, double intercept = 0,
                            bool strict = false)
{
    const NarrowType target = narrowTypeFromName(type);
    const R_xlen_t n = Rf_xlength(x);

    if (slope == 0)
        Rcpp::stop("Storage slope must not be zero");

    Rcpp::RawVector result(n * static_cast<R_xlen_t>(narrowTypeSize(target)));
    Rbyte * const bytes = result.begin();

    double low, high;
    if (strict)
        narrowTypeUsableRange(target, low, high);
    else
        narrowTypeRange(target, low, high);
    const bool isInteger = narrowTypeIsInteger(target);

    dispatchType(x, [&](auto tag, auto *data) -> SEXP {
        typedef decltype(tag) Tag;

        if constexpr (Tag::kind == StorageType::complex)
            Rcpp::stop("Complex data cannot be stored in a narrow type");
        else
        {
            dispatchNarrowType(target, [&](auto stored) -> SEXP {
                typedef decltype(stored) Stored;

                for (R_xlen_t i=0; i<n; i++)
                {
                    const typename Tag::Type raw = data[i];
                    double value;

                    if (Tag::isNA(raw))
                    {
                        // Only a floating point type can carry missingness;
                        // packing to an integer type would silently lose it,
                        // so that combination is refused before we get here
                        internal::writeAs<Stored>(bytes, i,
                            static_cast<Stored>(std::numeric_limits<double>::quiet_NaN()));
                        continue;
                    }

                    value = (static_cast<double>(raw) - intercept) / slope;

                    if (isInteger)
                        value = std::nearbyint(value);
                    if (strict && R_FINITE(static_cast<double>(raw)) && (value < low || value > high))
                        Rcpp::stop("The value %g is outside the range of type %s under the scaling given",
                                   static_cast<double>(raw), type);
                    if (isInteger)
                    {
                        if (value < low) value = low;
                        if (value > high) value = high;
                    }

                    internal::writeAs<Stored>(bytes, i, static_cast<Stored>(value));
                }
                return R_NilValue;
            });
        }
        return R_NilValue;
    });

    return result;
}

// Materialise narrow storage back into a double vector, in view order when a
// layout is given
// [[Rcpp::export]]
Rcpp::NumericVector unpackNarrow (Rcpp::RawVector packed, std::string type, double count,
                                  double slope = 1, double intercept = 0,
                                  SEXP dim = R_NilValue, SEXP layout = R_NilValue)
{
    const NarrowType target = narrowTypeFromName(type);
    const R_xlen_t n = static_cast<R_xlen_t>(count);

    if (packed.size() < n * static_cast<R_xlen_t>(narrowTypeSize(target)))
        Rcpp::stop("Packed data is too short for %d values of type %s", double(n), type);

    Rcpp::NumericVector result(n);
    const Rbyte * const bytes = packed.begin();

    dispatchNarrowType(target, [&](auto stored) -> SEXP {
        typedef decltype(stored) Stored;
        const NarrowAccessor<Stored> accessor(bytes, slope, intercept);
        const std::vector<int> order = layoutFrom(layout);
        if (order.empty() || Rf_isNull(dim))
        {
            for (R_xlen_t i=0; i<n; i++)
                result[i] = accessor[static_cast<Extent>(i)];
        }
        else
        {
            const Rcpp::IntegerVector extents(dim);
            const ViewMap view(std::vector<Extent>(extents.begin(), extents.end()), order);
            if (static_cast<R_xlen_t>(view.size()) != n)
                Rcpp::stop("Dimensions do not match the number of values");
            gatherView(accessor, view, result.begin());
        }
        return R_NilValue;
    });

    return result;
}

// Values at one-based linear indices, without materialising the whole image
// [[Rcpp::export]]
Rcpp::NumericVector narrowElements (Rcpp::RawVector packed, std::string type, double count,
                                    Rcpp::NumericVector indices, double slope = 1, double intercept = 0)
{
    const NarrowType target = narrowTypeFromName(type);
    const Extent total = static_cast<Extent>(count);
    Rcpp::NumericVector result(indices.size());
    const Rbyte * const bytes = packed.begin();

    dispatchNarrowType(target, [&](auto stored) -> SEXP {
        typedef decltype(stored) Stored;
        const NarrowAccessor<Stored> accessor(bytes, slope, intercept);

        for (R_xlen_t k=0; k<indices.size(); k++)
        {
            const double index = indices[k];
            if (Rcpp::NumericVector::is_na(index) || index < 1 || index > static_cast<double>(total))
                Rcpp::stop("Index %d is out of range", double(k + 1));
            result[k] = accessor[static_cast<Extent>(index) - 1];
        }
        return R_NilValue;
    });

    return result;
}

// Replace the values at one-based storage indices, in a copy of the packed
// data. Values are rounded to the type's resolution under the existing
// scaling, but one that the scaling cannot reach is refused rather than
// clamped, and so is a missing value in an integer type: silently changing
// what was assigned would be worse than an error. Where an index repeats, the
// last value given wins, as for an R vector
// [[Rcpp::export]]
Rcpp::RawVector narrowAssign (Rcpp::RawVector packed, std::string type, double count, Rcpp::NumericVector indices,
                              Rcpp::NumericVector values, double slope = 1, double intercept = 0)
{
    const NarrowType target = narrowTypeFromName(type);
    const Extent total = static_cast<Extent>(count);
    if (values.size() != indices.size())
        Rcpp::stop("There must be one value for each index");

    double low, high;
    narrowTypeUsableRange(target, low, high);
    const bool isInteger = narrowTypeIsInteger(target);

    Rcpp::RawVector result = Rcpp::clone(packed);
    Rbyte * const bytes = result.begin();

    dispatchNarrowType(target, [&](auto stored) -> SEXP {
        typedef decltype(stored) Stored;

        for (R_xlen_t k=0; k<indices.size(); k++)
        {
            const double index = indices[k];
            if (ISNAN(index) || index < 1 || index > static_cast<double>(total))
                Rcpp::stop("Index %d is out of range", double(k + 1));
            const Extent position = static_cast<Extent>(index) - 1;

            if (ISNAN(values[k]))
            {
                if (isInteger)
                    Rcpp::stop("Missing values cannot be stored in a packed image of type %s", type);
                internal::writeAs<Stored>(bytes, position, static_cast<Stored>(std::numeric_limits<double>::quiet_NaN()));
                continue;
            }

            double value = (values[k] - intercept) / slope;
            if (isInteger)
                value = std::nearbyint(value);
            if (value < low || value > high)
                Rcpp::stop("The value %g cannot be stored in a packed image of type %s with its current scaling; "
                           "use asDense(), or repack it with asPacked()", values[k], type);
            internal::writeAs<Stored>(bytes, position, static_cast<Stored>(value));
        }
        return R_NilValue;
    });

    return result;
}

// Summaries are computed in double regardless of how narrowly the values are
// stored, so accumulated error does not depend on the storage type
// [[Rcpp::export]]
Rcpp::List narrowSummary (Rcpp::RawVector packed, std::string type, double count,
                          double slope = 1, double intercept = 0, bool naRm = false)
{
    const NarrowType target = narrowTypeFromName(type);
    const Extent n = static_cast<Extent>(count);

    double total = 0.0, low = R_PosInf, high = R_NegInf;
    bool missing = false;
    Extent used = 0;

    const Rbyte * const bytes = packed.begin();

    dispatchNarrowType(target, [&](auto stored) -> SEXP {
        typedef decltype(stored) Stored;
        const NarrowAccessor<Stored> accessor(bytes, slope, intercept);

        for (Extent i=0; i<n; i++)
        {
            const double value = accessor[i];
            if (ISNAN(value))
            {
                missing = true;
                continue;
            }
            total += value;
            if (value < low) low = value;
            if (value > high) high = value;
            used++;
        }
        return R_NilValue;
    });

    const bool spoiled = missing && !naRm;

    return Rcpp::List::create(
        Rcpp::Named("sum") = (spoiled ? NA_REAL : total),
        Rcpp::Named("min") = (spoiled || used == 0 ? NA_REAL : low),
        Rcpp::Named("max") = (spoiled || used == 0 ? NA_REAL : high),
        Rcpp::Named("mean") = (spoiled || used == 0 ? NA_REAL : total / static_cast<double>(used)),
        Rcpp::Named("count") = static_cast<double>(used),
        Rcpp::Named("missing") = missing);
}

// A block of a packed image's storage, as it is, so there is no need to know
// the type, only its width. Everything is in terms of the stored axes, and
// `from` is one-based
// [[Rcpp::export]]
Rcpp::RawVector cropNarrow (Rcpp::RawVector packed, Rcpp::NumericVector dim, Rcpp::NumericVector from,
                            Rcpp::NumericVector extents)
{
    const std::vector<Extent> dims(dim.begin(), dim.end());
    const std::vector<Extent> blockDims(extents.begin(), extents.end());

    Extent total = 1, blockTotal = 1;
    for (std::size_t i=0; i<dims.size(); i++)
    {
        if (from[i] < 1 || from[i] - 1 + extents[i] > dim[i])
            Rcpp::stop("Block is not within the image");
        total *= dims[i];
        blockTotal *= blockDims[i];
    }
    if (total == 0 || static_cast<Extent>(packed.size()) % total != 0)
        Rcpp::stop("The data are not the right length for the stated dimensions");

    // Runs along the first axis are contiguous, so the walk is over the others
    const Extent width = static_cast<Extent>(packed.size()) / total;
    const Extent run = blockDims[0] * width;
    std::vector<Offset> strides;
    Offset stride = static_cast<Offset>(width), base = 0;
    for (std::size_t i=0; i<dims.size(); i++)
    {
        base += static_cast<Offset>(from[i] - 1) * stride;
        strides.push_back(stride);
        stride *= static_cast<Offset>(dims[i]);
    }

    Rcpp::RawVector result(Rcpp::no_init(static_cast<R_xlen_t>(blockTotal * width)));
    const Rbyte * const source = packed.begin();
    Rbyte *target = result.begin();
    OffsetWalker walker(std::vector<Extent>(blockDims.begin() + 1, blockDims.end()),
                        std::vector<Offset>(strides.begin() + 1, strides.end()));
    for (Extent i=0; i<walker.size(); i++)
    {
        std::copy_n(source + base + walker.offset(), run, target);
        target += run;
        walker.next();
    }

    return result;
}
