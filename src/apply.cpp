#include <Rcpp.h>

#include <memory>

#include "imply/Raster.h"
#include "imply/Storage.h"
#include "imply/Dispatch.h"
#include "imply/RImage.h"
#include "imply/Blocks.h"
#include "imply/View.h"
#include "imply/Sink.h"
#include "imply/Sparse.h"
#include "imply/Narrow.h"

#include "Margins.h"

using namespace imply;

namespace {

// How often to look for a pending interrupt. Frequent enough that a slow run
// stops promptly, rare enough that the check itself never shows up in a
// profile: each one is a setjmp and a call, so a hundred calls apart costs
// microseconds over a run of any length
const R_xlen_t interruptInterval = 100;


// Apply an R function over the margins of an array
//
// Rather than permuting the whole array into a fresh copy before looping, each
// sub-array is gathered directly through the stride vector. Peak memory is
// therefore the input plus the result
template <typename Accessor, typename Tag>
Rcpp::List applyImpl (const Accessor &source, const ViewMap &view, const Margins &margins,
                      SEXP fun, SEXP callNames, const bool simplify,
                      const R_xlen_t from, const R_xlen_t to,
                      SEXP progress, const R_xlen_t reportEvery, Tag)
{
    CallWalker marginWalker = margins.calls;
    OffsetWalker callWalker = margins.values;
    const std::vector<Extent> &callDims = margins.subDims;

    // A worker may be given only part of the call space. Seeking straight to
    // its first call avoids walking everything before it
    const R_xlen_t begin = std::max<R_xlen_t>(0, from);
    const R_xlen_t end = (to < 0 ? static_cast<R_xlen_t>(marginWalker.size())
                                 : std::min<R_xlen_t>(to, static_cast<R_xlen_t>(marginWalker.size())));
    const R_xlen_t nCalls = std::max<R_xlen_t>(0, end - begin);
    marginWalker.seek(static_cast<Extent>(begin));

    const R_xlen_t subSize = static_cast<R_xlen_t>(callWalker.size());

    // A sub-array is passed as a bare vector when it has fewer than two
    // dimensions, matching base::apply(). In that case any dimension names
    // become the vector's names instead
    const bool subHasDim = (callDims.size() >= 2);
    Rcpp::RObject subDim, subNames;
    if (subHasDim)
    {
        Rcpp::IntegerVector value(callDims.size());
        for (std::size_t i=0; i<callDims.size(); i++)
            value[i] = static_cast<int>(callDims[i]);
        subDim = value;
        subNames = callNames;
    }
    else if (!Rf_isNull(callNames) && Rf_xlength(callNames) == 1)
        subNames = VECTOR_ELT(callNames, 0);

    // The call is built once and its argument replaced each time round, rather
    // than a fresh call being constructed per iteration
    Rcpp::RObject call = Rf_lang2(fun, R_NilValue);

    // Progress is reported by calling back into R. That is safe here because
    // this loop always runs on the main thread: under forked parallelism each
    // worker is given no reporter, and the parent reports between batches
    // instead. Positions are absolute, so a worker's range still makes sense
    const bool reporting = (!Rf_isNull(progress) && reportEvery > 0);
    Rcpp::RObject progressCall;
    if (reporting)
        progressCall = Rf_lang2(progress, R_NilValue);

    std::unique_ptr<VectorSink> fast;
    std::unique_ptr<ListSink> general;

    for (R_xlen_t k=0; k<nCalls; k++)
    {
        Rcpp::Vector<Tag::sexpType> sub(subSize);
        gather(source, view.base + marginWalker.offset(), callWalker, sub.begin());
        if (subHasDim)
        {
            sub.attr("dim") = subDim;
            if (!subNames.isNULL())
                sub.attr("dimnames") = subNames;
        }
        else if (!subNames.isNULL())
            sub.attr("names") = subNames;

        SETCADR(call, sub);

        // Rcpp_fast_eval, not Rf_eval, because R may jump out of the applied
        // function due to an error, an interrupt, a return() from an enclosing
        // frame, or a restart being invoked
        Rcpp::RObject value = Rcpp::Rcpp_fast_eval(call, R_GlobalEnv);

        if (general == nullptr && fast == nullptr)
        {
            // The first result decides whether the fast path is available
            const SEXPTYPE type = TYPEOF(value);
            const bool usable = simplify
                                && (type == LGLSXP || type == INTSXP || type == REALSXP || type == CPLXSXP)
                                && Rf_xlength(value) > 0 && !hasAttributes(value);
            if (usable)
                fast = makeVectorSink(type, Rf_xlength(value), nCalls);
            if (fast == nullptr)
                general.reset(new ListSink(nCalls));
        }

        if (fast != nullptr)
        {
            if (!fast->write(k, value))
            {
                // Something no longer fits the preallocated vector, so move
                // what has been written into a list and carry on there
                general.reset(new ListSink(nCalls));
                for (R_xlen_t j=0; j<k; j++)
                    general->write(j, fast->element(j));
                general->write(k, value);
                fast.reset();
            }
        }
        else
            general->write(k, value);

        marginWalker.next();

        if (reporting && ((k + 1) % reportEvery == 0))
        {
            SETCADR(progressCall, Rf_ScalarReal(static_cast<double>(begin + k + 1)));
            Rcpp::Rcpp_fast_eval(progressCall, R_GlobalEnv);
        }

        // Rcpp runs R_CheckUserInterrupt() inside R_ToplevelExec, so R's
        // longjmp is contained there and an ordinary C++ exception is thrown
        // instead. The stack unwinds properly and the sinks, walkers and
        // buffers below are all destroyed
        if ((k + 1) % interruptInterval == 0)
            Rcpp::checkUserInterrupt();
    }

    if (reporting)
    {
        SETCADR(progressCall, Rf_ScalarReal(static_cast<double>(begin + nCalls)));
        Rcpp::Rcpp_fast_eval(progressCall, R_GlobalEnv);
    }

    if (fast != nullptr)
        return Rcpp::List::create(Rcpp::Named("values") = fast->finish(),
                                  Rcpp::Named("elementLength") = static_cast<double>(fast->length()),
                                  Rcpp::Named("isList") = false);

    if (general == nullptr)
        general.reset(new ListSink(nCalls));

    return Rcpp::List::create(Rcpp::Named("values") = general->finish(),
                              Rcpp::Named("elementLength") = NA_REAL,
                              Rcpp::Named("isList") = true);
}

std::vector<Extent> dimsFrom (Rcpp::IntegerVector dim)
{
    return std::vector<Extent>(dim.begin(), dim.end());
}

} // anonymous namespace

// [[Rcpp::export]]
Rcpp::List applyOverMargin (Rcpp::RObject x, Rcpp::IntegerVector margin, Rcpp::Function fun,
                            Rcpp::Nullable<Rcpp::List> callNames = R_NilValue, bool simplify = true,
                            double from = 0, double to = -1,
                            Rcpp::Nullable<Rcpp::Function> progress = R_NilValue,
                            double reportEvery = 0,
                            Rcpp::Nullable<Rcpp::NumericVector> selected = R_NilValue)
{
    const std::vector<Extent> dims = dimsOf(x);
    checkLength(x, dims);
    const ViewMap view(dims);
    const Margins margins(view, margin, selected);
    SEXP names = (callNames.isNull() ? R_NilValue : SEXP(callNames.get()));
    SEXP reporter = (progress.isNull() ? R_NilValue : SEXP(progress.get()));

    Rcpp::List result;
    dispatchType(x, [&](auto tag, auto *data) -> SEXP {
        typedef decltype(tag) Tag;
        result = applyImpl(DenseAccessor<typename Tag::Type>(data), view, margins, fun, names, simplify,
                           static_cast<R_xlen_t>(from), static_cast<R_xlen_t>(to),
                           reporter, static_cast<R_xlen_t>(reportEvery), tag);
        return R_NilValue;
    });

    return result;
}

// The same loop over a packed image. Values are widened to double during the
// gather, so the function sees ordinary numbers and never learns that the
// image was stored narrowly
// [[Rcpp::export]]
Rcpp::List applyOverMarginPacked (Rcpp::RawVector values, std::string type, Rcpp::IntegerVector dim,
                                  Rcpp::IntegerVector margin, Rcpp::Function fun,
                                  double slope = 1, double intercept = 0,
                                  Rcpp::Nullable<Rcpp::List> callNames = R_NilValue,
                                  bool simplify = true, double from = 0, double to = -1,
                                  Rcpp::Nullable<Rcpp::Function> progress = R_NilValue,
                                  double reportEvery = 0, SEXP layout = R_NilValue,
                                  Rcpp::Nullable<Rcpp::NumericVector> selected = R_NilValue)
{
    const std::vector<Extent> dims = dimsFrom(dim);
    SEXP names = (callNames.isNull() ? R_NilValue : SEXP(callNames.get()));
    SEXP reporter = (progress.isNull() ? R_NilValue : SEXP(progress.get()));
    const ViewMap view(dims, layoutFrom(layout));
    const Margins margins(view, margin, selected);

    Rcpp::List result;
    dispatchNarrowType(narrowTypeFromName(type), [&](auto stored) -> SEXP {
        typedef decltype(stored) Stored;
        result = applyImpl(NarrowAccessor<Stored>(values.begin(), slope, intercept),
                           view, margins, fun, names, simplify,
                           static_cast<R_xlen_t>(from), static_cast<R_xlen_t>(to),
                           reporter, static_cast<R_xlen_t>(reportEvery), RealTag());
        return R_NilValue;
    });

    return result;
}

// ...and over a sparse image, where the gather turns an absent location into
// a zero. Nothing is materialised beyond one sub-array at a time
// [[Rcpp::export]]
Rcpp::List applyOverMarginSparse (Rcpp::RawVector mask, Rcpp::RObject values, Rcpp::IntegerVector dim,
                                  int spatial, Rcpp::IntegerVector margin, Rcpp::Function fun,
                                  Rcpp::Nullable<Rcpp::List> callNames = R_NilValue,
                                  bool simplify = true, double from = 0, double to = -1,
                                  Rcpp::Nullable<Rcpp::Function> progress = R_NilValue,
                                  double reportEvery = 0, SEXP layout = R_NilValue,
                                  Rcpp::Nullable<Rcpp::NumericVector> selected = R_NilValue)
{
    const std::vector<Extent> dims = dimsFrom(dim);
    SEXP names = (callNames.isNull() ? R_NilValue : SEXP(callNames.get()));
    SEXP reporter = (progress.isNull() ? R_NilValue : SEXP(progress.get()));
    const ViewMap view(dims, layoutFrom(layout));
    const Margins margins(view, margin, selected);

    Extent locations = 1, elements = 1;
    for (int i=0; i<spatial; i++)
        locations *= dims[i];
    for (std::size_t i=spatial; i<dims.size(); i++)
        elements *= dims[i];

    const LocationMask bits(mask, locations);

    Rcpp::List result;
    dispatchType(values, [&](auto tag, auto *packed) -> SEXP {
        typedef decltype(tag) Tag;
        result = applyImpl(SparseAccessor<typename Tag::Type>(bits, packed, elements),
                           view, margins, fun, names, simplify,
                           static_cast<R_xlen_t>(from), static_cast<R_xlen_t>(to),
                           reporter, static_cast<R_xlen_t>(reportEvery), tag);
        return R_NilValue;
    });

    return result;
}
