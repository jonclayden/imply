#include <Rcpp.h>

#include <vector>

#include "imply/Blocks.h"

using namespace imply;

// Internal probes for OffsetWalker, exercised from test-16-walker.R. Strides
// are signed, as the walker allows, so a reversed axis can be tested too

namespace {

OffsetWalker makeWalker (const Rcpp::IntegerVector &dims, const Rcpp::IntegerVector &strides)
{
    if (dims.size() != strides.size())
        Rcpp::stop("Dimension and stride vectors are of different lengths");

    std::vector<Extent> walkDims(dims.size());
    std::vector<Offset> walkStrides(strides.size());
    for (R_xlen_t i=0; i<dims.size(); i++)
    {
        walkDims[i] = static_cast<Extent>(dims[i]);
        walkStrides[i] = static_cast<Offset>(strides[i]);
    }
    return OffsetWalker(walkDims, walkStrides);
}

} // anonymous namespace

// Everything the walker reports at each step from `start` to the end: the
// offset, the position, and the location as one zero-based row per step
// [[Rcpp::export]]
Rcpp::List walkerTrace (Rcpp::IntegerVector dims, Rcpp::IntegerVector strides, double start = 0)
{
    OffsetWalker walker = makeWalker(dims, strides);
    const Extent first = static_cast<Extent>(start);
    const Extent total = walker.size();
    const R_xlen_t steps = (first < total ? static_cast<R_xlen_t>(total - first) : 0);
    const int nDims = dims.size();

    Rcpp::NumericVector offsets(steps), positions(steps);
    Rcpp::IntegerMatrix locations(steps, nDims);

    if (steps > 0)
    {
        walker.seek(first);
        R_xlen_t i = 0;
        do {
            offsets[i] = static_cast<double>(walker.offset());
            positions[i] = static_cast<double>(walker.position());
            const std::vector<Extent> &loc = walker.location();
            for (int j=0; j<nDims; j++)
                locations(i,j) = static_cast<int>(loc[j]);
            i++;
        } while (walker.next());
    }

    return Rcpp::List::create(Rcpp::Named("offset")=offsets, Rcpp::Named("position")=positions,
                              Rcpp::Named("location")=locations);
}

// The location left behind once next() has reported the end
// [[Rcpp::export]]
Rcpp::IntegerVector walkerLocationAfterEnd (Rcpp::IntegerVector dims, Rcpp::IntegerVector strides)
{
    OffsetWalker walker = makeWalker(dims, strides);
    while (walker.next())
        ;
    const std::vector<Extent> &loc = walker.location();
    return Rcpp::IntegerVector(loc.begin(), loc.end());
}
