#ifndef _MARGINS_H_
#define _MARGINS_H_

#include <Rcpp.h>

#include <algorithm>
#include <vector>

#include "imply/Raster.h"
#include "imply/Blocks.h"
#include "imply/View.h"

// Dividing an image into calls, which is common to the apply and reduce engines.
// The margin dimensions index the calls, and the rest index the sub-array that
// each one sees

inline std::vector<int> checkMargin (const Rcpp::IntegerVector &margin, const int nDims)
{
    std::vector<int> result;
    result.reserve(margin.size());

    for (R_xlen_t i=0; i<margin.size(); i++)
    {
        if (margin[i] == NA_INTEGER || margin[i] < 1 || margin[i] > nDims)
            Rcpp::stop("Margin %d is out of range for an array with %d dimensions", i+1, nDims);
        const int value = margin[i] - 1;
        if (std::find(result.begin(), result.end(), value) != result.end())
            Rcpp::stop("Margin contains a repeated dimension");
        result.push_back(value);
    }

    return result;
}

// Steps through the calls, giving the offset of each one's sub-array. That is
// every position in the margins, unless particular ones are selected, by
// one-based linear index. The selection is borrowed from R, not copied, and must
// outlast this object; it is not checked. Copies are independent, so each
// thread can have its own
class CallWalker
{
protected:
    imply::OffsetWalker walker;
    const double *selection;
    imply::Extent size_, position;

public:
    CallWalker (const imply::OffsetWalker &walker, const Rcpp::Nullable<Rcpp::NumericVector> &selected)
        : walker(walker), selection(nullptr), size_(walker.size()), position(0)
    {
        if (selected.isNotNull())
        {
            selection = REAL(selected.get());
            size_ = static_cast<imply::Extent>(Rf_xlength(selected.get()));
        }
    }

    imply::Extent size () const { return size_; }
    imply::Offset offset () const { return walker.offset(); }

    void seek (const imply::Extent n)
    {
        position = n;
        if (selection == nullptr)
            walker.seek(n);
        else if (n < size_)
            walker.seek(static_cast<imply::Extent>(selection[n]) - 1);
    }

    void next ()
    {
        if (selection == nullptr)
            walker.next();
        else
            seek(position + 1);
    }
};

struct Margins
{
    std::vector<imply::Extent> subDims;     // the dimensions of each sub-array
    CallWalker calls;                       // over the calls
    imply::OffsetWalker values;             // within a sub-array

    // Margin dimensions are taken in the order given, since that is the order
    // the result's dimensions will be in. The strides are the view's, so a
    // sub-array is in the image's own axis order however it happens to be stored
    Margins (const imply::ViewMap &view, const Rcpp::IntegerVector &margin,
             const Rcpp::Nullable<Rcpp::NumericVector> &selected)
        : Margins(view, checkMargin(margin, static_cast<int>(view.dims.size())), selected) {}

protected:
    Margins (const imply::ViewMap &view, const std::vector<int> &margin,
             const Rcpp::Nullable<Rcpp::NumericVector> &selected)
        : subDims(pick(view.dims, others(margin, view.dims.size()))),
          calls(imply::OffsetWalker(pick(view.dims, margin), pick(view.strides, margin)), selected),
          values(subDims, pick(view.strides, others(margin, view.dims.size()))) {}

    static std::vector<int> others (const std::vector<int> &margin, const std::size_t nDims)
    {
        std::vector<int> result;
        for (int i=0; i<static_cast<int>(nDims); i++)
        {
            if (std::find(margin.begin(), margin.end(), i) == margin.end())
                result.push_back(i);
        }
        return result;
    }

    template <typename T>
    static std::vector<T> pick (const std::vector<T> &values, const std::vector<int> &which)
    {
        std::vector<T> result;
        for (std::size_t i=0; i<which.size(); i++)
            result.push_back(values[which[i]]);
        return result;
    }
};

#endif
