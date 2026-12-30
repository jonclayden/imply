## Base R functions and operators give the same values for every representation
## as for the equivalent dense image, and an image on the same grid where the
## operation is elementwise

dims <- c(3L, 4L, 2L, 2L)
values <- array(as.double(seq_len(48) %% 7) - 2, dims)
values[c(1, 25)] <- 0
dense <- denseImage(values, voxelSize = c(1, 2, 3))
gaps <- values
gaps[c(5, 30)] <- NA
gaps[7] <- NaN
withGaps <- denseImage(gaps, voxelSize = c(1, 2, 3))

packed <- asPacked(dense, "int16")
sparse <- asSparse(dense)
images <- list(packed = packed, float = asPacked(dense, "float32"), scaled = asPacked(dense, "int16", slope = 0.5, intercept = 1),
               sparse = sparse)
gapped <- list(packed = asPacked(withGaps, "float32"), sparse = asSparse(withGaps))

## --- Elementwise functions -------------------------------------------------

elementwise <- list(sqrt = function (x) sqrt(abs(x)), abs = abs, sign = sign, floor = floor, ceiling = ceiling,
                    trunc = trunc, round = round, digits = function (x) round(x / 3, 2), signif = function (x) signif(x / 3, 2),
                    exp = exp, expm1 = expm1, log = function (x) log(abs(x)), base = function (x) log(abs(x) + 1, base = 3),
                    log1p = function (x) log1p(abs(x)), cos = cos, tanh = tanh, asinh = asinh, cospi = cospi)

for (name in names(elementwise))
{
    fn <- elementwise[[name]]
    for (type in names(images))
    {
        result <- fn(images[[type]])
        expect_true(isImage(result), info = paste(name, type))
        expect_equal(as.array(result), fn(values), info = paste(name, type))
        expect_equal(voxelSize(result), c(1, 2, 3), info = paste(name, type))
    }
}
expect_true(isDenseImage(abs(packed)))
expect_true(isSparseImage(abs(sparse)))
expect_true(isDenseImage(exp(sparse)))

for (fn in list(cumsum, cumprod, cummax, cummin))
{
    for (type in names(images))
        expect_equal(fn(images[[type]]), fn(values), info = type)
}

## --- Conversions and tests for missing values ------------------------------

for (type in names(images))
{
    for (fn in list(as.vector, as.numeric, as.double, as.integer, as.logical, as.complex))
        expect_equal(fn(images[[type]]), fn(values), info = type)
    expect_identical(as.vector(images[[type]], "character"), as.vector(values, "character"), info = type)
    expect_equal(sd(images[[type]]), sd(values), info = type)
    expect_false(anyNA(images[[type]]), info = type)
}

for (type in names(gapped))
{
    ## Packed storage has only one kind of missing value, which is read back as NA
    reference <- if (type == "packed") replace(gaps, is.na(gaps), NA) else gaps
    for (fn in list(is.na, is.nan, is.finite, is.infinite))
        expect_identical(fn(gapped[[type]]), fn(reference), info = type)
    expect_true(anyNA(gapped[[type]]), info = type)
}

## Conversion is in the image's own order, not the stored one
reference <- reorient(dense, c(-2L, 1L, 3L))
for (type in names(images))
{
    turned <- reorient(images[[type]], c(-2L, 1L, 3L))
    expect_false(identical(storageLayout(turned), seq_along(dims)), info = type)
    expect_equal(as.vector(turned), as.vector(reference), info = type)
    expect_equal(cumsum(turned), cumsum(as.array(reference)), info = type)
    expect_equal(as.array(abs(turned)), as.array(abs(reference)), info = type)
    expect_equal(as.array(turned + packed[1L]), as.array(reference + packed[1L]), info = type)
    expect_equal(as.array(turned * reorient(packed, c(-2L, 1L, 3L))), as.array(reference)^2, info = type)
    expect_equal(worldTransform(abs(turned)), worldTransform(reference), info = type)
}

## --- Summaries -------------------------------------------------------------

summaries <- list(sum = sum, prod = prod, min = min, max = max, range = range, any = any, all = all, mean = mean)
for (name in names(summaries))
{
    fn <- function (...) suppressWarnings(summaries[[name]](...))
    for (type in names(images))
        expect_equal(fn(images[[type]]), fn(values), info = paste(name, type))
    for (type in names(gapped))
    {
        expect_equal(is.na(fn(gapped[[type]])), is.na(fn(gaps)), info = paste(name, type))
        expect_equal(fn(gapped[[type]], na.rm = TRUE), fn(gaps, na.rm = TRUE), info = paste(name, type))
    }
    if (name == "mean")
        next

    ## Further arguments count too, including other images
    for (type in names(images))
    {
        expect_equal(fn(images[[type]], 100), fn(values, 100), info = paste(name, type))
        expect_equal(fn(images[[type]], packed, sparse), fn(values, values, values), info = paste(name, type))
    }
}
for (type in names(images))
    expect_equal(mean(images[[type]]^2, trim = 0.2), mean(values^2, trim = 0.2), info = type)
expect_equal(mean(asPacked(dense^2, "int16"), trim = 0.2), mean(values^2, trim = 0.2))

## --- Operators -------------------------------------------------------------

other <- denseImage(array(rev(values), dims), voxelSize = c(4, 4, 4))
others <- list(dense = other, packed = asPacked(other, "int16"), sparse = asSparse(other), array = as.array(other),
               scalar = 2, logical = TRUE)

for (name in c("+", "-", "*", "/", "^", "%%", "%/%", "==", "!=", "<", ">", "<=", ">=", "&", "|"))
{
    op <- get(name)
    for (type in names(images))
    {
        for (second in names(others))
        {
            info <- paste(type, name, second)
            plain <- if (isImage(others[[second]])) as.array(others[[second]]) else others[[second]]

            result <- op(images[[type]], others[[second]])
            expect_true(isImage(result), info = info)
            expect_equal(as.array(result), op(values, plain), info = info)
            expect_equal(voxelSize(result), c(1, 2, 3), info = info)

            ## The first image provides the geometry
            result <- op(others[[second]], images[[type]])
            expect_equal(as.array(result), op(plain, values), info = info)
            expect_equal(voxelSize(result), if (isImage(others[[second]])) c(4, 4, 4) else c(1, 2, 3), info = info)
        }
    }
}
expect_true(isDenseImage(packed + sparse))
expect_true(isDenseImage(sparse * packed))
