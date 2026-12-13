test_that("one and two workers return the same entropy", {
    counts <- data.frame(
        reference = c("A", "A", "A"),
        A = c(100L, 50L, 0L),
        C = c(0L, 50L, 100L),
        G = c(0L, 0L, 0L),
        T = c(0L, 0L, 0L)
    )
    one <- huGSVspliceR:::snp_entropy_cpp_parallel(counts, TRUE, 1L)
    two <- huGSVspliceR:::snp_entropy_cpp_parallel(counts, TRUE, 2L)
    expect_equal(as.numeric(one), as.numeric(two))
})

test_that("fisher p-values are deterministic and match fisher.test", {
    counts <- data.frame(
        reference = c("A", "A", "A", "A"),
        A = c(10L, 8L, 5L, 0L),
        C = c(0L, 2L, 5L, 10L),
        G = c(0L, 0L, 0L, 0L),
        T = c(0L, 0L, 0L, 0L)
    )
    first <- huGSVspliceR:::snp_fisher_cpp_parallel(counts)
    second <- huGSVspliceR:::snp_fisher_cpp_parallel(counts)
    expect_equal(first, second)
    expect_equal(first[1], 1)
    expected <- vapply(2:4, function(i) {
        ref <- counts$A[i]
        alt <- counts$C[i]
        total <- ref + alt
        tab <- matrix(c(alt, 0, ref, total), nrow = 2)
        fisher.test(tab)$p.value
    }, numeric(1))
    expect_equal(as.numeric(first)[2:4], expected, tolerance = 1e-8)
    expect_true(all(first > 0))
})

test_that("poisson is a Poisson tail and differs from binomial", {
    counts <- data.frame(
        reference = c("A", "A", "A", "A"),
        A = c(20L, 15L, 0L, 18L),
        C = c(0L, 5L, 20L, 2L),
        G = c(0L, 0L, 0L, 0L),
        T = c(0L, 0L, 0L, 0L)
    )
    rate <- 0.05
    pois <- as.numeric(huGSVspliceR:::snp_poisson_cpp_parallel(counts, rate))
    binom <- as.numeric(huGSVspliceR:::snp_binomial_cpp_parallel(counts, rate))
    expect_false(isTRUE(all.equal(pois, binom)))
    depth <- counts$A + counts$C + counts$G + counts$T
    alt <- depth - counts$A
    lambda <- depth * rate
    expected <- ifelse(
        alt <= 0,
        1,
        ppois(alt - 1, lambda, lower.tail = FALSE)
    )
    expect_equal(pois, expected, tolerance = 1e-8)
    expect_equal(pois[1], 1)
})

test_that("a homozygous alternate is scored as one base", {
    counts <- data.frame(
        reference = c("A", "A", "A", "A"),
        A = c(100L, 50L, 0L, 90L),
        C = c(0L, 50L, 100L, 10L),
        G = c(0L, 0L, 0L, 0L),
        T = c(0L, 0L, 0L, 0L)
    )
    got <- as.numeric(
        huGSVspliceR:::snp_entropy_cpp_parallel(counts, p_value = TRUE)
    )
    expect_equal(got[1], 1)
    expect_equal(got[3], 1)
    expect_false(isTRUE(all.equal(got[3], got[2])))
    mixture <- -2 * 0.5 * log(0.5)
    expect_equal(
        got[2],
        pchisq(2 * 100 * mixture, df = 3, lower.tail = FALSE),
        tolerance = 1e-8
    )
    shares <- c(0.9, 0.1)
    uneven <- -sum(shares * log(shares))
    expect_equal(
        got[4],
        pchisq(2 * 100 * uneven, df = 3, lower.tail = FALSE),
        tolerance = 1e-8
    )
    swapped <- counts
    swapped$reference <- "C"
    got_swapped <- as.numeric(
        huGSVspliceR:::snp_entropy_cpp_parallel(swapped, p_value = TRUE)
    )
    expect_equal(got_swapped, got)
})

test_that("entropy p-values use the natural log and 3 degrees of freedom", {
    counts <- data.frame(
        reference = c("A", "A"),
        A = c(10L, 5L),
        C = c(0L, 5L),
        G = c(0L, 0L),
        T = c(0L, 0L)
    )
    got <- huGSVspliceR:::snp_entropy_cpp_parallel(counts, p_value = TRUE)
    entropy <- -2 * 0.5 * log(0.5)
    expected <- c(1, pchisq(2 * 10 * entropy, df = 3, lower.tail = FALSE))
    expect_equal(as.numeric(got), expected, tolerance = 1e-8)
})
