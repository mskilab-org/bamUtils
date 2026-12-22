library(bamUtils)
library(testthat)
context("read.bam ignore.indels")

example_bam = system.file("extdata", 'smallHCC1143BL.bam', package = "bamUtils")

test_that('ignore.indels removes deletions and turns insertions into matches in read spans', {
    args = list(bam = example_bam,
                intervals = GRanges('1:10075-10100'),
                pairs.grl = FALSE,
                stripstrand = TRUE,
                isDuplicate = NA,
                as.data.table = TRUE)
    ref = as.data.frame(do.call(read.bam, args))
    ign = as.data.frame(do.call(read.bam, c(args, list(ignore.indels = TRUE))))

    expect_equal(nrow(ign), nrow(ref))

    get = function(d, qname, flag) {
        row = d[d$qname == qname & d$flag == flag, ]
        expect_equal(nrow(row), 1)
        row
    }

    ## 13M1D88M: the 1 bp deletion no longer counts towards the read span
    q = 'D209HACXX130322:8:2212:12251:76623'
    r0 = get(ref, q, 163); r1 = get(ign, q, 163)
    expect_equal(c(r0$start, r0$end), c(10001, 10102))
    expect_equal(c(r1$start, r1$end), c(10001, 10101))
    expect_equal(r0$cigar, '13M1D88M')
    expect_equal(r1$cigar, '13M88M')

    ## 63M2I36M: the 2 bp insertion becomes a match, widening the read by 2 bp
    q = 'C1Y1JACXX130321:8:2111:18028:9886'
    r0 = get(ref, q, 99); r1 = get(ign, q, 99)
    expect_equal(c(r0$start, r0$end), c(9999, 10097))
    expect_equal(c(r1$start, r1$end), c(9999, 10099))
    expect_equal(r0$cigar, '63M2I36M')
    expect_equal(r1$cigar, '63M2M36M')

    ## 2S17M2I43M1I6M1I21M8S: soft clips stay excluded, I->M summed over M blocks
    q = 'C1Y1JACXX130321:7:1215:14285:64488'
    r0 = get(ref, q, 99); r1 = get(ign, q, 99)
    expect_equal(c(r0$start, r0$end), c(10001, 10087))
    expect_equal(c(r1$start, r1$end), c(10001, 10091))

    ## a plain 101M read is unchanged
    q = 'C1Y1JACXX130321:7:1109:6141:54452'
    r0 = get(ref, q, 99); r1 = get(ign, q, 99)
    expect_equal(c(r0$start, r0$end), c(10001, 10101))
    expect_equal(c(r1$start, r1$end), c(10001, 10101))

    ## no D / I operations remain in the returned cigars when ignore.indels = TRUE
    expect_false(any(grepl('[DI]', ign$cigar[!is.na(ign$cigar)])))
    expect_true(any(grepl('D', ref$cigar)))
    expect_true(any(grepl('I', ref$cigar)))
})
