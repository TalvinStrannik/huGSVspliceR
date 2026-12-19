#' Rewrite the synthetic text fixtures in inst/extdata
#'
#' Run from the package root:
#'   Rscript inst/scripts/make-test-data.R
#'
#' These tables are toy inputs for the unit tests and the help pages

dir.create("inst/extdata", showWarnings = FALSE)

# Write LF line endings so the fixtures match the shipped files
write_lf <- function(lines, path) {
    con <- file(path, open = "wb")
    on.exit(close(con), add = TRUE)
    writeLines(lines, con, sep = "\n")
}

write_lf(
    c(
        '"position","reference","A","C","G","T"',
        '"chr1:100","A",8,0,2,0',
        '"chr1:200","C",0,7,3,0',
        '"chr1:300","G",0,0,9,1'
    ),
    "inst/extdata/test_pileup.csv"
)

write_lf(
    c(
        "seqnames\tstart\tend\tstrand",
        "chr1\t100\t400\t+"
    ),
    "inst/extdata/test_regions.txt"
)

write_lf(
    c(
        paste(
            "chr1", "Test", "exon", "100", "200", ".", "+", ".",
            'gene_id "GENE1"; transcript_id "TX1"; exon_number "1";',
            sep = "\t"
        ),
        paste(
            "chr1", "Test", "exon", "300", "400", ".", "+", ".",
            'gene_id "GENE1"; transcript_id "TX1"; exon_number "2";',
            sep = "\t"
        ),
        paste(
            "chr1", "Test", "exon", "500", "600", ".", "-", ".",
            'gene_id "GENE2"; transcript_id "TX2"; exon_number "1";',
            sep = "\t"
        )
    ),
    "inst/extdata/test_annotation.gtf"
)

write_lf(
    c(
        "eej_id\tgene_id\tseqnames\tstart\tend\tstrand\tsample1",
        "EEJ1\tGENE1\tchr1\t100\t200\t+\t10",
        "EEJ2\tGENE1\tchr1\t300\t400\t-\t15"
    ),
    "inst/extdata/test_eejs.txt"
)

write_lf(
    c(
        "##fileformat=VCFv4.0",
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "chr1\t100\t.\tA\tG\t.\tPASS\tDP=10",
        "chr1\t200\t.\tC\tT\t.\tPASS\tDP=10"
    ),
    "inst/extdata/test_truth.vcf"
)

write_lf(
    c(
        "##fileformat=VCFv4.0",
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "chr1\t100\t.\tA\tG\t.\tPASS\tDP=10",
        "chr1\t300\t.\tG\tA\t.\tPASS\tDP=10"
    ),
    "inst/extdata/test_query.vcf"
)

message("Wrote the synthetic text fixtures in inst/extdata")
