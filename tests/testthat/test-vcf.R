# Tests: VCF reading and writing ----------------------------------------------
#
# Covers R/vcf.R: the readers and writer themselves, and the GT call converters
# they are built on. The Beagle wrappers that call them are covered separately
# in test-imputation.R.

test_that("write_vcf_geno and read_vcf_geno round-trip a genotype data frame", {
  geno <- data.frame(
    SNP = c("snp1", "snp2", "snp3"),
    Chromosome = c(1, 1, 2),
    Position = c(100, 200, 100),
    Ind1 = c(0, 1, NA),
    Ind2 = c(2, NA, 1),
    stringsAsFactors = FALSE
  )

  vcf_path <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcf_path))

  HapSelect:::write_vcf_geno(geno, vcf_path)
  observed <- read_vcf_geno(vcf_path)

  expected <- data.frame(
    SNP = geno$SNP,
    Chromosome = geno$Chromosome,
    Position = geno$Position,
    Ind1 = geno$Ind1,
    Ind2 = geno$Ind2,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  expect_equal(observed, expected)

  # Pin the geno column convention, not just round-trip self-consistency
  expect_true(all(c("SNP", "Chromosome", "Position") %in% colnames(observed)))
})

test_that("write_vcf_geno writes round positions in full", {
  # R writes 500000 as 5e+05 by default, which Beagle cannot parse as a position
  geno <- data.frame(SNP = c("a", "b", "c"), Chromosome = 1,
                     Position = c(500000, 1000000, 1234567), Ind1 = c(0, 1, 2),
                     stringsAsFactors = FALSE)

  vcf_path <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcf_path))
  HapSelect:::write_vcf_geno(geno, vcf_path)

  records <- grep("^#", readLines(vcf_path), value = TRUE, invert = TRUE)
  expect_equal(vapply(strsplit(records, "\t"), `[`, character(1), 2),
               c("500000", "1000000", "1234567"))
  expect_equal(read_vcf_geno(vcf_path)$Position, geno$Position)
})


test_that("read_vcf_geno errors when the file is missing or malformed", {
  expect_error(read_vcf_geno("does_not_exist.vcf"), "VCF file not found")

  bad_vcf <- tempfile(fileext = ".vcf")
  on.exit(unlink(bad_vcf))
  writeLines(c("##fileformat=VCFv4.2", "1\t100\tsnp1\tA\tG\t.\tPASS\t.\tGT\t0/0"), bad_vcf)

  expect_error(read_vcf_geno(bad_vcf), "#CHROM header line")
})

test_that("read_vcf_geno errors when the VCF is not tab-delimited", {
  space_vcf <- tempfile(fileext = ".vcf")
  on.exit(unlink(space_vcf))
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT Ind1",
    "1 100 snp1 A G . PASS . GT 0|0"
  ), space_vcf)

  expect_error(read_vcf_geno(space_vcf), "tab-delimited")
})

# Minimal phased VCF fixture, as phasing software would emit it
phased_vcf_fixture <- function() {
  path <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tInd1\tInd2",
    "1\t100\tsnp1\tA\tG\t.\tPASS\t.\tGT\t0|0\t1|1",
    "1\t200\tsnp2\tA\tG\t.\tPASS\t.\tGT\t0|1\t1|0",
    "2\t100\tsnp3\tA\tG\t.\tPASS\t.\tGT\t1|1\t0|1"
  ), path)
  path
}

test_that("gt_to_haplotypes splits phased calls into haplotype columns", {
  expect_equal(
    gt_to_haplotypes(c("0|0", "0|1", "1|0", "1|1")),
    matrix(c(0L, 0L, 0L, 1L, 1L, 0L, 1L, 1L), ncol = 2, byrow = TRUE)
  )

  # A valid vector must not warn: a coercion-based implementation would warn here
  expect_silent(gt_to_haplotypes(c("0|0", "1|1")))
})

test_that("gt_to_haplotypes rejects unphased and missing calls", {
  expect_error(gt_to_haplotypes(c("0|1", "0/1")), "Expected phased calls of 2 alleles")
  expect_error(gt_to_haplotypes(c("0|1", "./.")), "Expected phased calls of 2 alleles")

  # The phased missing form splits into two alleles, so a count-only check would let it through
  expect_error(gt_to_haplotypes(c("0|1", ".|.")), "Expected phased calls of 2 alleles")
})

test_that("gt_to_haplotypes errors on calls a 0/1 haplotype cannot express", {
  # Valid VCF at a multi-allelic site, but not a biallelic 0/1 allele presence
  expect_error(gt_to_haplotypes(c("0|1", "0|2")), "Unrecognised GT call")
  expect_error(gt_to_haplotypes(c("0|1", "A|T")), "Unrecognised GT call")
  expect_error(gt_to_haplotypes(c("0|1", NA)), "Unrecognised GT call")
  expect_error(gt_to_haplotypes(c("0|1", "0|1|1")), "Unrecognised GT call")
})

# A VCF whose GT calls are whatever is passed in, for the reader error tests
gt_vcf_fixture <- function(calls) {
  path <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tInd1",
    paste0("1\t100\tsnp1\tA\tG\t.\tPASS\t.\tGT\t", calls)
  ), path)
  path
}

test_that("read_vcf_phased explains what to do when the VCF is not phased", {
  # write_vcf_geno() emits unphased calls, so a round-tripped geno file is exactly this mistake
  geno <- data.frame(
    SNP = "snp1", Chromosome = 1, Position = 100, Ind1 = 1, Ind2 = 0,
    stringsAsFactors = FALSE
  )
  vcf_path <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcf_path))
  HapSelect:::write_vcf_geno(geno, vcf_path)

  # fixed = TRUE throughout: "0/1" as a regex is an alternation that would match anything
  expect_error(read_vcf_phased(vcf_path), "0/1", fixed = TRUE)
  expect_error(read_vcf_phased(vcf_path), vcf_path, fixed = TRUE)
  expect_error(read_vcf_phased(vcf_path), "Ind1", fixed = TRUE)
  expect_error(read_vcf_phased(vcf_path), "Phase the genotypes first", fixed = TRUE)
})

test_that("read_vcf_phased surfaces the offending call for missing and multi-allelic VCFs", {
  missing_vcf <- gt_vcf_fixture(".|.")
  multi_vcf <- gt_vcf_fixture("0|2")
  on.exit(unlink(c(missing_vcf, multi_vcf)))

  expect_error(read_vcf_phased(missing_vcf), ".|.", fixed = TRUE)
  expect_error(read_vcf_phased(multi_vcf), "0|2", fixed = TRUE)
  expect_error(read_vcf_phased(multi_vcf), multi_vcf, fixed = TRUE)
})

test_that("read_vcf_geno names the file when a call cannot be a dosage", {
  multi_vcf <- gt_vcf_fixture("1/2")
  on.exit(unlink(multi_vcf))

  expect_error(read_vcf_geno(multi_vcf), "1/2", fixed = TRUE)
  expect_error(read_vcf_geno(multi_vcf), multi_vcf, fixed = TRUE)
})

test_that("read_vcf_phased returns the geno_phased layout", {
  vcf_path <- phased_vcf_fixture()
  on.exit(unlink(vcf_path))

  observed <- read_vcf_phased(vcf_path)

  expect_equal(colnames(observed),
               c("SNP", "Chromosome", "Position", "Ind1_1", "Ind1_2", "Ind2_1", "Ind2_2"))
  expect_equal(observed$SNP, c("snp1", "snp2", "snp3"))
  expect_true(all(unlist(observed[, -(1:3)]) %in% c(0L, 1L)))
  expect_equal(observed$Ind1_1, c(0L, 0L, 1L))
  expect_equal(observed$Ind1_2, c(0L, 1L, 1L))
})

test_that("phased haplotypes sum to the dosages read from the same VCF", {
  vcf_path <- phased_vcf_fixture()
  on.exit(unlink(vcf_path))

  phased <- read_vcf_phased(vcf_path)
  dosage <- read_vcf_geno(vcf_path)

  for (s in c("Ind1", "Ind2")) {
    expect_equal(as.numeric(phased[[paste0(s, "_1")]] + phased[[paste0(s, "_2")]]),
                 as.numeric(dosage[[s]]))
  }
})

test_that("gt_to_dosage maps phased and unphased diploid calls, and missing to NA", {
  expect_equal(gt_to_dosage(c("0/0", "0/1", "1/0", "1/1", "./.")), c(0, 1, 1, 2, NA))
  expect_equal(gt_to_dosage(c("0|0", "0|1", "1|0", "1|1", ".|.")), c(0, 1, 1, 2, NA))
  expect_equal(gt_to_dosage(character()), numeric())
})

test_that("gt_to_dosage errors on calls a dosage cannot express", {
  expect_error(gt_to_dosage(c("0/0", "1/2")), "Unrecognised GT call")
  expect_error(gt_to_dosage(c("0/0", "0/0/1/1")), "wrong number of alleles for ploidy 2")
})

# A VCF carrying DS alongside GT, as imputation software emits. ds_calls holds one
# "GT:DS" string per record for the single sample, or a bare GT to leave DS off that record.
ds_vcf_fixture <- function(ds_calls, format = "GT:DS") {
  path <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Estimated ALT dose\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tInd1",
    paste0("1\t", seq_along(ds_calls) * 100, "\tsnp", seq_along(ds_calls),
           "\tA\tG\t.\tPASS\t.\t", format, "\t", ds_calls)
  ), path)
  path
}

test_that("read_vcf_geno reads fractional dosages from DS when prefer_ds is TRUE", {
  vcf_path <- ds_vcf_fixture(c("0|0:0.02", "0|1:0.83", "1|1:1.96"))
  on.exit(unlink(vcf_path))

  observed <- read_vcf_geno(vcf_path, prefer_ds = TRUE)

  # The fractions survive: rounding to the GT hard calls would give 0, 1, 2
  expect_equal(observed$Ind1, c(0.02, 0.83, 1.96))
})

test_that("read_vcf_geno ignores DS unless asked, so existing callers are unaffected", {
  vcf_path <- ds_vcf_fixture(c("0|0:0.02", "0|1:0.83", "1|1:1.96"))
  on.exit(unlink(vcf_path))

  expect_equal(read_vcf_geno(vcf_path)$Ind1, c(0, 1, 2))
  expect_equal(read_vcf_geno(vcf_path, prefer_ds = FALSE)$Ind1, c(0, 1, 2))
})

test_that("read_vcf_geno falls back to GT when any record is missing DS", {
  # Middle record carries GT only, so the file is read as GT throughout rather than half and half
  vcf_path <- ds_vcf_fixture(c("0|0:0.02", "0|1", "1|1:1.96"), format = c("GT:DS", "GT", "GT:DS"))
  on.exit(unlink(vcf_path))

  expect_equal(read_vcf_geno(vcf_path, prefer_ds = TRUE)$Ind1, c(0, 1, 2))
})

test_that("read_vcf_geno reads a missing DS as NA", {
  vcf_path <- ds_vcf_fixture(c("0|0:0.02", ".|.:."))
  on.exit(unlink(vcf_path))

  expect_equal(read_vcf_geno(vcf_path, prefer_ds = TRUE)$Ind1, c(0.02, NA))
})

test_that("ds_to_dosage rejects values that are not ALT dosages at the default ploidy", {
  expect_equal(ds_to_dosage(c("0.00", "0.83", ".")), c(0, 0.83, NA))

  expect_error(ds_to_dosage(c("0.5", "0/1")), "Unrecognised DS value")
  expect_error(ds_to_dosage(c("0.5", "2.4")), "0 to 2 dosage range")
  expect_error(ds_to_dosage(c("0.5", "-1")), "0 to 2 dosage range")
})


test_that("a bare . is read as a missing genotype", {
  # "./." is the diploid spelling, "." the VCF spelling for a genotype that was
  # not called at all. Both mean the same thing to a dosage.
  expect_equal(gt_to_dosage(c("0/0", ".", "1/1", "./.")), c(0, NA, 2, NA))

  vcf_path <- gt_vcf_fixture(".")
  on.exit(unlink(vcf_path))
  expect_equal(read_vcf_geno(vcf_path)$Ind1, NA_real_)
})


test_that("a VCF with Windows line endings reads the same as one without", {
  # readLines() accepts LF, CRLF or CR as the terminator whatever mode the
  # connection is opened in, so the carriage returns never reach the parser. This
  # pins that, because the last field of every line is what would break first.
  body <- c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tInd1\tInd2",
    "1\t100\tsnp1\tA\tG\t.\tPASS\t.\tGT\t0/0\t1/1",
    "1\t200\tsnp2\tA\tG\t.\tPASS\t.\tGT\t0/1\t./."
  )

  unix_path <- tempfile(fileext = ".vcf")
  crlf_path <- tempfile(fileext = ".vcf")
  on.exit(unlink(c(unix_path, crlf_path)))

  writeLines(body, unix_path)
  # writeBin rather than writeLines, which would use the platform's own ending
  con <- file(crlf_path, "wb")
  writeBin(charToRaw(paste0(paste(body, collapse = "\r\n"), "\r\n")), con)
  close(con)

  expect_silent(crlf <- read_vcf_geno(crlf_path))
  expect_equal(crlf, read_vcf_geno(unix_path))

  # the final sample column is the one a stray carriage return would land on
  expect_equal(crlf$Ind2, c(2, NA))
})


# Tests: ploidy ----------------------------------------------------------------
#
# Every reader and the writer take ploidy as declared. Dosages run from 0 to ploidy,
# GT calls must carry exactly ploidy alleles, and phased tables get ploidy haplotype
# columns per sample. The default of 2L keeps the diploid behaviour above unchanged.

# A single-marker geno data frame holding each dosage 0 to ploidy, then a missing one
ploidy_geno_fixture <- function(ploidy) {
  dosages <- c(0:ploidy, NA)
  geno <- data.frame(SNP = "snp1", Chromosome = 1, Position = 100, stringsAsFactors = FALSE)
  for (i in seq_along(dosages)) geno[[paste0("Ind", i)]] <- dosages[i]
  geno
}

# The GT calls a written VCF holds for its first record, in sample order
written_calls <- function(path) {
  records <- HapSelect:::read_vcf_records(path)
  unname(records$tab[1, records$sample_cols])
}

test_that("check_ploidy accepts whole numbers of at least 1 and rejects anything else", {
  expect_identical(HapSelect:::check_ploidy(1L), 1L)
  expect_identical(HapSelect:::check_ploidy(2), 2L)
  expect_identical(HapSelect:::check_ploidy(4L), 4L)
  expect_identical(HapSelect:::check_ploidy(6L), 6L)

  for (bad in list(0L, -1L, 2.5, NA, NA_integer_, Inf, c(2L, 4L), "2", integer())) {
    expect_error(HapSelect:::check_ploidy(bad), "ploidy must be a single whole number")
  }
})

test_that("write_vcf_geno writes REF alleles then ALT alleles at every ploidy", {
  expected <- list(
    "1" = c("0", "1", "."),
    "2" = c("0/0", "0/1", "1/1", "./."),
    "3" = c("0/0/0", "0/0/1", "0/1/1", "1/1/1", "././."),
    "4" = c("0/0/0/0", "0/0/0/1", "0/0/1/1", "0/1/1/1", "1/1/1/1", "./././.")
  )

  for (ploidy in 1:4) {
    path <- tempfile(fileext = ".vcf")
    HapSelect:::write_vcf_geno(ploidy_geno_fixture(ploidy), path, ploidy = ploidy)
    expect_equal(written_calls(path), expected[[as.character(ploidy)]], info = paste("ploidy", ploidy))
    unlink(path)
  }
})

test_that("write_vcf_geno rejects dosages the declared ploidy cannot hold", {
  geno <- data.frame(SNP = "snp1", Chromosome = 1, Position = 100, Ind1 = 0, stringsAsFactors = FALSE)
  path <- tempfile(fileext = ".vcf")
  on.exit(unlink(path))

  geno$Ind1 <- 3
  expect_error(HapSelect:::write_vcf_geno(geno, path), "0 to 2, or NA, for ploidy 2")
  geno$Ind1 <- 5
  expect_error(HapSelect:::write_vcf_geno(geno, path, ploidy = 4L), "0 to 4, or NA, for ploidy 4")
  geno$Ind1 <- 1.5
  expect_error(HapSelect:::write_vcf_geno(geno, path, ploidy = 4L), "whole numbers")
  geno$Ind1 <- -1
  expect_error(HapSelect:::write_vcf_geno(geno, path, ploidy = 4L), "whole numbers")
})

test_that("write_vcf_geno and read_vcf_geno round-trip dosages at every ploidy", {
  for (ploidy in c(1L, 2L, 3L, 4L, 6L)) {
    geno <- ploidy_geno_fixture(ploidy)
    path <- tempfile(fileext = ".vcf")
    HapSelect:::write_vcf_geno(geno, path, ploidy = ploidy)

    observed <- read_vcf_geno(path, ploidy = ploidy)
    expect_equal(unlist(observed[, -(1:3)]), unlist(geno[, -(1:3)]), info = paste("ploidy", ploidy))
    unlink(path)
  }
})

test_that("gt_to_dosage counts ALT alleles in triploid calls", {
  expect_equal(gt_to_dosage(c("0/0/0", "0/0/1", "1|1|0", "1/1/1"), ploidy = 3L), c(0, 1, 2, 3))
})

test_that("gt_to_dosage counts ALT alleles in tetraploid calls, whatever the separators", {
  expect_equal(
    gt_to_dosage(c("0/0/0/0", "0/0/0/1", "0/1/0/1", "1|1|1|0", "1/1/1/1"), ploidy = 4L),
    c(0, 1, 2, 3, 4)
  )
  # A partly phased call is still a count of ALT alleles
  expect_equal(gt_to_dosage("0/1|1/0", ploidy = 4L), 2)
})

test_that("gt_to_dosage reads a call with any unknown allele as NA", {
  expect_equal(gt_to_dosage(c("0/.", "./1", "1|."), ploidy = 2L), c(NA_real_, NA_real_, NA_real_))
  expect_equal(gt_to_dosage(c("0/0/./1", "./././.", ".", "0/0/1/1"), ploidy = 4L),
               c(NA, NA, NA, 2))
  expect_equal(gt_to_dosage(c(".", "0/0/1"), ploidy = 3L), c(NA, 1))
})

test_that("gt_to_dosage errors when a call does not carry ploidy alleles", {
  expect_error(gt_to_dosage("0/0/1/1", ploidy = 2L), "wrong number of alleles for ploidy 2")
  expect_error(gt_to_dosage("0/1", ploidy = 4L), "wrong number of alleles for ploidy 4")
  expect_error(gt_to_dosage("0/0/1", ploidy = 4L), "0/0/1", fixed = TRUE)
  # The allele count applies to a partly missing call too
  expect_error(gt_to_dosage("./.", ploidy = 4L), "wrong number of alleles for ploidy 4")
})

test_that("gt_to_dosage errors on multi-allelic and malformed calls at any ploidy", {
  expect_error(gt_to_dosage("0/0/1/2", ploidy = 4L), "multi-allelic calls are not supported")
  expect_error(gt_to_dosage("0/2/1", ploidy = 3L), "Unrecognised GT call")
  expect_error(gt_to_dosage(c("0/0", NA)), "Unrecognised GT call")
  expect_error(gt_to_dosage(c("0/0", "")), "Unrecognised GT call")
})

test_that("read_vcf_geno names the file when its calls do not match the declared ploidy", {
  vcf_path <- gt_vcf_fixture("0/0/1/1")
  on.exit(unlink(vcf_path))

  expect_error(read_vcf_geno(vcf_path), "wrong number of alleles for ploidy 2")
  expect_error(read_vcf_geno(vcf_path), vcf_path, fixed = TRUE)
  expect_equal(read_vcf_geno(vcf_path, ploidy = 4L)$Ind1, 2)
})

test_that("ds_to_dosage bounds DS by the declared ploidy", {
  expect_equal(ds_to_dosage(c("0.2", "3.6", "4"), ploidy = 4L), c(0.2, 3.6, 4))
  expect_error(ds_to_dosage("4.2", ploidy = 4L), "0 to 4 dosage range for ploidy 4")
  expect_error(ds_to_dosage("2.4"), "0 to 2 dosage range for ploidy 2")
  expect_error(ds_to_dosage("-0.1", ploidy = 4L), "0 to 4 dosage range")
})

test_that("read_vcf_geno passes ploidy to the DS range check", {
  vcf_path <- ds_vcf_fixture(c("0/0/0/1:0.9", "0/1/1/1:3.4"))
  on.exit(unlink(vcf_path))

  expect_equal(read_vcf_geno(vcf_path, prefer_ds = TRUE, ploidy = 4L)$Ind1, c(0.9, 3.4))
  expect_error(read_vcf_geno(vcf_path, prefer_ds = TRUE), "0 to 2 dosage range")
})

test_that("gt_to_haplotypes splits triploid and tetraploid phased calls", {
  expect_equal(
    gt_to_haplotypes(c("0|1|1", "1|0|0"), ploidy = 3L),
    matrix(c(0L, 1L, 1L, 1L, 0L, 0L), ncol = 3, byrow = TRUE)
  )
  expect_equal(
    gt_to_haplotypes(c("1|0|0|1", "0|0|0|0", "1|0|0|1"), ploidy = 4L),
    matrix(c(1L, 0L, 0L, 1L, 0L, 0L, 0L, 0L, 1L, 0L, 0L, 1L), ncol = 4, byrow = TRUE)
  )
})

test_that("gt_to_haplotypes reads haploid calls, which have nothing to phase", {
  expect_equal(gt_to_haplotypes(c("0", "1", "1"), ploidy = 1L), matrix(c(0L, 1L, 1L), ncol = 1))
})

test_that("gt_to_haplotypes rejects polyploid calls that are not fully phased and complete", {
  # Unphased, partly phased, and unphased homozygous calls are all rejected
  expect_error(gt_to_haplotypes("0/1/1", ploidy = 3L), "Expected phased calls of 3 alleles")
  expect_error(gt_to_haplotypes("0|1/1|0", ploidy = 4L), "Expected phased calls of 4 alleles")
  expect_error(gt_to_haplotypes("0/0/0/0", ploidy = 4L), "Expected phased calls of 4 alleles")

  expect_error(gt_to_haplotypes("0|.|1|1", ploidy = 4L), "0|.|1|1", fixed = TRUE)
  expect_error(gt_to_haplotypes("0|1|1", ploidy = 4L), "Expected phased calls of 4 alleles")
  expect_error(gt_to_haplotypes("0|1|2|1", ploidy = 4L), "Unrecognised GT call")
})

# A phased tetraploid VCF with two samples and three records
tetraploid_phased_fixture <- function() {
  path <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tInd1\tInd2",
    "1\t100\tsnp1\tA\tG\t.\tPASS\t.\tGT\t0|0|0|1\t1|1|1|1",
    "1\t200\tsnp2\tA\tG\t.\tPASS\t.\tGT\t0|1|1|0\t0|0|0|0",
    "2\t100\tsnp3\tA\tG\t.\tPASS\t.\tGT\t1|1|1|0\t1|0|1|0"
  ), path)
  path
}

test_that("read_vcf_phased gives ploidy haplotype columns per sample", {
  vcf_path <- tetraploid_phased_fixture()
  on.exit(unlink(vcf_path))

  observed <- read_vcf_phased(vcf_path, ploidy = 4L)

  expect_equal(colnames(observed),
               c("SNP", "Chromosome", "Position", paste0("Ind1_", 1:4), paste0("Ind2_", 1:4)))
  expect_equal(observed$Ind1_4, c(1L, 0L, 0L))
  expect_equal(observed$Ind2_3, c(1L, 0L, 1L))

  # Read at the default ploidy, the same file names the mismatch and the file
  expect_error(read_vcf_phased(vcf_path), "Expected phased calls of 2 alleles")
  expect_error(read_vcf_phased(vcf_path), vcf_path, fixed = TRUE)
})

test_that("polyploid haplotypes sum to the dosages read from the same VCF", {
  vcf_path <- tetraploid_phased_fixture()
  on.exit(unlink(vcf_path))

  phased <- read_vcf_phased(vcf_path, ploidy = 4L)
  dosage <- read_vcf_geno(vcf_path, ploidy = 4L)

  for (s in c("Ind1", "Ind2")) {
    hap_sum <- Reduce(`+`, phased[paste0(s, "_", 1:4)])
    expect_equal(as.numeric(hap_sum), as.numeric(dosage[[s]]), info = s)
  }
})

test_that("a triploid VCF written as dosages reads as dosages but not as haplotypes", {
  geno <- ploidy_geno_fixture(3L)
  path <- tempfile(fileext = ".vcf")
  on.exit(unlink(path))
  HapSelect:::write_vcf_geno(geno, path, ploidy = 3L)

  # Written unphased, so the dosage reader accepts it and the phased reader refuses it
  expect_equal(unlist(read_vcf_geno(path, ploidy = 3L)[, -(1:3)]), unlist(geno[, -(1:3)]))
  expect_error(read_vcf_phased(path, ploidy = 3L), "Phase the genotypes first")
})


# Tests: pulling FORMAT fields -------------------------------------------------
#
# read_vcf_field() handles each distinct FORMAT once over whole sample columns, so these
# pin that files mixing FORMATs, orders and dropped trailing values read as before.

# A parsed-VCF stand-in with the given FORMAT per record and cells per sample
field_records <- function(format, ...) {
  cells <- list(...)
  list(tab = cbind(FORMAT = format, do.call(cbind, cells)), sample_cols = names(cells), path = "test.vcf")
}

test_that("read_vcf_field finds the field wherever each record's FORMAT puts it", {
  records <- field_records(
    format = c("GT:DS", "DS:GT", "GT", "GT:DS:GP"),
    A = c("0|1:0.9", "1.2:1|0", "1|1", "0|0:0.1:0.9,0.1,0"),
    B = c("1|1:1.9", "0.1:0|0", "0|1", "1|1:2:0,0,1")
  )

  expect_equal(read_vcf_field(records, "GT"),
               list(A = c("0|1", "1|0", "1|1", "0|0"), B = c("1|1", "0|0", "0|1", "1|1")))
})

test_that("read_vcf_field gives NA where a cell drops the field off its end", {
  # VCF lets trailing values be dropped, so a missing sample under GT:DS may be just ./.
  records <- field_records(format = c("GT:DS", "GT:DS", "GT:DS:GP"),
                           A = c("0|1:0.9", "./.", "1|1:1.8"))

  expect_equal(read_vcf_field(records, "DS")$A, c("0.9", NA, "1.8"))
})

test_that("read_vcf_field returns empty values as they are", {
  records <- field_records(format = "GT:DS:GP", A = c("0|1::0.3", "1|1:1.9:"))
  expect_equal(read_vcf_field(records, "DS")$A, c("", "1.9"))
  expect_equal(read_vcf_field(records, "GP")$A, c("0.3", ""))
})

test_that("read_vcf_field is all or nothing for a field some records lack", {
  records <- field_records(format = c("GT:DS", "GT"), A = c("0|1:0.9", "1|1"))

  expect_null(read_vcf_field(records, "DS", required = FALSE))
  expect_error(read_vcf_field(records, "DS"), "does not include DS")
})

test_that("read_vcf_geno reads a dropped trailing DS as a missing dosage", {
  vcf_path <- ds_vcf_fixture(c("0|1:0.83", "./."))
  on.exit(unlink(vcf_path))

  expect_equal(read_vcf_geno(vcf_path, prefer_ds = TRUE)$Ind1, c(0.83, NA))
})


# Tests: splitting records ----------------------------------------------------
#
# read_vcf_records() checks every record has as many fields as the #CHROM header names
# before binding them, since rbind() would otherwise pad a short record with its own
# values. These pin that a short or long record is a clear error instead.

# A one-sample VCF whose record lines are passed in as they are
record_vcf_fixture <- function(records) {
  path <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tInd1",
               records), path)
  path
}

good_record <- "1\t100\tsnp1\tA\tG\t.\tPASS\t.\tGT\t0/1"

test_that("a record with too few or too many columns is an error naming the file", {
  short_record <- "1\t200\tsnp2\tA\tG\t.\tPASS\t.\tGT"
  long_record <- paste0(good_record, "\t1/1")

  cases <- list(
    short_middle = c(good_record, short_record, good_record),
    short_last = c(good_record, good_record, short_record),
    long_middle = c(good_record, long_record, good_record)
  )
  for (name in names(cases)) {
    path <- record_vcf_fixture(cases[[name]])
    expect_error(read_vcf_geno(path), path, fixed = TRUE, info = name)
    expect_error(read_vcf_geno(path), "#CHROM header names", info = name)
    unlink(path)
  }
})

test_that("record values are kept as their literal text", {
  # "NA" is a real ID here, not a missing one, and a quote in INFO is just a character
  path <- record_vcf_fixture(c(
    "1\t100\tNA\tA\tG\t.\tPASS\tNOTE=\"a b\"\tGT\t0/1",
    "1\t200\tsnp2\tA\tG\t.\tPASS\t.\tGT\t1/1"
  ))
  on.exit(unlink(path))

  records <- HapSelect:::read_vcf_records(path)
  expect_identical(records$map$SNP, c("NA", "snp2"))
  expect_identical(unname(records$tab[1, "INFO"]), "NOTE=\"a b\"")
  expect_equal(read_vcf_geno(path)$Ind1, c(1, 2))
})

test_that("a VCF with a single record reads", {
  path <- record_vcf_fixture(good_record)
  on.exit(unlink(path))

  expect_equal(read_vcf_geno(path)$Ind1, 1)
})


# Progress reporting ------------------------------------------------------------

# A VCF big enough to span several read chunks and several KiB of progress
progress_vcf_lines <- function(n = 120000L) {
  set.seed(7)
  calls <- matrix(sample(c("0/0", "0/1", "1/1", "./."), n * 3, replace = TRUE), ncol = 3)
  c("##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3",
    paste("1", seq_len(n), paste0("snp", seq_len(n)), "A", "G", ".", "PASS", ".", "GT",
          calls[, 1], calls[, 2], calls[, 3], sep = "\t"))
}

# Write lines as BGZF, the blocked gzip bgzip and Beagle write: each block its own gzip member,
# headed by a "BC" extra field giving the member's length, then the standard empty end block
write_bgzf <- function(lines, path, block_bytes = 60000L) {
  text <- charToRaw(paste0(paste(lines, collapse = "\n"), "\n"))
  starts <- seq(1L, length(text), by = block_bytes)
  le <- function(x, size) writeBin(as.integer(x), raw(), size = size, endian = "little")

  con <- file(path, "wb")
  on.exit(close(con), add = TRUE)
  for (start in starts) {
    chunk <- text[start:min(length(text), start + block_bytes - 1L)]
    zlib <- memCompress(chunk, "gzip")
    deflated <- zlib[3:(length(zlib) - 4L)]          # zlib's 2 byte header and adler32 off
    # digest gives the CRC as 8 hex digits, most significant first, and gzip wants it little endian
    crc_hex <- formatC(digest::digest(chunk, algo = "crc32", serialize = FALSE), width = 8, flag = "0")
    crc <- rev(as.raw(strtoi(substring(crc_hex, c(1, 3, 5, 7), c(2, 4, 6, 8)), 16L)))
    header <- c(as.raw(c(0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00)),
                le(18L + length(deflated) + 8L - 1L, 2L))
    writeBin(c(header, deflated, crc, le(length(chunk), 4L)), con)
  }
  writeBin(as.raw(c(0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
                    0x1b, 0x00, 0x03, 0x00, 0, 0, 0, 0, 0, 0, 0, 0)), con)
  invisible(length(text))
}

test_that("vcf_text_size gives the decompressed size of plain, gzip and BGZF files", {
  lines <- progress_vcf_lines(20000L)
  plain <- tempfile(fileext = ".vcf")
  gz <- tempfile(fileext = ".vcf.gz")
  bgz <- tempfile(fileext = ".vcf.gz")
  on.exit(unlink(c(plain, gz, bgz)))

  writeLines(lines, plain)
  con <- gzfile(gz, "w"); writeLines(lines, con); close(con)
  write_bgzf(lines, bgz)

  expect_equal(vcf_text_size(plain), file.size(plain))
  expect_equal(vcf_text_size(gz), file.size(plain))
  expect_equal(vcf_text_size(bgz), file.size(plain))
  # and the BGZF file really is several blocks that read back as the same VCF
  expect_gt(file.size(bgz), 0)
  expect_equal(read_vcf_geno(bgz), read_vcf_geno(plain))
})

test_that("reading a VCF reports its own step, ticking in KiB of text through to the end", {
  path <- tempfile(fileext = ".vcf.gz")
  on.exit(unlink(path))
  write_bgzf(progress_vcf_lines(), path)
  total <- ceiling(vcf_text_size(path) / 1024)

  old <- options(HapSelect.progress_interval = 0)
  on.exit(options(old), add = TRUE)
  events <- with_machine_logging(function() read_vcf_geno(path))
  ticks <- Filter(function(e) identical(e$event, "progress"), events)
  current <- vapply(ticks, function(e) e$current, numeric(1))

  expect_equal(unique(steps(events)), "read_vcf")
  expect_equal(events[[length(events)]]$status, "succeeded")
  expect_equal(ticks[[length(ticks)]]$total, total)
  expect_equal(ticks[[length(ticks)]]$current, total)
  # Progress arrived as the file was read, rather than all at once at the end
  expect_true(any(current > 0 & current < total))
  expect_false(is.unsorted(current))
})

test_that("read_vcf_phased reports the same step", {
  path <- phased_vcf_fixture()
  on.exit(unlink(path))

  events <- with_machine_logging(function() read_vcf_phased(path))

  expect_equal(unique(steps(events)), "read_vcf")
  expect_equal(events[[length(events)]]$status, "succeeded")
})

test_that("chunked reading still finds a header or a second header past the first chunk", {
  lines <- progress_vcf_lines(60000L)
  late_header <- tempfile(fileext = ".vcf")
  two_headers <- tempfile(fileext = ".vcf")
  on.exit(unlink(c(late_header, two_headers)))

  # 60000 meta lines push the header into the second chunk
  writeLines(c(lines[1], rep("##meta=x", 60000L), lines[-1]), late_header)
  expect_equal(nrow(read_vcf_geno(late_header)), 60000L)

  writeLines(c(lines, lines[2]), two_headers)
  expect_error(read_vcf_geno(two_headers), "exactly one #CHROM header")
})


# Edge cases --------------------------------------------------------------------------------

test_that("a VCF with samples but no records reads as no markers", {
  path <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tInd1\tInd2"), path)

  geno <- read_vcf_geno(path)

  expect_equal(nrow(geno), 0)
  expect_named(geno, c("SNP", "Chromosome", "Position", "Ind1", "Ind2"))
})

test_that("unnamed sample columns are written as S1, S2 and so on", {
  geno <- data.frame(SNP = "snp1", Chromosome = 1, Position = 100, a = 0, b = 2)
  names(geno)[4:5] <- ""
  path <- withr::local_tempfile(fileext = ".vcf")

  write_vcf_geno(geno, path)

  expect_named(read_vcf_geno(path)[, 4:5], c("S1", "S2"))
})

test_that("reading positions from a VCF that does not exist names the file", {
  expect_error(read_vcf_positions(file.path(tempdir(), "missing.vcf")), "VCF file not found: .*missing.vcf")
})
