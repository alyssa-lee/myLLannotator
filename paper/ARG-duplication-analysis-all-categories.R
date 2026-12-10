## ARG-duplication-analysis-all-categories.R
## A copy of simple-ARG-duplication-analysis.R by Rohan Maddamsetti, edited so
## that ecological categories are neither merged nor renamed, and so that the
## same analysis is run for several annotations of the same genomes:
##   - Maddamsetti et al. 2024 (rules-based; the reference)
##   - llama3.2:3b, mistral:7b and gemma3:4b (myLLannotator, main environment
##     prompt, temperature 0)
##   - Claude Opus 5.5, medium effort (claude.ai chat given the same environment and lifestyle prompts
##     and input files; results/claude_annotations/, with transcripts)
##
## Changes from simple-ARG-duplication-analysis.R:
##   - No merging of categories (Marine/Freshwater -> Water, Sediment/Soil/
##     Terrestrial -> Earth, Plants/Agriculture/Animals -> Plants & Animals) and
##     no renaming (Anthropogenic -> Human-impacted): all 12 categories are kept.
##     The reference labels are read from data/maddamsetti2024-reference-labels.csv,
##     in which Maddamsetti et al. 2024's "Human-impacted" is already called
##     "Anthropogenic" (made by paper/make_reference_labels.py), so every
##     annotation uses the same category names.
##   - Labels are read with na.strings = "" so that the category "NA" stays the
##     text "NA" instead of becoming R's missing value. As in the original,
##     genomes labelled NA (or with no valid answer, "NoAnnotation") are left
##     out of the per-category analysis.
##   - The alluvial diagram of the original Figure 1A is replaced by one panel
##     per annotation. The lifestyle reannotation (Pathogen, Commensal,
##     Environmental, Endosymbiont) is analyzed the same way, for llama3.2:3b
##     (original and main lifestyle prompts, and without the species name),
##     mistral:7b, gemma3:4b and Claude (Figures 3 and 4, files starting "lifestyle-").
##   - Genomes analyzed: every genome that passed the quality control of
##     Maddamsetti et al. 2024 (rebuilt from genome-assembly-metadata.csv and
##     bad-replicons.csv, minus the Hawkey et al. 2022 overlaps), not only those
##     in File S3. File S3 holds the QC-passed genomes to which the rules-based
##     reference gave an environment category, so an annotation that gives a
##     category where the reference says NA now contributes those genomes too.
##     For the reference itself the analyzed genomes are exactly File S3.
##   - The tables behind every panel are written as Source Data.
##   - Every axis of proportions starts at 0, and each panel reports the number
##     of genomes it covers (n).
##   - all-proteins.csv (36 GB) is filtered in chunks, so it is never held in
##     memory as a whole.
##   - Statistical tests with p-values were added (see "Statistical tests" below).
## The confidence intervals are unchanged: normal-approximation 95% intervals
## for the proportion of isolates in each category.
##
## Statistical tests, for each annotation and for each feature (isolates with
## duplicated ARGs, with singleton ARGs, with any duplicated gene):
##   - overall: chi-squared test of independence between category and whether
##     an isolate has the feature (are the proportions equal across categories?);
##   - per category: two-sided Fisher's exact test of that category against all
##     other categories, with the odds ratio and its 95% confidence interval;
##     p-values are adjusted for the number of categories with the
##     Benjamini-Hochberg method (q). (Significance is not marked in the
##     figures; it is reported in the tables and belongs in the figure captions.);
##   - between annotations: Pearson and Spearman correlations of the per-category
##     log odds ratios of each annotation with those of Maddamsetti et al. 2024,
##     to compare effect sizes across annotations.
## 95% confidence intervals are reported for every estimate: each proportion
## (normal approximation, as in the original), each odds ratio (Fisher's exact
## test), each Pearson correlation (Fisher's z), and each annotation's agreement
## with Maddamsetti et al. 2024 (Wilson).
##
## Run from the paper/ folder of the repository:
##     cd paper && Rscript ARG-duplication-analysis-all-categories.R
## Needs data/Maddamsetti2024/duplicate-proteins.csv and all-proteins.csv from
## the Maddamsetti et al. 2024 data (https://rutgers.box.com/v/myLLannotator-data).
## Outputs go to paper/results/ARG_analysis/.

library(tidyverse)
library(cowplot)
library(data.table)
library(stringi)
library(ggalluvial)

################################################################################
## Input and output files.

genomes.file <- "../data/Maddamsetti2024/FileS3-Complete-Genomes-with-Duplicated-ARG-annotation.csv"
duplicate.proteins.file <- "../data/Maddamsetti2024/duplicate-proteins.csv"
all.proteins.file <- "../data/Maddamsetti2024/all-proteins.csv"
out.dir <- "results/ARG_analysis"
## Quality control of Maddamsetti et al. 2024: complete genomes with no gaps
## (genome-assembly-metadata.csv), minus genomes in which a plasmid is longer
## than the chromosome (bad-replicons.csv), minus the genomes that overlap the
## Hawkey et al. 2022 clinical validation data. File S3 is these genomes with an
## environment category; the analysis uses all QC-passed genomes.
genome.metadata.file <- "../data/Maddamsetti2024/genome-assembly-metadata.csv"
bad.replicons.file <- "../data/Maddamsetti2024/bad-replicons.csv"
## singleton ARGs of every QC-passed genome (a superset of the File S3 genomes)
singleton.cache <- file.path(out.dir, "singleton-ARG-proteins-QC-genomes.csv")

## name shown in the figures = file with Annotation_Accession and Annotation columns
annotation.files <- c(
    "Maddamsetti et al. 2024" = "../data/maddamsetti2024-reference-labels.csv",
    "llama3.2:3b" = "results/runs/llama3.2_3b_temp0_seed1_rep1.csv",
    "mistral:7b" = "results/runs/mistral_7b_temp0_seed1_rep1.csv",
    "gemma3:4b" = "results/runs/gemma3_4b_temp0_seed1_rep1.csv",
    "Claude keyword script" = "results/claude_annotations/gbk-annotation-table-labeled-environment-category-claude-2026-12-10.csv")

## lifestyle annotations (main lifestyle prompt unless noted), made on all
## 25,221 genomes so that every QC-passed genome has one
lifestyle.annotation.files <- c(
    "llama3.2:3b, original prompt" = "results/runs/lifestyle_all_genomes_original_prompt_with_typos_llama3.2_3b_temp0_seed1_rep1.csv",
    "llama3.2:3b" = "results/runs/lifestyle_all_genomes_main_prompt_llama3.2_3b_temp0_seed1_rep1.csv",
    "mistral:7b" = "results/runs/lifestyle_all_genomes_main_prompt_mistral_7b_temp0_seed1_rep1.csv",
    "gemma3:4b" = "results/runs/lifestyle_all_genomes_main_prompt_gemma3_4b_temp0_seed1_rep1.csv",
    "llama3.2:3b, without species name" = "results/runs/lifestyle_all_genomes_prompt_no_species_llama3.2_3b_temp0_seed1_rep1.csv",
    "Claude keyword script" = "results/claude_annotations/lifestyle-annotation-output-all-genomes-claude-2026-12-10.csv")
lifestyle.main <- "llama3.2:3b"   # the lifestyle annotations are compared with this one
## annotations shown in the lifestyle figures (all are in the tables and tests)
lifestyle.figure.names <- setdiff(names(lifestyle.annotation.files), "llama3.2:3b, original prompt")
annotation.files.reference <- annotation.files[["Maddamsetti et al. 2024"]]


dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

################################################################################
## Regular expressions used in this analysis (unchanged).

## antibiotic-specific keywords.
chloramphenicol.keywords <- "chloramphenicol|Chloramphenicol"
tetracycline.keywords <- "tetracycline efflux|Tetracycline efflux|TetA|Tet(A)|tetA|tetracycline-inactivating"
MLS.keywords <- "macrolide|lincosamide|streptogramin"
multidrug.keywords <- "Multidrug resistance|multidrug resistance|antibiotic resistance"
beta.lactam.keywords <- "lactamase|LACTAMASE|beta-lactam|oxacillinase|carbenicillinase|betalactam\\S*"
glycopeptide.keywords <- "glycopeptide resistance|VanZ|vancomycin resistance|VanA|VanY|VanX|VanH|streptothricin N-acetyltransferase"
polypeptide.keywords <- "bacitracin|polymyxin B|phosphoethanolamine transferase|phosphoethanolamine--lipid A transferase"
diaminopyrimidine.keywords <- "trimethoprim|dihydrofolate reductase|dihydropteroate synthase"
sulfonamide.keywords <- "sulfonamide|Sul1|sul1|sulphonamide"
quinolone.keywords <- "quinolone|Quinolone|oxacin|qnr|Qnr"
aminoglycoside.keywords <- "Aminoglycoside|aminoglycoside|streptomycin|Streptomycin|kanamycin|Kanamycin|tobramycin|Tobramycin|gentamicin|Gentamicin|neomycin|Neomycin|16S rRNA (guanine(1405)-N(7))-methyltransferase|23S rRNA (adenine(2058)-N(6))-methyltransferase|spectinomycin 9-O-adenylyltransferase|Spectinomycin 9-O-adenylyltransferase|Rmt"
macrolide.keywords <- "macrolide|ketolide|Azithromycin|azithromycin|Clarithromycin|clarithromycin|Erythromycin|erythromycin|Erm|EmtA"
antimicrobial.keywords <- "QacE|Quaternary ammonium|quaternary ammonium|Quarternary ammonium|quartenary ammonium|fosfomycin|ribosomal protection|rifampin ADP-ribosyl|azole resistance|antimicrob\\S*"

antibiotic.keywords <- paste(chloramphenicol.keywords, tetracycline.keywords, MLS.keywords, multidrug.keywords,
    beta.lactam.keywords, glycopeptide.keywords, polypeptide.keywords, diaminopyrimidine.keywords,
    sulfonamide.keywords, quinolone.keywords, aminoglycoside.keywords, macrolide.keywords, antimicrobial.keywords, sep="|")


################################################################################
## Functions

## return the first column for several tables.
## shows the number of isolates in each category.
make.isolate.totals.col <- function(gbk.annotation) {
    isolate.totals <- gbk.annotation %>%
        group_by(Annotation) %>%
        summarize(total_isolates = n()) %>%
        arrange(desc(total_isolates))
    return(isolate.totals)
}


## Read one annotation of the genomes, without merging or renaming categories.
read.gbk.annotation <- function(annotation.path, genomes) {
    annotation.path %>%
        ## na.strings = "": keep the category "NA" as text.
        read.csv(na.strings = "") %>%
        as_tibble() %>%
        select(Annotation_Accession, Annotation) %>%
        ## only the analyzed (QC-passed) genomes.
        inner_join(genomes, by = "Annotation_Accession") %>%
        ## As in the original, genomes without a usable category are not
        ## analyzed: NA (not enough information) and NoAnnotation (no valid answer).
        filter(!(Annotation %in% c("NA", "NoAnnotation")), !is.na(Annotation))
}


## Normal-approximation confidence intervals (unchanged).
calc.isolate.confints <- function(df) {
    df %>%
        ## use the normal approximation for binomial proportion conf.ints
        mutate(se = sqrt(p*(1-p)/total_isolates)) %>%
        ## See Wikipedia reference:
        ## https://en.wikipedia.org/wiki/Binomial_proportion_confidence_interval
        mutate(Left = p - 1.96*se) %>%
        mutate(Right = p + 1.96*se) %>%
        ## truncate confidence limits to interval [0,1].
        rowwise() %>% mutate(Left = max(0, Left)) %>%
        rowwise() %>% mutate(Right = min(1, Right)) %>%
        ungroup() %>%
        ## Sort every table by the total number of isolates.
        arrange(desc(total_isolates))
}


## Proportion of isolates in each category that have at least one protein in
## `proteins` (duplicated ARGs: Table S1; singleton ARGs: Table S2; duplicated
## genes: Table S3).
make.isolate.table <- function(gbk.annotation, proteins, count.column) {
    category.counts <- proteins %>%
        ## next two lines is to count isolates rather than genes
        select(Annotation_Accession, Annotation) %>%
        distinct() %>%
        count(Annotation, name = count.column)

    make.isolate.totals.col(gbk.annotation) %>%
        left_join(category.counts, by = "Annotation") %>%
        mutate(across(all_of(count.column), ~ replace_na(.x, 0))) %>%
        mutate(p = .data[[count.column]] / total_isolates) %>%
        calc.isolate.confints()
}


make.confint.figure.panel <- function(Table, category.order, title, x.min, x.max,
                                      no.category.label = FALSE) {
    Fig.panel <- Table %>%
        mutate(Annotation = factor(Annotation, levels = rev(category.order))) %>%
        ggplot(aes(y = Annotation, x = p)) +
        geom_point(size=1) +
        ylab("") +
        xlab("Proportion of Isolates") +
        theme_classic() +
        ggtitle(title) +
        ## plot CIs.
        geom_errorbar(aes(xmin=Left,xmax=Right), width=0.2, linewidth=0.2, orientation = "y") +
        ## every panel in a row shares the same x-axis (from 0, or zoomed to the data).
        scale_x_continuous(limits = c(x.min, x.max), expand = expansion(mult = c(0, 0.02))) +
        scale_y_discrete(drop = FALSE) +
        theme(plot.title = element_text(size = 9),
              ## room on the right so the last x-axis label is not cut off
              plot.margin = margin(5.5, 16, 5.5, 5.5))

    if (no.category.label)
        Fig.panel <- Fig.panel +
            theme(axis.text.y=element_blank())

    return(Fig.panel)
}


################################################################################
## Set up the key data structures for the analysis.

## the genomes analyzed in Maddamsetti et al. 2024, with their organism details
genomes <- read.csv(genomes.file, na.strings = "") %>%
    as_tibble() %>%
    select(Annotation_Accession, Organism, Strain, Genus)

## the genomes that passed quality control (as in ARG-duplication-analysis.R of
## Maddamsetti et al. 2024), without the Hawkey et al. 2022 overlaps.
Hawkey.overlaps <- c(
    "GCF_016126855.1_ASM1612685v1", "GCF_015476295.1_ASM1547629v1", "GCF_015325925.1_ASM1532592v1",
    "GCF_015999425.1_ASM1599942v1", "GCF_015999405.1_ASM1599940v1", "GCF_017584065.1_ASM1758406v1",
    "GCF_904864465.1_INF298", "GCF_904864595.1_INF333", "GCF_904866485.1_KSB1_1H", "GCF_904863335.1_KSB1_5B",
    "GCF_904863225.1_KSB1_6J", "GCF_904866475.1_KSB2_9B", "GCF_904863435.1_KSB1_1B")
qc.genomes <- read.csv(genome.metadata.file) %>%
    as_tibble() %>%
    select(Annotation_Accession) %>%
    anti_join(read.csv(bad.replicons.file), by = "Annotation_Accession") %>%
    filter(!(Annotation_Accession %in% Hawkey.overlaps))
## check: File S3 is exactly the QC-passed genomes with a reference category.
stopifnot(all(genomes$Annotation_Accession %in% qc.genomes$Annotation_Accession))
cat("Genomes passing QC, without Hawkey et al. 2022 overlaps:", nrow(qc.genomes),
    "(File S3:", nrow(genomes), ")\n")

## Number of analyzed genomes per annotation, and how many are not in File S3
## (genomes the reference labels NA but this annotation gives a category).
## Supplementary table: number of QC-passed genomes in each category for each
## annotation (columns), including the genomes not analyzed (NA, NoAnnotation),
## the number analyzed, and how many of those Maddamsetti et al. 2024 labels NA
## (the analyzed genomes that are not in File S3).
category.count.table <- function(annotation.files, category.order, out.file) {
    labels <- imap(annotation.files, function(path, name)
        read.csv(path, na.strings = "") %>%
            as_tibble() %>%
            select(Annotation_Accession, Annotation) %>%
            inner_join(qc.genomes, by = "Annotation_Accession") %>%
            mutate(Annotation = replace_na(Annotation, "NoAnnotation")))
    reference.NA <- read.csv(annotation.files.reference, na.strings = "") %>%
        filter(Annotation == "NA") %>%
        pull(Annotation_Accession)
    rows <- c(category.order, "NA", "NoAnnotation")
    counts <- map_dfc(labels, function(x) {
        n <- table(factor(x$Annotation, levels = rows))
        analyzed <- x %>% filter(!(Annotation %in% c("NA", "NoAnnotation")))
        c(as.integer(n), nrow(analyzed),
          sum(analyzed$Annotation_Accession %in% reference.NA), nrow(x))
    })
    table.out <- bind_cols(
        tibble(Category = c(rows[seq_along(category.order)], "NA (not analyzed)",
                            "NoAnnotation (no valid answer; not analyzed)", "Analyzed (total of the categories)",
                            "Analyzed genomes labeled NA by Maddamsetti et al. 2024", "QC-passed genomes annotated")),
        counts)
    write.csv(table.out, file.path(out.dir, out.file), row.names = FALSE)
    cat("\nGenomes per category (", out.file, "):\n", sep = "")
    print(as.data.frame(table.out))
    table.out
}

report.genomes <- function(annotations) {
    counts <- map_dfr(annotations, ~ tibble(analyzed = nrow(.x),
                                            in_File_S3 = sum(.x$Annotation_Accession %in% genomes$Annotation_Accession),
                                            not_in_File_S3 = analyzed - in_File_S3), .id = "annotation")
    print(as.data.frame(counts))
    counts
}

annotations <- map(annotation.files, read.gbk.annotation, genomes = qc.genomes)
cat("Genomes analyzed per annotation (of", nrow(qc.genomes), "QC-passed genomes):\n")
genome.counts <- report.genomes(annotations)
write.csv(genome.counts, file.path(out.dir, "genomes-analyzed-per-annotation.csv"), row.names = FALSE)
## check: for the reference, the analyzed genomes are exactly File S3.
stopifnot(setequal(annotations[["Maddamsetti et al. 2024"]]$Annotation_Accession, genomes$Annotation_Accession))

## Agreement of each annotation with Maddamsetti et al. 2024, on the genomes
## that both annotate (agreement.with is defined further down, so call it there).
## Categories are always shown in the order of their size in Maddamsetti et al. 2024.
category.order <- make.isolate.totals.col(annotations[["Maddamsetti et al. 2024"]])$Annotation
category.counts <- category.count.table(annotation.files, category.order, "TableS-genomes-per-category.csv")

## Duplicated proteins (no annotation yet).
duplicate.proteins <- data.table::fread(duplicate.proteins.file, drop = "sequence") %>%
    as_tibble()
duplicate.ARGs <- duplicate.proteins %>%
    filter(str_detect(product, antibiotic.keywords))

## Singleton ARGs (no annotation yet). For speed, reload them from disk if they
## were filtered before, otherwise filter all proteins (slow).
if (file.exists(singleton.cache)) {
    singleton.ARGs <- data.table::fread(singleton.cache) %>% as_tibble()
} else {
    ## all-proteins.csv is too large (36 GB) to load at once, so keep only the
    ## singleton ARGs of the QC-passed genomes, one chunk of rows at a time.
    ## THIS STEP IS SLOW.
    keep.singleton.ARGs <- function(chunk, pos) {
        chunk %>%
            filter(count == 1,
                   Annotation_Accession %in% qc.genomes$Annotation_Accession,
                   stri_detect_regex(product, antibiotic.keywords))
    }
    singleton.ARGs <- readr::read_csv_chunked(
        all.proteins.file,
        callback = readr::DataFrameCallback$new(keep.singleton.ARGs),
        chunk_size = 1e6,
        col_types = readr::cols(sequence = readr::col_skip(), product = readr::col_character(),
                                Annotation_Accession = readr::col_character(), .default = readr::col_double()),
        progress = FALSE)
    write.csv(singleton.ARGs, singleton.cache, row.names = FALSE)
}
## drop any annotation columns, so each annotation can be joined on
singleton.ARGs <- singleton.ARGs %>%
    select(-any_of(c("Annotation", "host", "isolation_source", "Organism", "Strain", "Genus", "hasDuplicatedARGs")))


################################################################################
## Functions for tables, tests and figures, used for both the environment and
## the lifestyle annotations.

## Tables S1-S3 for every annotation.
make.tables <- function(annotations) {
    map(annotations, function(gbk.annotation) {
        with.annotation <- function(proteins)
            inner_join(proteins, gbk.annotation %>% select(Annotation_Accession, Annotation),
                       by = "Annotation_Accession")
        list(
            ## Table S1: isolates with duplicated ARGs
            S1 = make.isolate.table(gbk.annotation, with.annotation(duplicate.ARGs), "isolates_with_duplicated_ARGs"),
            ## Table S2: isolates with singleton ARGs (control)
            S2 = make.isolate.table(gbk.annotation, with.annotation(singleton.ARGs), "isolates_with_singleton_ARGs"),
            ## Table S3: isolates with duplicated genes (control)
            S3 = make.isolate.table(gbk.annotation, with.annotation(duplicate.proteins), "isolates_with_duplicated_genes"))
    })
}

## One feature (a Table S1-S3) of one annotation: an overall chi-squared test,
## and per category a Fisher's exact test against all other categories.
test.feature <- function(tab, count.column) {
    has <- tab[[count.column]]
    total <- tab$total_isolates
    overall <- suppressWarnings(chisq.test(rbind(has, total - has)))
    per.category <- map_dfr(seq_len(nrow(tab)), function(i) {
        m <- matrix(c(has[i], total[i] - has[i],
                      sum(has[-i]), sum(total[-i]) - sum(has[-i])), nrow = 2, byrow = TRUE)
        ft <- fisher.test(m)
        tibble(Annotation = tab$Annotation[i], total_isolates = total[i], with_feature = has[i],
               proportion = has[i] / total[i],
               ## same normal-approximation 95% CI as the error bars in the figures
               proportion_ci_low = tab$Left[i], proportion_ci_high = tab$Right[i],
               proportion_in_other_categories = sum(has[-i]) / sum(total[-i]),
               odds_ratio = unname(ft$estimate),
               odds_ratio_ci_low = ft$conf.int[1], odds_ratio_ci_high = ft$conf.int[2],
               p = ft$p.value)
    }) %>%
        mutate(q = p.adjust(p, method = "BH"),
               direction = ifelse(odds_ratio > 1, "enriched", "depleted"))
    list(overall = tibble(chi_squared = unname(overall$statistic), df = unname(overall$parameter),
                          p = overall$p.value, n_isolates = sum(total), n_with_feature = sum(has)),
         per.category = per.category)
}

features <- c(S1 = "isolates_with_duplicated_ARGs", S2 = "isolates_with_singleton_ARGs",
              S3 = "isolates_with_duplicated_genes")
feature.names <- c(S1 = "duplicated ARGs (D-ARGs)", S2 = "singleton ARGs (S-ARGs)",
                   S3 = "any duplicated gene (D-genes)")

## Run every test for every annotation, write the results (file names start
## with `prefix`) and print a summary. Returns the per-category results.
run.tests <- function(tables, prefix) {
    tests <- imap(tables, function(tab, name) imap(features, function(col, t) test.feature(tab[[t]], col)))
    overall.tests <- imap_dfr(tests, function(x, name) imap_dfr(x, function(y, t)
        mutate(y$overall, annotation = name, feature = feature.names[[t]], .before = 1)))
    category.tests <- imap_dfr(tests, function(x, name) imap_dfr(x, function(y, t)
        mutate(y$per.category, annotation = name, feature = feature.names[[t]], .before = 1)))
    write.csv(overall.tests, file.path(out.dir, paste0(prefix, "statistical-tests-overall.csv")), row.names = FALSE)
    write.csv(category.tests, file.path(out.dir, paste0(prefix, "statistical-tests-per-category.csv")), row.names = FALSE)

    cat("\nOverall chi-squared tests (are the proportions equal across categories?):\n")
    print(overall.tests %>% mutate(p = signif(p, 3), chi_squared = round(chi_squared, 1)) %>% as.data.frame())

    cat("\nCategories enriched or depleted for duplicated ARGs (Fisher's exact test, BH-adjusted q < 0.05);",
        "proportion with D-ARGs and odds ratio vs all other categories, each with its 95% CI:\n")
    print(category.tests %>% filter(feature == feature.names[["S1"]], q < 0.05) %>%
              transmute(annotation, Annotation, direction, n = total_isolates,
                        proportion = sprintf("%.3f (%.3f-%.3f)", proportion, proportion_ci_low, proportion_ci_high),
                        odds_ratio = sprintf("%.2f (%.2f-%.2f)", odds_ratio, odds_ratio_ci_low, odds_ratio_ci_high),
                        p = signif(p, 3), q = signif(q, 3)) %>%
              as.data.frame())
    category.tests
}

## Source Data: one CSV per table, with all annotations.
write.source.data <- function(tables, prefix) {
    for (t in c("S1", "S2", "S3")) {
        source.data <- imap_dfr(tables, ~ mutate(.x[[t]], annotation = .y, .before = 1))
        write.csv(source.data, file.path(out.dir, paste0(prefix, "Table", t, "-all-annotations.csv")), row.names = FALSE)
    }
}

## Agreement of every annotation with one of them (95% Wilson confidence
## interval, from prop.test without continuity correction), on the genomes that
## both categorize.
agreement.with <- function(annotations, reference.name, out.file) {
    reference <- annotations[[reference.name]]
    agreement <- map_dfr(names(annotations), function(name) {
        both <- inner_join(reference, annotations[[name]], by = "Annotation_Accession", suffix = c(".ref", ".other"))
        k <- sum(both$Annotation.ref == both$Annotation.other)
        n <- nrow(both)
        ci <- prop.test(k, n, correct = FALSE)$conf.int
        cat(sprintf("%-40s agrees with %s on %d of %d genomes (%.1f%%, 95%% CI %.1f-%.1f%%)\n",
                    name, reference.name, k, n, 100 * k / n, 100 * ci[1], 100 * ci[2]))
        tibble(annotation = name, compared_with = reference.name, n_genomes = n, n_agree = k, agreement = k / n,
               agreement_ci_low = ci[1], agreement_ci_high = ci[2])
    })
    write.csv(agreement, file.path(out.dir, out.file), row.names = FALSE)
    agreement
}

## One row of panels (one per annotation) for one feature; all panels share
## the same x-axis, starting at 0 (from.zero = TRUE) or zoomed to the range of
## the confidence intervals, so small differences near 1 are visible.
make.figure.row <- function(tables, t, what, category.order, from.zero = TRUE) {
    lo <- min(map_dbl(tables, ~ min(.x[[t]]$Left)))
    hi <- max(map_dbl(tables, ~ max(.x[[t]]$Right)))
    if (from.zero) {
        x.min <- 0
        x.max <- min(1, hi * 1.05)
    } else {
        pad <- 0.05 * (hi - lo)
        x.min <- max(0, lo - pad)
        x.max <- min(1, hi + pad)
    }
    panels <- imap(tables, function(tab, name) {
        n <- sum(tab[[t]]$total_isolates)
        make.confint.figure.panel(tab[[t]], category.order,
                                  paste0(what, "\n", name, "\n(n = ", format(n, big.mark = ","), " genomes)"), x.min, x.max,
                                  no.category.label = FALSE)
    })
    plot_grid(plotlist = panels, nrow = 1)
}


################################################################################
## Environment annotations.

cat("\n==================== ENVIRONMENT ANNOTATIONS ====================\n")
agreement <- agreement.with(annotations, "Maddamsetti et al. 2024", "agreement-with-Maddamsetti2024.csv")
tables <- make.tables(annotations)
category.tests <- run.tests(tables, prefix = "")
write.source.data(tables, prefix = "")

## Do the annotations give the same effect sizes? Correlate each annotation's
## per-category log odds ratios with those of Maddamsetti et al. 2024.
effect.size.agreement <- category.tests %>%
    filter(is.finite(log(odds_ratio))) %>%
    select(annotation, feature, Annotation, odds_ratio) %>%
    group_by(feature) %>%
    group_modify(function(d, key) {
        ref <- d %>% filter(annotation == "Maddamsetti et al. 2024") %>% select(Annotation, ref_or = odds_ratio)
        d %>% filter(annotation != "Maddamsetti et al. 2024") %>%
            inner_join(ref, by = "Annotation") %>%
            group_by(annotation) %>%
            summarize(n_categories = n(),
                      pearson_r_log_odds_ratio = cor(log(odds_ratio), log(ref_or)),
                      pearson_r_ci_low = cor.test(log(odds_ratio), log(ref_or))$conf.int[1],
                      pearson_r_ci_high = cor.test(log(odds_ratio), log(ref_or))$conf.int[2],
                      pearson_p = cor.test(log(odds_ratio), log(ref_or))$p.value,
                      spearman_rho = cor(odds_ratio, ref_or, method = "spearman"),
                      spearman_p = suppressWarnings(cor.test(odds_ratio, ref_or, method = "spearman"))$p.value,
                      .groups = "drop")
    }) %>% ungroup()
write.csv(effect.size.agreement, file.path(out.dir, "effect-size-agreement-with-Maddamsetti2024.csv"), row.names = FALSE)
cat("\nAgreement of per-category effect sizes (log odds ratios) with Maddamsetti et al. 2024:\n")
print(effect.size.agreement %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame())

## Figure 1: duplicated ARGs (D-ARGs) per category, for every annotation.
## Each figure is saved twice: x-axis from 0, and zoomed to the data ("-zoomed").
for (from.zero in c(TRUE, FALSE)) {
suffix <- if (from.zero) "" else "-zoomed"
Fig1 <- make.figure.row(tables, "S1", "D-ARGs", category.order, from.zero)
ggsave(file.path(out.dir, paste0("Fig1-D-ARGs-all-annotations", suffix, ".pdf")), Fig1, height = 3.4, width = 16)

## Figure 2: controls. All duplicated genes (D-genes) and singleton ARGs (S-ARGs).
Fig2 <- plot_grid(make.figure.row(tables, "S3", "All D-genes", category.order, from.zero),
                  make.figure.row(tables, "S2", "S-ARGs", category.order, from.zero),
                  labels = c("A", "B"), nrow = 2)
ggsave(file.path(out.dir, paste0("Fig2-controls-all-annotations", suffix, ".pdf")), Fig2, height = 6.8, width = 16)
}


## Figure 5 (environment) and Figure 6 (lifestyle): alluvial plots of how the
## genomes in each category of a reference annotation are labelled by each
## other annotation, for all QC-passed genomes (NA and NoAnnotation included,
## as categories of their own). Flows are coloured by the reference category;
## strata are in the same order on both axes (by size in the reference, then NA).
read.raw.labels <- function(path)
    read.csv(path, na.strings = "") %>%
        as_tibble() %>%
        select(Annotation_Accession, Annotation) %>%
        inner_join(qc.genomes, by = "Annotation_Accession") %>%
        mutate(Annotation = replace_na(Annotation, "NoAnnotation"))
make.alluvial.panel <- function(files, reference.name, name, levels, colors, prefix) {
    flows <- read.raw.labels(files[[reference.name]]) %>%
        inner_join(read.raw.labels(files[[name]]), by = "Annotation_Accession",
                   suffix = c(".ref", ".new")) %>%
        count(Reference = factor(Annotation.ref, levels = levels),
              New = factor(Annotation.new, levels = levels), name = "Count")
    agree <- sum(flows$Count[as.character(flows$Reference) == as.character(flows$New)]) / sum(flows$Count)
    write.csv(flows, file.path(out.dir, paste0(prefix, "-alluvial-source-data-",
                                               gsub("[^A-Za-z0-9.]+", "_", name), ".csv")), row.names = FALSE)
    ## wide strata so the longest category names fit inside them
    stratum.width <- 1/3.2
    ggplot(flows, aes(y = Count, axis1 = Reference, axis2 = New)) +
        geom_alluvium(aes(fill = Reference), width = stratum.width, alpha = 0.75, knot.pos = 0.4) +
        geom_stratum(width = stratum.width, fill = "grey95", color = "grey40", linewidth = 0.2) +
        geom_text(stat = "stratum", size = 2.4,
                  aes(label = ifelse(after_stat(count) >= 150, as.character(after_stat(stratum)), ""))) +
        scale_x_discrete(limits = c(reference.name, name), labels = function(x) str_wrap(x, 22),
                         expand = c(0.2, 0.2)) +
        scale_fill_manual(values = colors, drop = FALSE) +
        scale_y_continuous(labels = scales::comma) +
        ylab("Genomes") +
        ggtitle(sprintf("%s\n(n = %s QC-passed genomes; %.1f%% same label)", name,
                        format(sum(flows$Count), big.mark = ","), 100 * agree)) +
        theme_minimal() +
        theme(plot.title = element_text(size = 9), panel.grid = element_blank(),
              axis.text.x = element_text(size = 9, color = "black"), legend.position = "none")
}
make.alluvial.figure <- function(files, reference.name, levels, colors, prefix, out.file) {
    panels <- map(setdiff(names(files), reference.name), make.alluvial.panel,
                  files = files, reference.name = reference.name, levels = levels,
                  colors = colors, prefix = prefix)
    ## no legend: each flow has the colour of its (labelled) reference stratum.
    fig <- plot_grid(plotlist = panels, nrow = 1, labels = LETTERS[seq_along(panels)])
    ggsave(file.path(out.dir, out.file), fig, height = 10, width = 5 * length(panels))
}
alluvial.levels <- c(category.order, "NA", "NoAnnotation")
## 12 categories: ColorBrewer Paired; NA and NoAnnotation in greys.
alluvial.colors <- setNames(c(RColorBrewer::brewer.pal(12, "Paired"), "grey60", "grey30"), alluvial.levels)
make.alluvial.figure(annotation.files, "Maddamsetti et al. 2024", alluvial.levels, alluvial.colors,
                     "Fig5", "Fig5-alluvial-environment-annotations.pdf")


################################################################################
## Lifestyle annotations (Pathogen, Commensal, Environmental, Endosymbiont) of
## the same genomes. There are no reference labels for lifestyle, so the
## annotations are compared with each other: agreement with llama3.2:3b's
## main-prompt annotation, and the same tables, tests and figures as above.
## Too few categories (4) for a meaningful correlation of effect sizes.

cat("\n==================== LIFESTYLE ANNOTATIONS ====================\n")
lifestyle.annotations <- map(lifestyle.annotation.files, read.gbk.annotation, genomes = qc.genomes)
cat("Genomes analyzed per lifestyle annotation (of", nrow(qc.genomes), "QC-passed genomes):\n")
lifestyle.genome.counts <- report.genomes(lifestyle.annotations)
write.csv(lifestyle.genome.counts, file.path(out.dir, "lifestyle-genomes-analyzed-per-annotation.csv"), row.names = FALSE)
lifestyle.agreement <- agreement.with(lifestyle.annotations, lifestyle.main,
                                      "lifestyle-agreement-with-llama3.2-main-prompt.csv")

## Categories in the order of their size in the llama3.2:3b main-prompt annotation.
lifestyle.order <- make.isolate.totals.col(lifestyle.annotations[[lifestyle.main]])$Annotation
lifestyle.category.counts <- category.count.table(lifestyle.annotation.files, lifestyle.order,
                                                  "lifestyle-TableS-genomes-per-category.csv")

## Figure 6: alluvial plots from the llama3.2:3b (main prompt) lifestyle labels
## to each other lifestyle annotation (there are no reference lifestyle labels).
lifestyle.alluvial.levels <- c(lifestyle.order, "NA", "NoAnnotation")
lifestyle.alluvial.colors <- setNames(c(RColorBrewer::brewer.pal(length(lifestyle.order), "Set1"),
                                        "grey60", "grey30"), lifestyle.alluvial.levels)
make.alluvial.figure(lifestyle.annotation.files[lifestyle.figure.names], lifestyle.main, lifestyle.alluvial.levels,
                     lifestyle.alluvial.colors, "Fig6", "Fig6-alluvial-lifestyle-annotations.pdf")

lifestyle.tables <- make.tables(lifestyle.annotations)
lifestyle.category.tests <- run.tests(lifestyle.tables, prefix = "lifestyle-")
write.source.data(lifestyle.tables, prefix = "lifestyle-")

## Figure 3: duplicated ARGs per lifestyle category, for every lifestyle annotation.
for (from.zero in c(TRUE, FALSE)) {
suffix <- if (from.zero) "" else "-zoomed"
Fig3 <- make.figure.row(lifestyle.tables[lifestyle.figure.names], "S1", "D-ARGs", lifestyle.order, from.zero)
ggsave(file.path(out.dir, paste0("Fig3-D-ARGs-lifestyle", suffix, ".pdf")), Fig3, height = 2.8, width = 3.2 * length(lifestyle.figure.names))

## Figure 4: lifestyle controls. All duplicated genes and singleton ARGs.
Fig4 <- plot_grid(make.figure.row(lifestyle.tables[lifestyle.figure.names], "S3", "All D-genes", lifestyle.order, from.zero),
                  make.figure.row(lifestyle.tables[lifestyle.figure.names], "S2", "S-ARGs", lifestyle.order, from.zero),
                  labels = c("A", "B"), nrow = 2)
ggsave(file.path(out.dir, paste0("Fig4-controls-lifestyle", suffix, ".pdf")), Fig4, height = 5.6, width = 3.2 * length(lifestyle.figure.names))
}


cat("\nFigures and Source Data written to", out.dir, "\n")
