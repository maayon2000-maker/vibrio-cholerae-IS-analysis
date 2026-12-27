Insertion sequences in complete Vibrio cholerae genomes: scripts and tables
============================================================================

This package accompanies the manuscript on insertion sequence (IS) elements in
complete Vibrio cholerae genomes (authors: Mohammad Motahar Hossain Ayon,
Mahbubul Hasan Siddiqee, Rupayan Parash Bhattacharjee, BRAC University).
Citation and DOI of the paper: to be added after publication.

No new sequence data were generated. The genomes are public RefSeq assemblies.
182 complete genomes were downloaded on 5 December 2026 with NCBI Datasets
v18.42.0. One genome (GCF_900205735.1) has a sequence identical to
GCF_001250235.2 and was set aside, so 181 genomes were analysed.
The genome sequences themselves are not included; get them from NCBI by accession.

Contents
--------
tables/Supplementary_Table_S1.tsv
    All 182 accessions with NCBI organism, strain, assembly details,
    BioProject, BioSample, contigs, genome length, and whether analysed.
tables/is_pangenome.tsv, is_pangenome_wrapfix.tsv
    IS calls labelled with their pangenome context.
tables/is_interrupt.tsv, interrupt_flags.tsv, interrupt_flags_v3.tsv
    Interrupted-gene analysis and the flags used to set aside hits.
tables/genome_table.tsv, genome_stats.tsv, genome_duplicates.tsv,
genome_sequence_md5.tsv, keep_list.txt, genome_list.txt
    Per-genome counts and the genome lists. keep_list.txt and genome_list.txt
    list all 182 genomes; genome_duplicates.tsv marks the one set aside.
tables/junction_*_results.tsv
    Junction analysis results for each setting that was run.
tables/ani_*.tsv
    Average nucleotide identity (FastANI) results.
tables/isescan_all_IS.csv
    The combined ISEScan output.
scripts/
    The Python and shell scripts, numbered in the order they were written,
    and the R scripts (scripts/R_scripts).
plasmid_check/
    Contig tables and PlasmidFinder results for the plasmid-like contigs.
logs/
    Log files from the checks and runs.

Software versions
-----------------
ISEScan 1.7.3, Bakta 1.12.2, PPanGGOLiN 2.3.2, FastANI 1.34, bedtools 2.31.1,
DIAMOND 2.2.9, NCBI Datasets v18.42.0, abricate 1.4.0 with the PlasmidFinder
database (3 April 2026, 488 sequences).

All results are computational predictions and have not been tested experimentally.
