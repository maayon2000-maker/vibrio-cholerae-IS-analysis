Insertion sequences in complete Vibrio cholerae genomes: scripts and tables
============================================================================

This package accompanies the manuscript on insertion sequence (IS) elements in
complete Vibrio cholerae genomes (authors: Mohammad Motahar Hossain Ayon, Dr. 
Mahbubul Hasan Siddiqee, Rupayan Parash Bhattacharjee, BRAC University).
Citation and DOI of the paper: to be added after publication.

No new sequence data were generated. The genomes are public RefSeq assemblies.
182 complete genomes were downloaded on 5 December 2026 with NCBI Datasets
v18.42.0. One genome (GCF_900205735.1) has a sequence identical to
GCF_001250235.2 and was set aside, so 181 genomes were analysed. The genome
sequences themselves are not included; get them from NCBI by accession.

Contents
--------
scripts/
    The Python and shell scripts, numbered in the order they were written
    (04 to 91), and the R scripts. The final figures were drawn by
    v7_common.R, v7_fig1.R, v7_fig2.R, v7_fig3.R, v7_fig4_v2b.R, v7_fig5.R,
    v7_fig6_filtered.R, v7_figS1.R and v7_figS2.R, which read the tables in
    figure_data_v7/. Earlier figure drafts (make_figures*.R, make_fig5C.R)
    are kept.
figure_data_v7/
    The 24 tables read by the final figure scripts.
tables/Supplementary_Table_S1.tsv
    All 182 accessions with NCBI organism, strain, assembly details,
    BioProject, BioSample, contigs, genome length, and whether analysed.
tables/is_pangenome.tsv, is_pangenome_wrapfix.tsv
    IS calls labelled with their pangenome context.
tables/is_interrupt.tsv, interrupt_flags.tsv, interrupt_flags_v3.tsv
    Interrupted-gene analysis and the flags used to set aside hits.
tables/genome_table.tsv, genome_stats.tsv, genome_duplicates.tsv,
genome_sequence_md5.tsv, keep_list.txt, genome_list.txt, vc_complete_list.tsv
    Per-genome counts and the genome lists. keep_list.txt and genome_list.txt
    list all 182 genomes; genome_duplicates.tsv marks the one set aside.
tables/junction_*_results.tsv
    Junction analysis results for each setting that was run, including the
    control analyses (island definitions, random-gene removal, one genome per
    lineage, tree-based groups).
tables/ani_*.tsv, vibrio_ANI_clusters.csv
    Average nucleotide identity (FastANI) results and the ANI groups.
tables/isescan_all_IS.csv, vibrio_IS_per_genome.csv
    The combined ISEScan output and IS counts per genome.
tables/motif_*_profile.tsv
    Base-composition profiles around the IS target sites.
tables/island_*.tsv, noIS_*.tsv, *_removed_genes.tsv
    Island assignments and the gene lists removed for the control analyses.
tables/rearrangement_junctions.tsv, permutation_results.tsv,
other_contigs_summary.tsv
    Rearrangement junctions, permutation results and a summary of the
    contigs other than chromosomes 1 and 2.
validation_checks/
    Tables from the independent checks of the ISEScan calls (empty site,
    ISfinder comparison, flanks).
comp_island_out/, isp_island_out/
    Island regions called from DNA composition and by IslandPath-DIMOB.
core_tree/
    IQ-TREE tree and report from the core-gene alignment.
plasmid_check/
    Contig tables and PlasmidFinder results for the plasmid-like contigs.
logs/
    Log files from the checks and runs. tsd_check.log is the output of
    scripts/60_tsd_check.py (target-site duplication check; random seed 7).

The InterProScan domain results are given in Supplementary Table S6 of the
paper (InterProScan 6 web service). The raw BLAST hit file of the empty-site
check (about 200 MB) is not included; its summary tables are in
validation_checks/.

Software versions
-----------------
ISEScan 1.7.3, Bakta 1.12.2 (light database v6.0), PPanGGOLiN 2.3.2,
FastANI 1.34, IQ-TREE 3.1.4, IslandPath-DIMOB 1.0.6, DIAMOND 2.2.9,
BLAST+ 2.17.0, bedtools 2.31.1, InterProScan 6 (web service),
NCBI Datasets v18.42.0, abricate 1.4.0 with the PlasmidFinder database
(3 April 2026, 488 sequences).

All results are computational predictions and have not been tested
experimentally.
