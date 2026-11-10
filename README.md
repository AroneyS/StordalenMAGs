# Emerge_MAGs_v4

v4 includes all genomes from v3 plus additional genomes from new sources and from re-analysis of MainAutochamber samples (through Bin Chicken coassembly).
Each magset is in a separate folder within either Field, Experimental or Long-read types and contains subfolders for genomes, proteins, transcripts, GTDBtk, CheckM2 and SingleM.
Genomes are filtered to >=70% complete/<=10% contaminated based on CheckM2.
Genome metadata is summarised in `genome_metadata.tsv`.
See credit.tsv for sample details and credit.

Completeness/contamination and genomes stats by CheckM2 v1.0.2.
Protein/transcript calling by prodigal v2.6.3.
Taxonomy assignment by GTDBtk v2.4.0 (GTDB RS220).
95% and 99% ANI clustering and mapping to samples by CoverM v0.7.0, using defaults (bam files available upon request).
Note that Novaseq samples were used for mapping where available.
Commands used are recorded in `processing/processing.smk`.
Environment definitions are in `processing/envs`.
