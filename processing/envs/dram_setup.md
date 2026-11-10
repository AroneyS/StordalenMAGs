
# Databases setup

Import below into dram using `DRAM-setup.py import_config --config_loc  config.json`

```json
{
  "search_databases": {
    "kegg": null,
    "kofam_ko_list": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/kofam_ko_list.tsv",
    "uniref": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/uniref90.20230717.mmsdb",
    "pfam": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/pfam.mmspro",
    "dbcan": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/dbCAN-HMMdb-V11.txt",
    "viral": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/refseq_viral.20230717.mmsdb",
    "peptidase": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/peptidases.20230717.mmsdb",
    "vogdb": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/vog_latest_hmms.txt",
    "kofam_hmm": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/kofam_profiles.hmm"
  },
  "custom_dbs": null,
  "database_descriptions": {
    "dbcan_fam_activities": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/CAZyDB.08062022.fam-activities.txt",
    "vog_annotations": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/vog_annotations_latest.tsv.gz",
    "pfam_hmm": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/Pfam-A.hmm.dat.gz"
  },
  "dram_sheets": {
    "genome_summary_form": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/genome_summary_form.20230717.tsv",
    "module_step_form": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/module_step_form.20230717.tsv",
    "etc_module_database": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/etc_mdoule_database.20230717.tsv",
    "function_heatmap_form": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/function_heatmap_form.20230717.tsv",
    "amg_database": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/amg_database.20230717.tsv"
  },
  "description_db": "/mnt/hpccs01/work/microbiome/db/DRAM_data/v1.4.6/description_db.sqlite",
  "dram_version": "1.5.0"
}
```
