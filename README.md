# Nextflow IsoSeq pipeline 

You can run this on a screen session: 

To create the session: 
```bash 
screen -S pipeline_run
```

To exit the session you just need `Ctl` + `a`

```bash
screen -r pipeline_run
```

```bash
module load nextflow
nextflow run_isoseq_preprocessing.nf -c sample.config -profile conda
```

If you need to resume: 

```bash
nextflow run_isoseq_preprocessing.nf -c sample.config -profile conda -resume
```

Alternatively, you can also use the `launch.sh` script

## Config file parameters

Specific sample parameters are:

```groovy
output_dir="/path/to/output/dir"
tracedir = "/path/to/tracedir/"
hifi_reads = "/path/to/bam/file"
libid = "SAMPLEID"
```

Some parameters can be kept if runing human hg38 references 
```groovy
ref_mmi = "/gpfs/commons/groups/landau_lab/mariela/tools/genomes/Homo_sapiens/refdata-gex-GRCh38-2020-A/genome_reference_pb/genome_pb.mmi" 

// Parameters for MisER and Pigeon
genfa = "/gpfs/commons/groups/landau_lab/mariela/tools/genomes/Homo_sapiens/refdata-gex-GRCh38-2020-A/fasta/genome.fa"
bed12 = "/gpfs/commons/groups/landau_lab/mariela/tools/genomes/Homo_sapiens/refdata-gex-GRCh38-2020-A/genes/gencode.v47.annotation.bed"
gtf_anno = "/gpfs/commons/groups/landau_lab/mariela/tools/genomes/Homo_sapiens/refdata-gex-GRCh38-2020-A/genes/gencode.v47.annotation.gtf"
pigeon_cage_peak = "/gpfs/commons/groups/landau_lab/mariela/tools/genomes/Homo_sapiens/Other_tracks/pigeon_input_files/refTSS_v3.3_human_coordinate.hg38.sorted.bed"
pigeon_poly_a = "/gpfs/commons/groups/landau_lab/mariela/tools/genomes/Homo_sapiens/Other_tracks/pigeon_input_files/polyA.list.txt"
pigeon_coverage = "/gpfs/commons/groups/landau_lab/mariela/tools/genomes/Homo_sapiens/Other_tracks/pigeon_input_files/intropolis.v1.hg19_with_liftover_to_hg38.tsv.min_count_10.modified2.sorted.tsv"
```  

Other parameters are PacBio specific, can be modified depending of library construction

```groovy
fasta10x3p = "/gpfs/commons/groups/landau_lab/mariela/tools/scisoseq_pacbio_data_processing/misc/10x_3kit_primers.fasta"
mas16primers = "/gpfs/commons/groups/landau_lab/mariela/tools/scisoseq_pacbio_data_processing/misc/mas16_primers.fasta"
// These are the barcodes reverse complemented for 3' libraries
barcodes = "/gpfs/commons/groups/landau_lab/mariela/CRC_project/scripts/run_isoseq/3M-february-2018-REVERSE-COMPLEMENTED.txt.gz"
```

Finally, there are additional parameters necessary if starting the run from an intermediate step 

```groovy
// Parameters specific for GoT
skip_skera = false // Set to true to skip skera_split. Default is false.
initial_input_bam = null // Required if skip_skera is true. This would be the input BAM for Lima.
        
// New parameters for starting from MisER or deduplication step
start_from_miser = false // Set to true to start pipeline from MisER step
miser_input_bam = null // Required if start_from_miser is true. This would be the input BAM for MisER.
dedup_fasta_path = null // This is critical for pigeon make-seurat, assuming it comes from a previous step not detailed here. You might need to adjust this path or add a process to generate it.
```

[Isoseq single cell workflow](https://isoseq.how/umi/cli-workflow.html)

Downstream processing - [pigeon workflow](https://isoseq.how/classification/workflow.html)

Conda enviroment recommended: `/gpfs/commons/home/mcorteslopez/.conda/envs/isoseq_pipeline`