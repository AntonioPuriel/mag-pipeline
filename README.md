# mag-pipeline

Nextflow DSL2 pipeline for recovering metagenome-assembled genomes (MAGs) from paired-end shotgun metagenomes.

From raw paired-end reads to quality-assessed MAGs. Every step has been tested on an HPC cluster (SLURM) with conda environments and in CI with stub runs.

## Biological question

mag-pipeline grew out of my PhD thesis on microbial communities in coastal
sediments contaminated with hydrocarbons and subjected to oxic-anoxic
oscillations. In that work, the MAGs showed signs of differentiation into
ecotypes (e.g., in Alcanivoracaceae): populations of the same species with
different metabolic potential depending on the redox regime. But with a single,
closed analysis workflow it was hard to resolve that variation with enough
quality and reproducibility.

The question that guides this pipeline is: **how do hydrocarbon-degrading
microbial populations differentiate into ecotypes across environments and
contamination conditions?**

Answering it requires high-quality genomes that can be compared across
samples. That is why the pipeline prioritizes:

- Higher-quality MAGs: bin refinement, chimera checking (GUNC), MIMAG criteria.
- Species-level dereplication (galah, 95 % ANI), which groups the genomes whose
  variants are compared to identify ecotypes.
- Functional annotation focused on hydrocarbon degradation pathways and the
  oxidative stress response.
- Full traceability of every run, so the same analysis can be applied to
  different studies and environments.

The case study (PRJNA1263040, the Marine Honour spill, Singapore) is the first
application of this approach to a system other than the one in the thesis.

## Workflow

| Step | Tool | Status |
|------|------|--------|
| Read QC and trimming | fastp | ✅ |
| Assembly (co-assembly or per sample) | MEGAHIT | ✅ |
| Contig length filtering and assembly stats | custom awk script | ✅ |
| Read mapping and contig coverage | Bowtie2, samtools, jgi_summarize_bam_contig_depths | ✅ |
| Binning and bin statistics | CONCOCT, MetaBAT2 | ✅ |
| Bin refinement (optional) | DAS_Tool | ✅ |
| MAG quality | CheckM2 | ✅ |
| MAG dereplication across assemblies (optional) | galah | ✅ |
| Chimera check (optional) | GUNC | ✅ |
| rRNA and tRNA genes, MIMAG category (optional) | barrnap, tRNAscan-SE | ✅ |
| Hydrocarbon degradation genes (optional) | CANT-HYD (HMMER), HADEG (DIAMOND) | ✅ |
| Taxonomic classification (optional) | GTDB-Tk | ✅ |
| De novo phylogenomic tree of the final genomes (with `--gtdbtk_db`; on by default, `--mag_tree`) | GTDB-Tk identify/align, FastTree | ✅ |
| Functional annotation (optional) | Prodigal, eggNOG-mapper | ✅ |
| Contig branch: gene catalog, function, taxonomy and abundance per sample, without binning (`--workflow contigs` or `both`) | Prodigal, MMseqs2, CAT, eggNOG-mapper, CANT-HYD, HADEG | ✅ |
| Read-based taxonomic profile (optional) | SingleM | ✅ |

```mermaid
%%{init: {"themeVariables": {"fontSize": "8px"}}}%%
flowchart TB
    R[Paired-end reads] --> Q["fastp<br/>QC and trimming"]
    Q --> A["MEGAHIT<br/>co-assembly per group or per sample"]
    A --> F["Contig filter ≥ 1500 bp"]
    F --> M["Bowtie2 + samtools<br/>every sample → every assembly<br/>depths kept, BAM deleted"]
    M --> C1[CONCOCT]
    M --> C2[MetaBAT2]
    C1 --> D["DAS_Tool refinement"]
    C2 --> D
    D --> K["CheckM2 MAG quality"]
    D --> U["GUNC<br/>chimera check"]
    K --> G["galah dereplication, 95 % ANI"]
    U -.-> G
    G --> T["GTDB-Tk<br/>taxonomy"]
    G --> P["Prodigal + eggNOG-mapper<br/>function"]
    G --> MI["barrnap + tRNAscan-SE<br/>rRNA and tRNA genes"]
    P --> HC["CANT-HYD + HADEG<br/>hydrocarbon degradation genes"]
    G --> Y["De novo tree --mag_tree<br/>GTDB-Tk markers + FastTree"]
    F --> CG["Prodigal -p meta + MMseqs2<br/>gene catalog of all contigs<br/>(--workflow contigs or both)"]
    CG --> CF["eggNOG · CANT-HYD · HADEG<br/>CAT contig taxonomy"]
    M -- depths --> CA["Gene depth and TPM<br/>per sample"]
    CG --> CA
    Q --> SM["SingleM<br/>read-based profile"]
    CF -. KO / marker / taxon x sample .-> O
    CA -.-> O
    SM -. profiles .-> O

    M -- depths --> O
    K -- quality --> O
    U -. chimera flag .-> O
    T -. taxonomy .-> O
    Y -. tree .-> O
    P -. KOs .-> O
    MI -. MIMAG category .-> O
    HC -. hydrocarbon genes .-> O
    O[("Output tables<br/>mag_quality · mimag_quality · mag_abundance<br/>GTDB-Tk summary · ko_per_mag · manifest.json")] --> MR["magreport (R)<br/>quality, abundance, taxonomy, pathways<br/>+ HTML report"]

    classDef opt stroke-dasharray: 5 5
    classDef planned fill:#f2f2f2,stroke:#999999,color:#666666,stroke-dasharray: 2 2
    class Q,D,U,G,T,P,MI,HC,CG,CF,CA,SM,Y opt
```

Dashed boxes are optional steps.

## Designed for constrained resources

Developed and tested on a shared SLURM cluster with a 1 TB per-user quota on a
shared NFS filesystem, and no administrator rights. Peak disk usage is a design
constraint, not an afterthought:

| Choice | Effect |
|--------|--------|
| Alignments are never kept as persistent BAMs | Each sample is mapped, its depth and coverage computed, and the BAM deleted within the same task, so peak usage scales with `--max_mapping_jobs`, not with the number of samples |
| MEGAHIT intermediate files are removed after each assembly | k-mer graphs are freed as soon as an assembly finishes, instead of accumulating across the run |
| `--skip_fastp` starts from trimmed reads | Lets you delete the raw FASTQ files once QC is done |
| Each assembly is binned as soon as its own alignments finish | Binning, refinement and CheckM2 of finished assemblies run while the others are still being assembled |
| Conda environments installed at user level | No root access required |

Co-assemblies are the heaviest step: MEGAHIT holds its k-mer graphs until the
assembly completes, so concurrency has to be capped from the executor rather
than from the pipeline. On a 48-sample dataset (~280 GB of trimmed reads) split
into 8 co-assemblies, 8 at once filled the 1 TB quota and 3 at once came within
200 GB of it; 2 at once left a comfortable margin. Set this with `maxForks` in
your own config:

```groovy
process {
    withName: 'MEGAHIT' {
        maxForks = 2
    }
}
```

CONCOCT is the slowest binner on large assemblies: with ~640,000 contigs of
at least 1500 bp, each of its 500 iterations (the default) took ~9 minutes on
32 cores, ~75 h per assembly. Extra CONCOCT options go in `ext.args`; for
example, to cap the iterations:

```groovy
process {
    withName: 'CONCOCT' {
        ext.args = '--iterations 200'
    }
}
```

Two more things that matter on a quota-limited cluster:

- When a run is interrupted, Nextflow keeps the work directories of the tasks
  that were running. An interrupted MEGAHIT task can hold 80-250 GB: delete
  those directories (exit status 143 in `.exitcode`) before resuming.
- If the task script uses `task.cpus`, as MEGAHIT's does, changing the number
  of cores changes the task hash, and `-resume` re-runs the finished
  assemblies. To give more cores to new assemblies only, set `cpus` with a
  condition on the assembly id.

## Quick start

```bash
# Test run with small public data
nextflow run . -profile test,singularity

# Your own data on a SLURM cluster
nextflow run . -profile singularity,slurm \
    --input samplesheet.csv \
    --checkm2_db /path/to/CheckM2_database/uniref100.KO.1.dmnd \
    --refine \
    --outdir results
```

### Profiles

| Profile | Use |
|---------|-----|
| `test` | Small public test dataset |
| `docker` / `singularity` | Run tools from containers |
| `slurm` | Submit each process as a SLURM job |
| `pyrene` | Use pre-installed conda environments on the Pyrene cluster (UPPA) |

## Input

A CSV samplesheet with three columns, plus an optional `group` column used by
`--assembly_mode group`:

```csv
sample,fastq_1,fastq_2
sampleA,/path/sampleA_R1.fastq.gz,/path/sampleA_R2.fastq.gz
sampleB,/path/sampleB_R1.fastq.gz,/path/sampleB_R2.fastq.gz
```

## MAGs, contigs or both

`--workflow mags` (default) recovers genomes. `--workflow contigs` skips
binning and describes the whole community from a non-redundant catalog of the
genes on every filtered contig: function, taxonomy (CAT) and TPM per sample,
taken from the same depth tables as binning. `--workflow both` runs the two.
MAGs miss what does not assemble into genomes (rare, very diverse or
poorly-covered organisms); the contig branch and SingleM cover it. See
[docs/contig_branch.md](docs/contig_branch.md).

## Choosing an assembly strategy

Pooling all samples, pooling them by group, or assembling each sample alone
changes which genomes are recovered and whether they are redundant across
assemblies. [docs/assembly_strategies.md](docs/assembly_strategies.md) explains
the trade-offs and when to dereplicate. Read it before a large run.

## Main parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--input` | – | Samplesheet (CSV) |
| `--outdir` | `results` | Output directory |
| `--skip_fastp` | `false` | Start from already trimmed reads and skip fastp |
| `--min_read_length` | `50` | Minimum read length after trimming |
| `--assembly_mode` | `coassembly` | `coassembly`, `group` or `per_sample`; see [assembly strategies](docs/assembly_strategies.md) |
| `--min_contig_length` | `1500` | Minimum contig length kept for mapping and binning |
| `--map_all_samples` | `false` | Map every sample against every assembly |
| `--max_mapping_jobs` | `8` | Maximum alignment tasks at once; each holds one temporary BAM, so this sets peak disk use during mapping |
| `--binners` | `concoct,metabat2` | Binners to run: `concoct`, `metabat2` or both |
| `--refine` | `false` | Combine and refine bins with DAS_Tool |
| `--dastool_score_threshold` | `0.5` | Minimum DAS_Tool score for a bin to be kept |
| `--checkm2_db` | – | CheckM2 DIAMOND database (`uniref100.KO.1.dmnd`) |
| `--skip_checkm2` | `false` | Skip MAG quality assessment |
| `--dereplicate` | `false` | Cluster the MAGs of all assemblies and keep one representative per cluster |
| `--derep_ani` | `95` | ANI (%) that defines a cluster; 95 is the usual species boundary |
| `--derep_min_completeness` | `50` | Bins below this CheckM2 completeness are left out of dereplication |
| `--derep_max_contamination` | `10` | Bins above this CheckM2 contamination are left out of dereplication |
| `--gunc_db` | – | GUNC database (`.dmnd` from `gunc download_db`); enables the chimera check |
| `--gunc_exclude` | `false` | Leave genomes that GUNC flags as chimeric out of dereplication |
| `--mimag` | `false` | Search rRNA (barrnap) and tRNA (tRNAscan-SE) genes and write `mimag_quality.tsv` with the MIMAG category of each genome |
| `--gtdbtk_db` | – | GTDB-Tk reference data directory (enables taxonomy) |
| `--gtdbtk_gplace_max_memory` | 85% of the task memory | Memory limit for gPlace (GTDB-Tk 2.8 and later), e.g. `136G`; above it gPlace places the tree tile by tile |
| `--gtdbtk_pplacer_cpus` | `1` | Threads for pplacer (GTDB-Tk 2.7 and older); more threads multiply memory use |
| `--gtdbtk_args` | – | Extra flags for `gtdbtk classify_wf` |
| `--mag_tree` | `true` | Build a de novo tree of the final genomes from the GTDB-Tk marker genes. Runs whenever `--gtdbtk_db` is given (without it, a warning and no tree); `--mag_tree false` skips it |
| `--eggnog_db` | – | eggNOG-mapper data directory (enables functional annotation) |
| `--eggnog_dbmem` | `false` | Load the eggNOG database in RAM (~45 GB, much faster) |
| `--eggnog_args` | – | Extra flags for `emapper.py` |
| `--canthyd_db` | – | CANT-HYD HMM file (`CANT-HYD.hmm`); enables the search for hydrocarbon degradation marker genes |
| `--hadeg_db` | – | HADEG repository directory (cloned from GitHub); enables the search for aerobic hydrocarbon degradation, plastic degradation and biosurfactant genes |
| `--hadeg_identity` | `50` | Minimum identity (%) of a HADEG hit |
| `--hadeg_coverage` | `70` | Minimum coverage (%) of both the query and the HADEG protein |
| `--workflow` | `mags` | `mags`, `contigs` or `both`; see [contig branch](docs/contig_branch.md) |
| `--catalog_min_gene_length` | `100` | Genes shorter than this (nt) are left out of the gene catalog |
| `--catalog_min_id` | `0.95` | Nucleotide identity that joins two genes in the catalog |
| `--catalog_min_cov` | `0.9` | Fraction of each member covered by its representative |
| `--catalog_chunk_size` | `1000000` | Catalog proteins per eggNOG-mapper, CANT-HYD and HADEG job |
| `--cat_db` | – | CAT database folder (from `CAT_pack prepare`, with `db/` and `tax/`); enables contig taxonomy |
| `--cat_block_size` | `12` | DIAMOND `--block-size` in CAT; lower uses less memory and disk |
| `--cat_index_chunks` | `1` | DIAMOND `--index-chunks` in CAT; higher uses less memory |
| `--singlem_db` | – | SingleM metapackage: the folder written by `singlem data`, or the metapackage folder inside it; enables a read-based profile of every sample |
| `--email` | – | Address that receives a summary (status, error, run information) when the run ends, sent with the `mail` command of the machine running Nextflow |

## Output

```
results/
├── 01_qc/          # fastp HTML and JSON reports
├── 02_assembly/    # filtered contigs, assembly stats (n contigs, total length, N50)
│   └── raw/        # unfiltered MEGAHIT contigs and logs
├── 03_mapping/     # contig depth table, mapping summary (alignment rate per sample)
│   └── logs/       # Bowtie2 logs
├── 04_binning/     # bin_summary.tsv, contig2bin.tsv, mag_abundance.tsv
│   ├── concoct/    # one FASTA per bin
│   ├── metabat2/   # one FASTA per bin
│   └── dastool/    # refined bins (with --refine)
├── 05_quality/     # mag_quality.tsv: final table with quality and taxonomy per MAG
│   │               # mimag_quality.tsv: MIMAG category with rRNA and tRNA genes (with --mimag)
│   ├── checkm2/    # CheckM2 reports
│   ├── gunc/       # GUNC chimera reports (with --gunc_db)
│   ├── mimag/      # barrnap GFF, tRNAscan-SE output and their summaries (with --mimag)
│   └── dereplication/  # representatives/ and dereplication_clusters.tsv (with --dereplicate)
├── 06_taxonomy/    # GTDB-Tk classification (with --gtdbtk_db)
│   ├── gtdbtk/<set>/   # GTDB-Tk alignments (align/) and placement trees (classify/)
│   └── mag_tree/   # bac120.tree, its alignment and filtered genomes (with --mag_tree)
├── 07_function/    # ko_per_mag.tsv, annotation_stats.tsv (with --eggnog_db)
│   │               # hydrocarbon_per_mag.tsv (with --canthyd_db or --hadeg_db)
│   ├── genes/      # protein sequences and gene counts per MAG
│   └── hydrocarbons/  # CANT-HYD and HADEG hits, one row per protein
├── 08_contigs/     # gene catalog, its annotation and abundance (with --workflow contigs or both)
│   ├── genes/ catalog/ abundance/ function/ taxonomy/
│   └── profiles/   # KO, hydrocarbon marker and taxon x sample tables
├── 09_singlem/     # SingleM profile and OTU tables of every sample (with --singlem_db)
├── run_info.txt    # pipeline version, command line, parameters and database dates
├── manifest.json   # the same as JSON, plus the list of tables of the run (read by magreport)
└── report/         # summary tables only, gzipped, with their own manifest: copy this folder to read with magreport
```

## MAG quality categories

`mag_quality.tsv` classifies each bin from CheckM2 completeness and contamination, following the MIMAG thresholds:

| Category | Completeness | Contamination |
|----------|--------------|---------------|
| high | ≥ 90 % | < 5 % |
| medium | ≥ 50 % | < 10 % |
| low | anything below medium | |

These categories use CheckM2 only. The MIMAG high-quality standard also asks
for rRNA and tRNA genes: `--mimag` checks them and writes a separate table (see
below).

When `--refine` is used, CheckM2 and GTDB-Tk evaluate the DAS_Tool bins; otherwise they evaluate the bins of each binner.

## Dereplication

With `--assembly_mode group` or `per_sample`, the same genome is usually
recovered once per assembly. `--dereplicate` clusters the final bins of every
assembly with [galah](https://github.com/wwood/galah) at 95 % ANI (species
level) and keeps the best bin of each cluster, ranked by CheckM2 completeness
and contamination. Bins below `--derep_min_completeness` or above
`--derep_max_contamination` are left out.

## Chimera check

CheckM2 measures completeness and contamination from marker genes, but a bin
that mixes two incomplete genomes of different lineages can still look clean.
With `--gunc_db`, [GUNC](https://github.com/grp-bork/gunc) runs on the final
bins of each assembly, next to CheckM2, and checks whether the genes of each
bin agree on one lineage. It only reports: `mag_quality.tsv` gets a `gunc`
column (`pass`, `fail`, or `NA` when GUNC was not run), and the full reports
go to `05_quality/gunc/`. With `--gunc_exclude`, genomes that fail are left out
of dereplication, so a chimera can never become a representative; the list is
written to `05_quality/dereplication/gunc_excluded.txt`.

The step runs once, after CheckM2 has finished for every assembly, and writes
`05_quality/dereplication/`:

- `representatives/`: one FASTA per representative MAG
- `dereplication_clusters.tsv`: `representative<TAB>member`, one row per bin

With `--dereplicate`, GTDB-Tk, Prodigal and eggNOG-mapper run only on the
representatives, so each genome is classified and annotated once. Bin names
must be unique across assemblies; the pipeline names them after their
assembly, so this holds unless bins are renamed by hand.

## MIMAG standard

The MIMAG standard ([Bowers et al. 2017](https://doi.org/10.1038/nbt.3893)) is
what repositories and data journals expect when genomes are released. With
`--mimag`, the genomes that go to taxonomy (the dereplicated representatives
with `--dereplicate`, otherwise every final bin) are searched for rRNA genes
with [barrnap](https://github.com/tseemann/barrnap) and for tRNA genes with
[tRNAscan-SE](https://github.com/UCSC-LoweLab/tRNAscan-SE), and
`05_quality/mimag_quality.tsv` assigns each one its category:

| Category | Completeness | Contamination | rRNA genes | tRNAs |
|----------|--------------|---------------|------------|-------|
| high | > 90 % | < 5 % | 5S, 16S and 23S | ≥ 18 of the 20 amino acids |
| medium | ≥ 50 % | < 10 % | | |
| low | anything below medium | | | |

A genome with high CheckM2 values but a missing rRNA gene or too few tRNAs is
medium; the column `limiting` says what keeps each genome below high, and
`trna_missing` which amino acids lack a tRNA. rRNA genes are often missing from
short-read MAGs because their repeated copies break the assembly, so expect
fewer high-quality genomes here than in `mag_quality.tsv`.

The genomes have no taxonomy when these steps run, so both tools search with
their bacterial and archaeal models. The domain comes from GTDB-Tk when
`--gtdbtk_db` is used (`domain_source` = `gtdbtk`). Without it, genomes are
taken as bacterial unless the archaeal models find more rRNA types
(`domain_source` = `rrna`); tRNA counts are not used for this, because the
archaeal tRNA model often finds more tRNA types in bacteria. Use GTDB-Tk when
the domain matters. barrnap
genes shorter than the full model still count, and are reported in
`rrna_partial`. The table also carries size, N50, GC, CheckM2, GUNC and GTDB-Tk
columns, so it can be submitted as it is.

These steps only run after dereplication, so they can be added to a finished
run with `-resume` without repeating anything before them.

## Functional annotation

With `--eggnog_db`, genes are called on the final bins with Prodigal (`-p single`,
since bins are genomes rather than raw metagenomic contigs) and annotated with
eggNOG-mapper. Protein names carry their bin (`<bin>|<gene>`), so the pipeline
can write two tidy tables: `ko_per_mag.tsv`, with the number of genes per MAG and
KEGG orthologue, and `annotation_stats.tsv`, with genes, annotated genes and
distinct KOs per MAG. eggNOG-mapper only reports the genes it could annotate, so
the total gene count comes from Prodigal: the annotated fraction is a real
number, not 100% by construction.

## Hydrocarbon degradation genes

Two curated databases look for the genes that let a MAG degrade hydrocarbons,
on the proteins Prodigal predicts (the same ones eggNOG-mapper annotates):

- [CANT-HYD](https://github.com/dgittins/CANT-HYD-HydrocarbonBiodegradation)
  ([Khot et al. 2022](https://doi.org/10.3389/fmicb.2021.764058)): 37 HMMs of
  marker genes of aerobic and anaerobic degradation (alkane monooxygenases,
  aromatic dioxygenases, fumarate-adding enzymes such as AssA and BssA, ...).
  `hmmsearch --cut_tc` keeps only hits above each model's trusted cutoff; a
  protein that passes several models keeps the best one.
- [HADEG](https://github.com/jarojasva/HADEG)
  ([Rojas-Vargas et al. 2023](https://pubmed.ncbi.nlm.nih.gov/37778093/)):
  experimentally validated proteins of aerobic hydrocarbon degradation, plastic
  degradation and biosurfactant production, each assigned to a compound,
  pathway and gene. Proteins are searched with DIAMOND; a hit needs
  `--hadeg_identity` (50 %, the authors' threshold) and `--hadeg_coverage`
  (70 %) of both proteins, and each protein keeps its best hit. The HADEG
  authors use Proteinortho instead, which also requires reciprocal hits.

`07_function/hydrocarbons/` has one row per protein and database;
`07_function/hydrocarbon_per_mag.tsv` counts the genes of each MAG by database,
marker and pathway. HADEG includes auxiliary genes (rubredoxins, alkyl
hydroperoxide reductases, ...) that are common outside hydrocarbon degraders,
so pathways are better judged by their key enzymes than by any single hit.

Pass the HMM file to `--canthyd_db` and the cloned HADEG repository to
`--hadeg_db`; the newest `HADEG_protein_database_*.faa` in it is used, and its
name is printed in the task log.

## Traceability

Every run writes `run_info.txt` next to the results: pipeline and Nextflow
versions, the exact command line, every parameter and the modification date of
each reference database. eggNOG and GTDB releases are not versioned by name, so
that date is what makes an annotation reproducible months later.

`manifest.json` holds the same information in a form a program can read, and
lists the summary tables the run produced, with paths relative to the
manifest. [magreport](https://github.com/AntonioPuriel/magreport) reads it to
know which tables exist and which pipeline version wrote them. Its format is
described in [docs/manifest.md](docs/manifest.md).

To work on a laptop, copy only `report/`: the summary tables, gzipped, without
the per-contig tables (`depth.txt`, `contig2bin.tsv`), and with their own
manifest. Then `magreport::read_pipeline("report")`.

## Compatibility with magreport

Which version of [magreport](https://github.com/AntonioPuriel/magreport) reads the output of each version of the pipeline:

| mag-pipeline | New output read by magreport | magreport |
|---|---|---|
| < 1.4.0 | `mag_quality.tsv`, `bin_summary.tsv`, `mapping_summary.tsv`, depth and assembly tables | any |
| 1.4.0 | `ko_per_mag.tsv`, `annotation_stats.tsv` (eggNOG) | any |
| 1.4.0 | `mag_abundance.tsv` | ≥ 0.5.0 |
| 1.7.0 | GUNC reports (`--gunc_db`) | ≥ 0.9.0 |
| 1.8.0 | `mimag_quality.tsv` (`--mimag`) | ≥ 0.5.0 |
| 1.9.0 | `hydrocarbon_per_mag.tsv` (CANT-HYD, HADEG) | ≥ 0.5.0 |
| 2.0.0 | `bac120.tree` (`--mag_tree`) | ≥ 0.6.0 |
| 2.0.0 | gene catalog profiles (`--workflow contigs` or `both`) and SingleM | ≥ 0.8.0 |
| 2.1.0 | `manifest.json` (`schema_version` 1.0) and the `report/` folder | ≥ 0.9.0 |
| 2.2.0 | alignments and trees of GTDB-Tk and `--mag_tree` listed in the manifest (`schema_version` 1.1); the alignment of `--mag_tree` in `report/` | ≥ 0.9.1 |
| 2.3.0 | SingleM OTU tables: `singlem_otu_table.tsv.gz` (also in `report/`) and the archives in `09_singlem/otu_tables/` (`schema_version` 1.2) | ≥ 0.12.0 for the diversity |
| 2.4.0 | `--mag_tree` on by default: every run with `--gtdbtk_db` has `bac120.tree` (same files as before) | ≥ 0.6.0 |

- A newer magreport always reads older runs: without `manifest.json` it finds
  the tables by name, and it reads `run_info.txt` for the methods.
- An older magreport ignores the tables it does not know. Before 0.9.0 it does
  not read `manifest.json` nor the gzipped tables of `report/`: point it to the
  whole results directory instead.
- The manifest has its own version: magreport reads the `schema_version` it
  knows and newer minor versions (with a warning), and refuses a newer major
  version, which renames or removes tables. See
  [docs/manifest.md](https://github.com/AntonioPuriel/mag-pipeline/blob/main/docs/manifest.md).

## Taxonomy

Taxonomic classification is optional because the GTDB-Tk reference data is ~100 GB and placing genomes in the reference tree needs a large-memory node. Pass `--gtdbtk_db /path/to/gtdb/release` to enable it; the `process_high_memory` label lets you send only this step to a large-memory partition. The resulting ranks are added to `mag_quality.tsv`, which reports `NA` when taxonomy is not run.

GTDB-Tk's own alignments and placement trees are published in
`06_taxonomy/gtdbtk/<set>/`. They do not include every genome: in GTDB-Tk 2.7,
which has no `--skip_ani_screen`, genomes assigned to a known species by ANI
(skani) are classified without being aligned or placed. In the Marine Honour case study, 37 of 280 bacterial
genomes were missing from them. GTDB-Tk 2.9.0 can place them too with
`--gtdbtk_args '--place_species'`.

The container and the Pyrene profile use GTDB-Tk 2.9.0 (since mag-pipeline
2.6.0) with the GTDB R232 reference data. It places genomes with gPlace instead
of pplacer: for R232 it estimates ~304 GiB for the bacterial tree with 16 CPUs,
so the step gives gPlace 85% of the task memory (`--gtdbtk_gplace_max_memory`)
and gPlace places the tree tile by tile within that limit. Older GTDB-Tk
versions still work: the step passes `--pplacer_cpus` when the installed
version has it.

### De novo tree of the genomes

`--mag_tree` (on by default since 2.4.0; it runs whenever `--gtdbtk_db` is
given) builds a tree of every final genome (the dereplicated
representatives with `--dereplicate`): GTDB-Tk finds its marker genes
(`identify`), aligns them without the GTDB reference genomes (`align
--skip_gtdb_refs`) and FastTree infers the tree (`infer`, WAG + Gamma). There
is one tree per marker set, `bac120` for bacteria and `ar53` for archaea; a
domain with fewer than 3 genomes gets no tree. The step does not place genomes in the reference tree,
so it needs far less memory than classification.

`06_taxonomy/mag_tree/` holds `bac120.tree` (and `ar53.tree`), the alignment
each was built from, and `<marker>.filtered.tsv` with the genomes GTDB-Tk left
out for having too few markers. Leaves are named after the genomes, so the
tree joins directly with `mimag_quality.tsv`, `hydrocarbon_per_mag.tsv` and
`mag_abundance.tsv` (as `magreport::plot_mag_tree()` does). The tree is
unrooted.

## License

MIT
