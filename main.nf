#!/usr/bin/env nextflow
/*
 * mag-pipeline: MAG recovery from paired-end shotgun metagenomes
 * Author: Antonio Puriel Hernández
 */

include { FASTP           } from './modules/fastp'
include { MEGAHIT         } from './modules/megahit'
include { FILTER_CONTIGS  } from './modules/filter_contigs'
include { BOWTIE2_BUILD   } from './modules/bowtie2_build'
include { MAP_DEPTH; MERGE_DEPTHS; MERGE_CONCOCT_COV; CONCOCT_CUTUP } from './modules/map_depth'
include { MAPPING_SUMMARY } from './modules/mapping_summary'
include { METABAT2        } from './modules/metabat2'
include { CONCOCT         } from './modules/concoct'
include { BIN_SUMMARY     } from './modules/bin_summary'
include { DAS_TOOL        } from './modules/dastool'
include { CHECKM2         } from './modules/checkm2'
include { MAG_QUALITY     } from './modules/mag_quality'
include { GTDB_TK         } from './modules/gtdbtk'
include { PRODIGAL           } from './modules/prodigal'
include { EGGNOG_MAPPER      } from './modules/eggnog_mapper'
include { FUNCTIONAL_SUMMARY } from './modules/functional_summary'
include { MAG_ABUNDANCE      } from './modules/mag_abundance'
include { GALAH              } from './modules/galah'
include { GUNC               } from './modules/gunc'
include { BARRNAP            } from './modules/barrnap'
include { TRNASCAN           } from './modules/trnascan'
include { MIMAG_QUALITY      } from './modules/mimag_quality'
include { CANTHYD             } from './modules/canthyd'
include { HADEG               } from './modules/hadeg'
include { HYDROCARBON_SUMMARY } from './modules/hydrocarbon_summary'
include { MAG_TREE            } from './modules/mag_tree'

// Contig branch (--workflow contigs or both)
include { PRODIGAL_CONTIGS             } from './modules/prodigal_contigs'
include { GENE_CATALOG; SPLIT_CATALOG  } from './modules/gene_catalog'
include { GENE_ABUNDANCE               } from './modules/gene_abundance'
include { CAT_CONTIGS                  } from './modules/cat_contigs'
include { CONTIG_PROFILES              } from './modules/contig_profiles'
include { EGGNOG_MAPPER as EGGNOG_GENES } from './modules/eggnog_mapper'
include { CANTHYD as CANTHYD_GENES     } from './modules/canthyd'
include { HADEG as HADEG_GENES         } from './modules/hadeg'

// Read-based taxonomic profile, independent of assembly
include { SINGLEM; SINGLEM_SUMMARY     } from './modules/singlem'

workflow {

    // ---- Parameter checks ----
    if (!params.input) {
        error "Please provide a samplesheet with --input"
    }
    if (!(params.workflow in ['mags', 'contigs', 'both'])) {
        error "--workflow must be 'mags', 'contigs' or 'both' (got '${params.workflow}')"
    }
    // mags: genomes from binning; contigs: gene catalog of all filtered
    // contigs, without binning; both: the two branches on the same assemblies
    def run_mags    = params.workflow in ['mags', 'both']
    def run_contigs = params.workflow in ['contigs', 'both']

    if (!run_mags) {
        def ignored = ['refine', 'dereplicate', 'mimag', 'gunc_exclude'].findAll { p -> params[p] } +
                      ['gtdbtk_db', 'gunc_db'].findAll { p -> params[p] }
        if (ignored) {
            log.warn "--workflow contigs: ${ignored.collect { p -> '--' + p }.join(', ')} only act on MAGs and are ignored"
        }
    }
    if (params.cat_db && !run_contigs) {
        log.warn "--cat_db classifies contigs: it is ignored unless --workflow is 'contigs' or 'both'"
    }

    if (!(params.assembly_mode in ['coassembly', 'group', 'per_sample'])) {
        error "--assembly_mode must be 'coassembly', 'group' or 'per_sample' (got '${params.assembly_mode}'). See docs/assembly_strategies.md"
    }

    if (params.assembly_mode in ['group', 'per_sample'] && !params.dereplicate) {
        log.warn "--assembly_mode ${params.assembly_mode} builds more than one assembly: the same genome can be " +
                 "recovered once per assembly, so MAGs may be redundant across assemblies. " +
                 "Use --dereplicate before counting genomes (see docs/assembly_strategies.md)."
    }
    if (params.gunc_exclude && !params.gunc_db) {
        error "--gunc_exclude needs --gunc_db: GUNC has to run to know which genomes are chimeric"
    }
    if (params.gunc_exclude && !params.dereplicate) {
        log.warn "--gunc_exclude only acts on dereplication: without --dereplicate, chimeric genomes are flagged in mag_quality.tsv but kept"
    }
    if (params.dereplicate && params.skip_checkm2) {
        error "--dereplicate needs CheckM2 to choose the best genome of each cluster: remove --skip_checkm2"
    }
    // The tree is on by default: without GTDB-Tk it is skipped with a warning
    if (params.mag_tree && !params.gtdbtk_db && run_mags) {
        log.warn "No tree of the MAGs: --mag_tree needs --gtdbtk_db (the tree is built from the GTDB-Tk marker genes). Give --gtdbtk_db, or --mag_tree false to silence this"
    }
    if (params.mimag && params.skip_checkm2) {
        error "--mimag needs CheckM2 completeness and contamination: remove --skip_checkm2"
    }
    if (params.mimag && !params.dereplicate) {
        log.info "--mimag without --dereplicate: rRNA and tRNA genes are searched in every final bin of every assembly"
    }
    if (params.map_all_samples && params.assembly_mode == 'coassembly') {
        log.info "--map_all_samples has no effect with --assembly_mode coassembly: every sample is already mapped"
    }

    def binners = params.binners.toString().tokenize(',').collect { b -> b.trim() }
    def unknown_binners = binners - ['concoct', 'metabat2']
    if (!binners || unknown_binners) {
        error "--binners must be a comma-separated list of: concoct, metabat2 (got '${params.binners}')"
    }
    if (params.refine && binners.size() < 2) {
        log.warn "--refine with a single binner: DAS_Tool will only filter bins, not combine binners"
    }
    if (run_mags && !params.skip_checkm2 && !params.checkm2_db && !workflow.stubRun) {
        error "Please provide the CheckM2 database with --checkm2_db, or skip MAG quality assessment with --skip_checkm2"
    }

    // ---- Read samplesheet: sample,fastq_1,fastq_2[,group] ----
    samplesheet = channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (params.assembly_mode == 'group' && !row.group) {
                error "--assembly_mode group needs a 'group' column in the samplesheet (sample '${row.sample}' has none)"
            }
            tuple(row.sample, file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true), row.group ?: 'all')
        }

    reads_ch      = samplesheet.map { sample, r1, r2, _group -> tuple(sample, r1, r2) }
    sample_groups = samplesheet.map { sample, _r1, _r2, group -> tuple(sample, group) }

    // ---- Quality control ----
    // --skip_fastp: the samplesheet already points to trimmed reads
    if (params.skip_fastp) {
        trimmed_reads = reads_ch
    } else {
        FASTP(reads_ch)
        trimmed_reads = FASTP.out.reads
    }

    // Trimmed reads with the group of each sample: sample, r1, r2, group
    trimmed = trimmed_reads.join(sample_groups)

    // ---- Assembly input (see docs/assembly_strategies.md) ----
    if (params.assembly_mode == 'coassembly') {
        // one assembly with every sample
        assembly_input = trimmed
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map { samples ->
                tuple('coassembly', samples.collect { s -> s[1] }, samples.collect { s -> s[2] })
            }
    } else if (params.assembly_mode == 'group') {
        // one co-assembly per value of the group column
        assembly_input = trimmed
            .map { sample, r1, r2, group -> tuple(group, sample, r1, r2) }
            .groupTuple(sort: { a, b -> a.toString() <=> b.toString() })
            .map { group, _samples, r1s, r2s -> tuple(group, r1s, r2s) }
    } else {
        // one assembly per sample
        assembly_input = trimmed
            .map { sample, r1, r2, _group -> tuple(sample, [r1], [r2]) }
    }

    // ---- Assembly and contig filtering ----
    MEGAHIT(assembly_input)
    FILTER_CONTIGS(MEGAHIT.out.contigs)

    // ---- Read mapping (BAMs are deleted inside MAP_DEPTH) ----
    BOWTIE2_BUILD(FILTER_CONTIGS.out.contigs)

    // CONCOCT needs its 10 kb pieces before mapping, to compute its coverage
    // while each BAM still exists
    if (run_mags && 'concoct' in binners) {
        CONCOCT_CUTUP(FILTER_CONTIGS.out.contigs)
        beds = CONCOCT_CUTUP.out.cutup.map { id, _fa, bed -> tuple(id, bed) }
    } else {
        no_bed = file("${projectDir}/assets/NO_FILE")
        beds   = FILTER_CONTIGS.out.contigs.map { id, _contigs -> tuple(id, no_bed) }
    }

    // id, index, bed
    index_bed = BOWTIE2_BUILD.out.index.join(beds)

    reads_for_mapping = trimmed.map { sample, r1, r2, _group -> tuple(sample, r1, r2) }

    if (params.assembly_mode == 'coassembly' || params.map_all_samples) {
        // every sample is mapped against every assembly: more coverage
        // profiles for binning, at the cost of more mapping jobs
        mapping_input = index_bed
            .combine(reads_for_mapping)
    } else if (params.assembly_mode == 'group') {
        // each sample is mapped against the co-assembly of its own group
        mapping_input = index_bed
            .combine(trimmed.map { sample, r1, r2, group -> tuple(group, sample, r1, r2) }, by: 0)
    } else {
        // each sample is mapped against its own assembly
        mapping_input = index_bed
            .join(reads_for_mapping)
            .map { id, index, bed, r1, r2 -> tuple(id, index, bed, id, r1, r2) }
    }

    // id, index, bed, sample, r1, r2
    MAP_DEPTH(mapping_input)
    MAPPING_SUMMARY(MAP_DEPTH.out.log.collect())

    // Number of alignments expected per assembly. With it, the coverage of an
    // assembly is merged (and its binning starts) as soon as its own alignments
    // finish, instead of waiting for every alignment of every assembly.
    if (params.assembly_mode == 'coassembly' || params.map_all_samples) {
        // every sample against every assembly
        n_expected = FILTER_CONTIGS.out.contigs
            .map { id, _contigs -> id }
            .combine(samplesheet.count())
    } else if (params.assembly_mode == 'group') {
        // the samples of each group against their own co-assembly
        n_expected = sample_groups
            .map { sample, group -> tuple(group, sample) }
            .groupTuple()
            .map { group, samples -> tuple(group, samples.size()) }
    } else {
        // each sample against its own assembly
        n_expected = FILTER_CONTIGS.out.contigs.map { id, _contigs -> tuple(id, 1) }
    }

    // ---- Contig coverage per assembly (input for binning) ----
    // The files of each assembly are grouped as soon as all have arrived, and
    // sorted by name so that merged columns keep the same order in every run
    MERGE_DEPTHS(
        MAP_DEPTH.out.depth
            .map { id, _sample, depth -> tuple(id, depth) }
            .combine(n_expected, by: 0)
            .map { id, depth, n -> tuple(groupKey(id, n), depth) }
            .groupTuple(sort: true)
            .map { key, depths -> tuple(key.getGroupTarget(), depths) }
    )
    depth_ch = MERGE_DEPTHS.out.depth

    // ================================================================
    // MAG branch (--workflow mags or both)
    // ================================================================
    if (run_mags) {
        // ---- Binning ----
        bins_ch = channel.empty()

        if ('metabat2' in binners) {
            METABAT2(FILTER_CONTIGS.out.contigs.join(depth_ch))
            bins_ch = bins_ch.mix(METABAT2.out.bins)
        }

        if ('concoct' in binners) {
            MERGE_CONCOCT_COV(
                MAP_DEPTH.out.concoct_cov
                    .map { id, _sample, cov -> tuple(id, cov) }
                    .combine(n_expected, by: 0)
                    .map { id, cov, n -> tuple(groupKey(id, n), cov) }
                    .groupTuple(sort: true)
                    .map { key, covs -> tuple(key.getGroupTarget(), covs) }
            )
            // id, contigs, cutup_fa, coverage
            CONCOCT(
                FILTER_CONTIGS.out.contigs
                    .join(CONCOCT_CUTUP.out.cutup.map { id, fa, _bed -> tuple(id, fa) })
                    .join(MERGE_CONCOCT_COV.out.coverage)
            )
            bins_ch = bins_ch.mix(CONCOCT.out.bins)
        }

        // ---- Bin refinement (optional) ----
        if (params.refine) {
            dastool_input = FILTER_CONTIGS.out.contigs
                .join(bins_ch.map { id, _binner, dir -> tuple(id, dir) }.groupTuple(size: binners.size()))

            DAS_TOOL(dastool_input)
            final_bins = DAS_TOOL.out.bins
            all_bins   = bins_ch.mix(DAS_TOOL.out.bins)
        } else {
            final_bins = bins_ch
            all_bins   = bins_ch
        }

        BIN_SUMMARY(all_bins.map { _id, _binner, dir -> dir }.collect())

        // Contig-to-bin map and coverage of every MAG in every sample, the input
        // for abundance figures downstream
        MAG_ABUNDANCE(
            all_bins.map { _id, _binner, dir -> dir }.collect(),
            depth_ch.map { _id, depth -> depth }.collect()
        )

        // Bins passed to taxonomy and annotation: all final bins, or only the
        // dereplicated representatives with --dereplicate
        annotation_bins = final_bins

        // ---- Chimera check (optional, needs the GUNC database) ----
        // Runs per assembly, next to CheckM2; it flags chimeric genomes but does
        // not change any bin
        gunc_reports = channel.empty()
        if (params.gunc_db) {
            gunc_db = file(params.gunc_db, checkIfExists: !workflow.stubRun)
            GUNC(final_bins, gunc_db)
            gunc_reports = GUNC.out.report.map { _id, _binner, report -> report }
        }

        // ---- MAG quality ----
        if (!params.skip_checkm2) {
            checkm2_db = params.checkm2_db
                ? file(params.checkm2_db, checkIfExists: !workflow.stubRun)
                : file("${projectDir}/assets/NO_FILE")

            CHECKM2(final_bins, checkm2_db)
            checkm2_reports = CHECKM2.out.report.map { _id, _binner, report -> report }
            reports = checkm2_reports

            // ---- Dereplication (optional): one representative per cluster ----
            // Runs once, when the bins and CheckM2 reports of every assembly are ready
            if (params.dereplicate) {
                GALAH(
                    final_bins.map { _id, _binner, dir -> dir }.collect(),
                    reports.collect(),
                    params.gunc_db ? gunc_reports.collect() : file("${projectDir}/assets/NO_FILE")
                )
                annotation_bins = GALAH.out.representatives
                    .map { dir -> tuple('dereplicated', 'galah', dir) }
            }

            // ---- Taxonomy (optional, needs the GTDB-Tk reference data) ----
            gtdbtk_reports = channel.empty()
            if (params.gtdbtk_db) {
                gtdbtk_db = file(params.gtdbtk_db, checkIfExists: !workflow.stubRun)
                GTDB_TK(annotation_bins, gtdbtk_db)
                gtdbtk_reports = GTDB_TK.out.summary.map { _id, _binner, summary -> summary }
                reports = reports.mix(gtdbtk_reports)

                // ---- De novo tree of every final genome (optional) ----
                // GTDB-Tk does not align the genomes it assigns by ANI, so its
                // own trees miss them: identify + align --skip_gtdb_refs + infer
                if (params.mag_tree) {
                    MAG_TREE(annotation_bins.map { _id, _binner, dir -> dir }.collect(), gtdbtk_db)
                }
            }

            // ---- MIMAG standard (optional): rRNA and tRNA genes ----
            // Run on the same genomes as taxonomy: the dereplicated representatives
            // with --dereplicate. They only add steps after galah, so they can be
            // added to a finished run with -resume
            if (params.mimag) {
                BARRNAP(annotation_bins)
                TRNASCAN(annotation_bins)
                no_file = file("${projectDir}/assets/NO_FILE")
                MIMAG_QUALITY(
                    BIN_SUMMARY.out.tsv,
                    checkm2_reports.collect(),
                    BARRNAP.out.summary.map { _id, _binner, tsv -> tsv }.collect(),
                    TRNASCAN.out.summary.map { _id, _binner, tsv -> tsv }.collect(),
                    params.gunc_db   ? gunc_reports.collect()   : no_file,
                    params.gtdbtk_db ? gtdbtk_reports.collect() : no_file
                )
            }

            MAG_QUALITY(BIN_SUMMARY.out.tsv, reports.mix(gunc_reports).collect())
        }
        else if (params.gtdbtk_db) {
            log.warn "--gtdbtk_db is ignored when --skip_checkm2 is set"
        }

        // ---- Gene calling: for eggNOG and the hydrocarbon databases ----
        if (params.eggnog_db || params.canthyd_db || params.hadeg_db) {
            PRODIGAL(annotation_bins)
        }

        // ---- Functional annotation (optional, needs the eggNOG database) ----
        if (params.eggnog_db) {
            eggnog_db = file(params.eggnog_db, checkIfExists: !workflow.stubRun)

            EGGNOG_MAPPER(PRODIGAL.out.proteins, eggnog_db)
            FUNCTIONAL_SUMMARY(
                EGGNOG_MAPPER.out.annotations.map { _id, _binner, ann -> ann }.collect(),
                PRODIGAL.out.counts.collect()
            )
        }

        // ---- Hydrocarbon degradation genes (optional) ----
        // CANT-HYD: HMMs of aerobic and anaerobic marker genes (trusted cutoffs)
        // HADEG: experimentally validated aerobic degradation proteins, by pathway
        if (params.canthyd_db || params.hadeg_db) {
            no_file = file("${projectDir}/assets/NO_FILE")
            canthyd_hits = no_file
            hadeg_hits   = no_file

            if (params.canthyd_db) {
                canthyd_hmm = file(params.canthyd_db, checkIfExists: !workflow.stubRun)
                CANTHYD(PRODIGAL.out.proteins, canthyd_hmm)
                canthyd_hits = CANTHYD.out.hits.map { _id, _binner, tsv -> tsv }.collect()
            }
            if (params.hadeg_db) {
                hadeg_dir = file(params.hadeg_db, checkIfExists: !workflow.stubRun)
                HADEG(PRODIGAL.out.proteins, hadeg_dir)
                hadeg_hits = HADEG.out.hits.map { _id, _binner, tsv -> tsv }.collect()
            }

            HYDROCARBON_SUMMARY(canthyd_hits, hadeg_hits)
        }
    }

    // ================================================================
    // Contig branch (--workflow contigs or both): the whole community,
    // without reconstructing genomes
    // ================================================================
    if (run_contigs) {

        // ---- Genes of every filtered contig ----
        PRODIGAL_CONTIGS(FILTER_CONTIGS.out.contigs)

        // ---- Non-redundant gene catalog of all assemblies ----
        GENE_CATALOG(
            PRODIGAL_CONTIGS.out.genes.map { _id, _faa, fna -> fna }.collect(),
            PRODIGAL_CONTIGS.out.genes.map { _id, faa, _fna -> faa }.collect()
        )

        // ---- Abundance: each gene takes the depth of its contig ----
        // The depth tables are those of binning: no new mapping
        GENE_ABUNDANCE(
            GENE_CATALOG.out.clusters,
            depth_ch.map { _id, depth -> depth }.collect()
        )

        // ---- Function of the catalog genes, in pieces ----
        no_file      = file("${projectDir}/assets/NO_FILE")
        eggnog_genes = no_file
        canthyd_genes = no_file
        hadeg_genes  = no_file

        if (params.eggnog_db || params.canthyd_db || params.hadeg_db) {
            SPLIT_CATALOG(GENE_CATALOG.out.proteins)
            // id 'catalog', piece 'chunkNNN': outputs are named catalog_chunkNNN.*
            catalog_chunks = SPLIT_CATALOG.out.chunks
                .flatten()
                .map { f -> tuple('catalog', f.baseName.tokenize('_')[1], f) }

            if (params.eggnog_db) {
                EGGNOG_GENES(catalog_chunks, file(params.eggnog_db, checkIfExists: !workflow.stubRun))
                eggnog_genes = EGGNOG_GENES.out.annotations.map { _id, _chunk, ann -> ann }.collect()
            }
            if (params.canthyd_db) {
                CANTHYD_GENES(catalog_chunks, file(params.canthyd_db, checkIfExists: !workflow.stubRun))
                canthyd_genes = CANTHYD_GENES.out.hits.map { _id, _chunk, tsv -> tsv }.collect()
            }
            if (params.hadeg_db) {
                HADEG_GENES(catalog_chunks, file(params.hadeg_db, checkIfExists: !workflow.stubRun))
                hadeg_genes = HADEG_GENES.out.hits.map { _id, _chunk, tsv -> tsv }.collect()
            }
        }

        // ---- Taxonomy of every contig (optional, needs the CAT database) ----
        cat_tables = no_file
        if (params.cat_db) {
            CAT_CONTIGS(
                FILTER_CONTIGS.out.contigs.join(PRODIGAL_CONTIGS.out.genes.map { id, faa, _fna -> tuple(id, faa) }),
                file(params.cat_db, checkIfExists: !workflow.stubRun)
            )
            cat_tables = CAT_CONTIGS.out.classification.map { _id, tsv -> tsv }.collect()
        }

        // ---- KO, hydrocarbon marker and taxon x sample tables ----
        CONTIG_PROFILES(GENE_ABUNDANCE.out.tpm, eggnog_genes, canthyd_genes, hadeg_genes, cat_tables)
    }

    // ---- Read-based taxonomic profile (optional, needs the SingleM metapackage) ----
    // Independent of the assembly: runs with any --workflow
    if (params.singlem_db) {
        SINGLEM(
            trimmed.map { sample, r1, r2, _group -> tuple(sample, r1, r2) },
            file(params.singlem_db, checkIfExists: !workflow.stubRun)
        )
        SINGLEM_SUMMARY(SINGLEM.out.profile.collect(), SINGLEM.out.otu_table.collect())
    }

    // ---- Versions of the tools ----
    // Every module reports the version of its tools, as the tool itself gives
    // it in the task's own environment, on the `versions` topic. One line per
    // process and tool; workflow.onComplete puts them in manifest.json.
    channel.topic('versions')
        .map { proc, tool, version ->
            def v = version.toString().trim()
            "${proc}\t${tool}\t${v ?: 'unknown'}".toString()
        }
        .unique()
        .collectFile(name: 'software_versions.tsv', storeDir: "${params.outdir}/pipeline_info",
                     newLine: true, sort: true)
}
