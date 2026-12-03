/*
 * Genes of the final bins (--eggnog_db, --canthyd_db, --hadeg_db).
 *
 * Prodigal runs on each bin on its own (-p single trains on that genome), so
 * the bins are predicted in parallel, one per core. After dereplication one
 * task holds every representative (671 MAGs in PRJNA1340876: 2 h 25 min one
 * after another on 2 cores, over the old 2 h limit). The proteins are joined
 * afterwards in the order of the bin names, so the output is the same as with
 * a serial run. Time limit: conf/base.config.
 */

process PRODIGAL {
    tag "${id} ${binner}"
    label 'process_medium'
    container 'quay.io/biocontainers/prodigal:2.6.3--h7b50bb2_10'
    publishDir "${params.outdir}/07_function/genes", mode: 'copy'

    input:
    tuple val(id), val(binner), path(bins_dir)

    output:
    tuple val(id), val(binner), path("${id}_${binner}.faa"), emit: proteins
    path "${id}_${binner}.gene_counts.tsv",                  emit: counts
    tuple val("${task.process}"), val('prodigal'), eval("prodigal -v 2>&1 | grep -oE '[0-9]+(\\.[0-9]+)+[0-9a-z.-]*' | head -n1 || true"), topic: versions

    script:
    """
    mkdir -p genes

    # -p single: the bins are genomes, not raw metagenomic contigs.
    # xargs exits non-zero if any Prodigal fails, and the task fails with it.
    for fa in ${bins_dir}/*.fa; do
        [ -e "\$fa" ] && printf '%s\\n' "\$fa"
    done | xargs -r -P ${task.cpus} -I {} \\
        sh -c 'prodigal -i "\$1" -a "genes/\$(basename "\$1" .fa).faa" -o /dev/null -p single -q' _ {}

    : > ${id}_${binner}.faa
    printf "bin\\tn_genes\\n" > ${id}_${binner}.gene_counts.tsv

    for fa in ${bins_dir}/*.fa; do
        [ -e "\$fa" ] || continue
        bin=\$(basename "\$fa" .fa)

        # Keep the bin of origin in the sequence name: <bin>|<gene>
        sed "s|^>|>\$bin\\||" "genes/\$bin.faa" >> ${id}_${binner}.faa
        printf "%s\\t%d\\n" "\$bin" "\$(grep -c '^>' "genes/\$bin.faa")" >> ${id}_${binner}.gene_counts.tsv
    done

    rm -rf genes
    """

    stub:
    """
    printf ">%s|k141_1_1 # gene\\nMAKV\\n" "${id}.${binner}.1" > ${id}_${binner}.faa
    printf "bin\\tn_genes\\n${id}.${binner}.1\\t1\\n" > ${id}_${binner}.gene_counts.tsv
    """
}
