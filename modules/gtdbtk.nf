process GTDB_TK {
    tag "${id} ${binner}"
    label 'process_high_memory'
    container 'quay.io/biocontainers/gtdbtk:2.9.0--pyhdfd78af_0'
    // The GTDB-Tk alignments and trees go to 06_taxonomy/gtdbtk/<id>_<binner>/:
    // their names are fixed by GTDB-Tk, so each bin set needs its own folder
    publishDir "${params.outdir}/06_taxonomy", mode: 'copy',
        saveAs: { fn -> fn.startsWith('gtdbtk_out/') ? "gtdbtk/${id}_${binner}/" + (fn - 'gtdbtk_out/') : fn }

    input:
    tuple val(id), val(binner), path(bins_dir)
    path db

    // Only the summary is needed downstream. The alignments of the genomes
    // GTDB-Tk placed (genomes assigned by ANI are not aligned) and its
    // placement trees are kept for reference. Adding outputs does not change
    // the task hash, so finished runs pick them up from the cache with -resume.
    output:
    tuple val(id), val(binner), path("${id}_${binner}.gtdbtk.tsv"), emit: summary
    path "gtdbtk_out/align/*.user_msa.fasta*", emit: msa,   optional: true
    path "gtdbtk_out/classify/*.tree",         emit: trees, optional: true
    tuple val("${task.process}"), val('gtdbtk'), eval("gtdbtk --version 2>&1 | grep -m1 -i version | grep -oE '[0-9]+(\\.[0-9]+)+[0-9a-z.-]*' | head -n1 || true"), topic: versions

    script:
    // gPlace memory limit: --gtdbtk_gplace_max_memory, or 85% of the task memory
    // (the rest is for GTDB-Tk itself); a plain number is GiB
    def gplace_mem = params.gtdbtk_gplace_max_memory ?:
        (task.memory ? "${Math.max(1L, (task.memory.toGiga() * 85).intdiv(100))}G" : '64G')
    """
    export GTDBTK_DATA_PATH=\$(readlink -f ${db})

    n_bins=\$(find -L ${bins_dir} -maxdepth 1 -name '*.fa' | wc -l)

    if [ "\$n_bins" -eq 0 ]; then
        echo "No bins in ${bins_dir}: writing an empty classification" >&2
        printf "user_genome\\tclassification\\tclosest_genome_ani\\n" > ${id}_${binner}.gtdbtk.tsv
        exit 0
    fi

    # --skip_ani_screen exists only in some GTDB-Tk versions: it was required in
    # 2.3-2.4 and dropped once skani replaced the Mash pre-screen
    ani_screen=""
    if gtdbtk classify_wf --help 2>&1 | grep -q -- "--skip_ani_screen"; then
        ani_screen="--skip_ani_screen"
    fi

    # Placement: GTDB-Tk 2.8+ places genomes with gPlace, which can work tile by
    # tile under a memory limit (the R232 bacterial tree needs ~304 GiB at once
    # with 16 CPUs); older versions use pplacer, whose memory grows with threads
    placement=""
    if gtdbtk classify_wf --help 2>&1 | grep -q -- "--gplace_max_memory"; then
        placement="--gplace_cpus ${task.cpus} --gplace_max_memory ${gplace_mem}"
    elif gtdbtk classify_wf --help 2>&1 | grep -q -- "--pplacer_cpus"; then
        placement="--pplacer_cpus ${params.gtdbtk_pplacer_cpus}"
    fi

    gtdbtk classify_wf \\
        --genome_dir ${bins_dir} \\
        --extension fa \\
        --out_dir gtdbtk_out \\
        --cpus ${task.cpus} \\
        \$placement \\
        \$ani_screen \\
        ${params.gtdbtk_args}

    gtdbtk_summary.sh gtdbtk_out > ${id}_${binner}.gtdbtk.tsv
    """

    stub:
    """
    printf "user_genome\\tclassification\\tclosest_genome_ani\\n${id}.${binner}.1\\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli\\t98.5\\n" > ${id}_${binner}.gtdbtk.tsv
    mkdir -p gtdbtk_out/align gtdbtk_out/classify
    printf ">${id}.${binner}.1\\nMK\\n" | gzip > gtdbtk_out/align/gtdbtk.bac120.user_msa.fasta.gz
    printf "(${id}.${binner}.1:0.1,ref:0.2);\\n" > gtdbtk_out/classify/gtdbtk.bac120.classify.tree.1.tree
    """
}
