/*
 * Taxonomic profile of every sample from its reads, with SingleM.
 *
 * Independent of assembly and binning: SingleM finds reads of single-copy
 * marker genes and classifies them against its metapackage (GTDB). It sees
 * the organisms that were never assembled or binned, which is what the MAGs
 * miss (in Marine Honour, almost all archaea). It is also the profile the
 * original study used to check its MAGs.
 *
 * --singlem_db is the folder written by `singlem data --output-directory`, or
 * the metapackage folder inside it (the one with CONTENTS.json).
 *
 * Besides the taxonomic profile, each sample keeps its OTUs (the distinct
 * windows of the marker genes, named or not): a plain OTU table, gathered by
 * SINGLEM_SUMMARY for diversity, and the archive OTU table
 * (otu_tables/<sample>.otu.json.gz, with the read names), from which
 * `singlem appraise` and `singlem renew` run without the reads. SingleM 0.21.3
 * does not read a gzipped archive: gunzip it first.
 */

process SINGLEM {
    tag "${sample}"
    label 'process_medium'
    container 'quay.io/biocontainers/singlem:0.21.3--pyhdfd78af_0'
    publishDir "${params.outdir}/09_singlem", mode: 'copy',
        saveAs: { f -> f.endsWith('.singlem.tsv') ? "profiles/${f}" : (f.startsWith('otu_tables/') ? f : null) }

    input:
    tuple val(sample), path(r1), path(r2)
    path db

    output:
    path "${sample}.singlem.tsv", emit: profile
    path "${sample}.otu_table.tsv", emit: otu_table
    path "otu_tables/${sample}.otu.json.gz", emit: archive
    tuple val("${task.process}"), val('singlem'), eval("singlem --version 2>&1 | grep -oE '[0-9]+(\\.[0-9]+)+[0-9a-z.-]*' | head -n1 || true"), topic: versions

    script:
    """
    set -euo pipefail

    # SingleM wants the folder that holds CONTENTS.json. `singlem data` puts it
    # one level down (<dir>/S<version>.GTDB_r<release>.metapackage_<date>.smpkg.zb),
    # so accept either folder
    db_dir=\$(readlink -f ${db})
    if [ -f "\$db_dir/CONTENTS.json" ]; then
        metapackage=\$db_dir
    else
        shopt -s nullglob
        found=( "\$db_dir"/*/CONTENTS.json )
        shopt -u nullglob
        if [ "\${#found[@]}" -ne 1 ]; then
            echo "--singlem_db: expected one metapackage (a folder with CONTENTS.json) in \$db_dir, found \${#found[@]}" >&2
            exit 1
        fi
        metapackage=\$(dirname "\${found[0]}")
    fi
    echo "SingleM metapackage: \$metapackage" >&2
    export SINGLEM_METAPACKAGE_PATH=\$metapackage

    # Temporary files in the task folder, not in the node's /tmp: on some
    # clusters /tmp is in memory, and SingleM writes large chunks there
    mkdir -p tmp
    export TMPDIR=\$PWD/tmp

    # SingleM runs one DIAMOND per thread, each with its own memory: half as
    # many threads as cores leaves about 4 GB per DIAMOND (with 16 GB and 8
    # threads they ran out of memory on 12-16 Gbase samples)
    singlem pipe \\
        -1 ${r1} \\
        -2 ${r2} \\
        -p raw_profile.tsv \\
        --otu-table raw_otu_table.tsv \\
        --archive-otu-table raw_archive.json \\
        --threads ${Math.max(1, task.cpus.intdiv(2))}

    rm -rf tmp

    # SingleM names the sample after the read file: use the samplesheet name.
    # In the OTU table the sample is the second column (gene, sample, ...)
    awk -v s="${sample}" 'BEGIN { FS = OFS = "\\t" } NR == 1 { print; next } { \$1 = s; print }' \\
        raw_profile.tsv > ${sample}.singlem.tsv
    awk -v s="${sample}" 'BEGIN { FS = OFS = "\\t" } NR == 1 { print; next } { \$2 = s; print }' \\
        raw_otu_table.tsv > ${sample}.otu_table.tsv

    mkdir -p otu_tables
    python3 - "${sample}" raw_archive.json otu_tables/${sample}.otu.json <<'PYEOF'
import json, sys
sample, src, dest = sys.argv[1:]
with open(src) as f:
    archive = json.load(f)
i = archive["fields"].index("sample")
for otu in archive["otus"]:
    otu[i] = sample
with open(dest, "w") as f:
    json.dump(archive, f)
PYEOF
    gzip -n otu_tables/${sample}.otu.json
    rm raw_otu_table.tsv raw_archive.json
    """

    stub:
    """
    printf "sample\\tcoverage\\ttaxonomy\\n${sample}\\t10.0\\tRoot; d__Bacteria\\n${sample}\\t1.0\\tRoot; d__Archaea\\n" > ${sample}.singlem.tsv
    printf "gene\\tsample\\tsequence\\tnum_hits\\tcoverage\\ttaxonomy\\nS3.1\\t${sample}\\tACGT\\t3\\t4.5\\tRoot; d__Bacteria\\n" > ${sample}.otu_table.tsv
    mkdir -p otu_tables
    printf '{"version": 4, "fields": ["gene", "sample", "sequence", "num_hits", "coverage", "taxonomy"], "otus": []}' | gzip -n > otu_tables/${sample}.otu.json.gz
    """
}

/*
 * The profiles of all samples together: one table with coverage and relative
 * abundance of every taxon, and site-by-taxon tables of relative abundance at
 * each rank from domain to species. Also the OTU tables of all samples in one
 * (singlem_otu_table.tsv.gz), for a diversity that does not depend on naming
 * the taxa.
 */
process SINGLEM_SUMMARY {
    label 'process_low'
    container 'quay.io/biocontainers/singlem:0.21.3--pyhdfd78af_0'
    publishDir "${params.outdir}/09_singlem", mode: 'copy'

    input:
    path profiles
    path otu_tables

    output:
    path "singlem_*.tsv", emit: tables
    path "singlem_otu_table.tsv.gz", emit: otu_table

    script:
    """
    set -euo pipefail
    files=\$(ls *.singlem.tsv | sort)

    singlem summarise \\
        --input-taxonomic-profiles \$files \\
        --output-taxonomic-profile-with-extras singlem_profiles_with_extras.tsv

    for level in domain phylum class order family genus species; do
        singlem summarise \\
            --input-taxonomic-profiles \$files \\
            --output-species-by-site-relative-abundance singlem_\${level}.tsv \\
            --output-species-by-site-level \$level
    done

    # One header, then the OTUs of every sample
    otus=( *.otu_table.tsv )
    {
        head -n 1 "\${otus[0]}"
        for f in "\${otus[@]}"; do tail -n +2 "\$f"; done
    } | gzip -n > singlem_otu_table.tsv.gz
    """

    stub:
    """
    for t in profiles_with_extras domain phylum class order family genus species; do
        printf "sample\\ttaxonomy\\n" > singlem_\$t.tsv
    done
    printf "gene\\tsample\\tsequence\\tnum_hits\\tcoverage\\ttaxonomy\\n" | gzip -n > singlem_otu_table.tsv.gz
    """
}
