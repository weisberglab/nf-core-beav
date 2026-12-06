process MACSYFINDER_MACSYFINDER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/36/3663af6bb6052500138cf4839c085a075a6accdbbd8e98d12ce0096479b6ef0c/data'
        : 'community.wave.seqera.io/library/macsyfinder_biopython_pandas_python_requests:24fd15ebb70bfa28'}"

    input:
    tuple val(meta), path(faa)
    path(db)

    output:
    tuple val(meta), path("${prefix}_best_solution.tsv"), emit: tsv, optional: true
    path "versions.yml"                             , emit: versions

    script:
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p results

    if macsyfinder --db-type ordered_replicon \\
                --sequence-db ${faa} \\
                --models-dir ${db} \\
                --models TXSScan \\
                --out-dir ./results > macsyfinder.log 2>&1; then
        cat macsyfinder.log
    else
        status=\$?
        cat macsyfinder.log >&2
        if grep -Eqi 'You reach the maximum number of request per hour to github|API rate limit exceeded' macsyfinder.log; then
            echo "WARNING: Ignoring MacSyFinder GitHub rate-limit failure for ${meta.id}; no MacSyFinder result will be emitted." >&2
            cat <<-END_VERSIONS > versions.yml
    ${task.process}:
        macsyfinder: \$(macsyfinder --version 2>&1 | head -n 1)
        macsydata: \$(macsydata --version 2>&1 | head -n 1)
    END_VERSIONS
            exit 0
        fi
        exit \$status
    fi

    mv ./results/best_solution.tsv ${prefix}_best_solution.tsv

    cat <<-END_VERSIONS > versions.yml
    ${task.process}:
        macsyfinder: \$(macsyfinder --version 2>&1 | head -n 1)
        macsydata: \$(macsydata --version 2>&1 | head -n 1)
    END_VERSIONS
    """

    stub:
    """
    touch ${prefix}_best_solution.tsv

    cat <<-END_VERSIONS > versions.yml
    ${task.process}:
        macsyfinder: \$(macsyfinder --version 2>&1 | head -n 1)
        macsydata: \$(macsydata --version 2>&1 | head -n 1)
    END_VERSIONS
    """
}