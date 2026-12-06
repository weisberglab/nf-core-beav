process DEFENSEFINDER_MODELS{
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a4/a440d78adc24509bc9701ca48cdb6dd5c0ee8f1dffc28fdb947bbf7d404eaf81/data'
        : 'community.wave.seqera.io/library/macsyfinder_python_pip_mdmparis-defense-finder:948fc299f90c3175'}"

    input:
    val(signal)

    output:
    path("models"), emit: db, optional: true
    tuple val("${task.process}"), val('defense-finder'), eval("defense-finder --version 2>&1 | head -n 1"), emit: versions_defensefinder, topic: versions

    script:
    """
    export HOME=\$PWD
    export TMPDIR=./tmp
    export MACSYDATA_CACHE=./tmp/tmp-macsy-cache

    mkdir -p models
    if macsydata install --org mdmparis --target models defense-finder-models==2.0.2 > defensefinder-models.log 2>&1; then
        cat defensefinder-models.log
    else
        status=\$?
        cat defensefinder-models.log >&2
        if grep -Eqi 'You reach the maximum number of request per hour to github|API rate limit exceeded' defensefinder-models.log; then
            echo "WARNING: DefenseFinder model download was rate-limited by GitHub; skipping DefenseFinder for this run." >&2
            rm -rf models
            exit 0
        fi
        exit \$status
    fi

    if macsydata install --target models CasFinder==3.1.0 > casfinder-models.log 2>&1; then
        cat casfinder-models.log
    else
        status=\$?
        cat casfinder-models.log >&2
        if grep -Eqi 'You reach the maximum number of request per hour to github|API rate limit exceeded' casfinder-models.log; then
            echo "WARNING: DefenseFinder model download was rate-limited by GitHub; skipping DefenseFinder for this run." >&2
            rm -rf models
            exit 0
        fi
        exit \$status
    fi

    mv models/CasFinder-3.1.0/ models/CasFinder/ 2>/dev/null || true
    mv models/defense-finder-models-2.0.2/ models/defense-finder-models 2>/dev/null || true
    """

    stub:
    """
    mkdir defense-finder-models
    """
}