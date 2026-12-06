process CHECK_BEAVDB_VERSION {
    cache false
    tag 'BEAV_DB_VERSION'
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/9f/9f775d2fb86a98a1734a6ad57032d90bcb34764f962355e310419610cb81c75a/data'
        : 'community.wave.seqera.io/library/git_pip_xargs:f99afc36686ff455'}"
    containerOptions {
        workflow.containerEngine in ['singularity', 'apptainer']
            ? "-B ${beavParent}:${beavParent}"
            : "-v ${beavParent}:${beavParent}"
    }

    input:
    tuple val(beavDir), val(beavParent)

    output:
    tuple val(beavDir), val(beavParent), eval("cat remote_version.txt"), eval("cat local_state.txt"), emit: state

    script:
    """
    set -euo pipefail

    GITHUB_REPO="https://github.com/weisberglab/beavDB.git"
    REMOTE_VERSION=\$(git ls-remote "\$GITHUB_REPO" HEAD | awk '{print \$1}')
    if [[ -z "\$REMOTE_VERSION" ]]; then
        echo "FATAL: Could not retrieve beavDB remote version." >&2
        exit 1
    fi

    if git -C "${beavDir}/mainDB" rev-parse --git-dir >/dev/null 2>&1; then
        printf 'PRESENT\\n' > local_state.txt
    else
        printf 'MISSING\\n' > local_state.txt
    fi

    printf '%s\\n' "\$REMOTE_VERSION" > remote_version.txt
    """

    stub:
    """
    printf 'stub-version\\n' > remote_version.txt
    printf 'MISSING\\n' > local_state.txt
    """
}

process PRECHECK_INSTALL {
    tag "BEAV_DB"
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/9f/9f775d2fb86a98a1734a6ad57032d90bcb34764f962355e310419610cb81c75a/data'
        : 'community.wave.seqera.io/library/git_pip_xargs:f99afc36686ff455'}"
    containerOptions {
        workflow.containerEngine in ['singularity', 'apptainer']
            ? "-B ${beavParent}:${beavParent}"
            : "-v ${beavParent}:${beavParent}"
    }

    input:
    tuple val(beavDir), val(beavParent), val(remoteVersion), val(localState)

    output:
    path("mainDB/"), emit: signal
    tuple val("${task.process}"), val('git'), eval("git -v 2>&1 | head -n 1"), emit: versions_git, topic: versions

    script:
    """
    set -euo pipefail

    GITHUB_REPO="https://github.com/weisberglab/beavDB.git"
    mkdir -p "${beavDir}"

    if ! git -C "${beavDir}/mainDB" rev-parse --git-dir >/dev/null 2>&1; then
        echo "beavDB repository missing; installing"
        git clone --no-checkout "\$GITHUB_REPO" "${beavDir}/mainDB"
    fi

    LOCAL_VERSION=\$(git -C "${beavDir}/mainDB" rev-parse HEAD)
    if [[ "\$LOCAL_VERSION" != "${remoteVersion}" ]]; then
        echo "beavDB version differs; updating to ${remoteVersion}"
        git -C "${beavDir}/mainDB" fetch --depth 1 origin "${remoteVersion}"
        git -C "${beavDir}/mainDB" checkout --force --detach "${remoteVersion}"
        git -C "${beavDir}/mainDB" reset --hard "${remoteVersion}"
    else
        echo "beavDB is current at ${remoteVersion}"
    fi

    cp -a "${beavDir}/mainDB" mainDB
    """

    stub:
    """
    mkdir -p "mainDB"
    """
}