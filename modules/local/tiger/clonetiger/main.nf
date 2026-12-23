process TIGER_CLONETIGER{

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0e/0ef0f5d4869698ace59dd7fec970ceb94c4f8751bb87eccafd29ca0883abbf52/data'
        : 'community.wave.seqera.io/library/curl_gcc_gzip_patch_tar:2526145e1fb00316'}"

    input:
    path(patch)
    val(signal)

    output:
    path("TIGER-TIGER2.1"), emit: tiger, optional: true
    path("Pfam-A.hmm"), emit: pfam, optional: true
    tuple val("${task.process}"), val('tiger'), eval("perl TIGER-TIGER2.1/bin/tiger.pl -version 2>&1 | head -n 1"), emit: versions_tiger, topic: versions

    script:
    """
    # TIGER 2.1 specifically
    if [[ ! -f "${params.beav_dir}/tiger/TIGER-TIGER2.1/README.md" ]]; then
        curl -sSLO https://github.com/sandialabs/TIGER/archive/refs/tags/TIGER2.1.tar.gz
        tar xzf TIGER2.1.tar.gz --exclude 'TIGER-TIGER2.1/db/Pfam-A.hmm' --exclude 'TIGER-TIGER2.1/bin/aragorn1.2*' --exclude 'TIGER-TIGER2.1/bin/aragorn1.1' --exclude 'TIGER-TIGER2.1/bin/hmmsearch' --exclude 'TIGER-TIGER2.1/bin/pfscan'
        gcc -O3 -ffast-math -finline-functions -o TIGER-TIGER2.1/bin/aragorn1.1 TIGER-TIGER2.1/bin/aragorn1.1.6.c
        rm -f TIGER2.1.tar.gz

        # patch for many broken perl commands
        patch -p0 --batch < ${patch}

        shopt -s globstar nullglob
        for file in TIGER-TIGER2.1/bin/*.pl; do
            if [ -f "\$file" ]; then
                sed -i.bak -E 's/&>\\s*([^\\s]+)/> \\1/g' "\$file"
                echo "\$file"
            fi
        done
        chmod +x TIGER-TIGER2.1/bin/*pl
    fi

    # Pfam-A missing
    if [[ ! -f "${params.beav_dir}/tiger/Pfam-A.hmm" ]]; then
        echo "Missing Pfam-A.hmm database. This may take some time to download. Please do not move the file from ${params.beav_dir}/tiger/Pfam-A.hmm after it is published. This is to prevent redownload of itself in case TIGER2.1 needs to redownload."
        curl -L "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam25.0/Pfam-A.hmm.gz" -o "Pfam-A.hmm.gz"
        gunzip "Pfam-A.hmm.gz"
        rm -f "Pfam-A.hmm.gz"
        chmod +rwx Pfam-A.hmm
    fi
    """

    stub:
    """
    mkdir -p TIGER-TIGER2.1
    """
}