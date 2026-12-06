include { CHECK_BEAVDB_VERSION; PRECHECK_INSTALL } from '../../../modules/local/fileparser/precheckinstall/main.nf'
include { ANTISMASH_ANTISMASHDOWNLOADDATABASES  } from '../../../modules/nf-core/antismash/antismashdownloaddatabases/main.nf'
include { BAKTA_BAKTADBDOWNLOAD                 } from '../../../modules/nf-core/bakta/baktadbdownload/main.nf'
include { PREPARE_GAPMIND                       } from '../../../modules/local/gapmind/getgapminddatabases/main.nf'
include { TIGER_CLONETIGER                      } from '../../../modules/local/tiger/clonetiger/main.nf'
include { DEFENSEFINDER_MODELS                  } from '../../../modules/local/defensefinder/defensemodels/main.nf'
include { MACSYFINDER_MODELS                    } from '../../../modules/local/macsyfinder/macsymodels/main.nf'

workflow preCheckInstall{
    take:
    ch_beav_paths

    main:
    ch_bakta_db_dl = channel.empty()
    ch_antismash_db_dl = channel.empty()
    df_db = channel.empty()
    mf_db = channel.empty()
    gap_db = channel.empty()
    t_db   = channel.empty()

    beavdb_state = CHECK_BEAVDB_VERSION(ch_beav_paths)
    beavcheck = PRECHECK_INSTALL(beavdb_state.state)
    peripherals_signal = beavcheck.signal.collect() // force lots of stuff to wait for beavDB download before running

    // TIGER clone
    if ( ((!file("${params.beav_dir}/tiger/Pfam-A.hmm").exists() && !file("${params.beav_dir}/tiger/TIGER-TIGER2.1/db/Pfam-A.hmm").exists()) || !file("${params.beav_dir}/tiger/TIGER-TIGER2.1/README.md").exists()) && !params.skip_tiger ){
        log.info("TIGER-TIGER2.1 repo not found and TIGER not skipped. Downloading...")
        tiger_dl    = TIGER_CLONETIGER(channel.fromPath("${params.beav_dir}/mainDB/tiger.patch2"), peripherals_signal)
        t_db = tiger_dl.tiger
    }

    // MacSyFinder database
    if ( !file("${params.beav_dir}/models/macsyfinder/macsy-finder-models/TXSScan/metadata.yml").exists() && !params.skip_macsyfinder ){
        log.info("MacSyFinder models not found and MacSyFinder not skipped. Downloading...")
        macsy_dl = MACSYFINDER_MODELS(peripherals_signal)
        mf_db   = macsy_dl.db
    }

    // Defensefinder database
    if ( (!file("${params.beav_dir}/models/defensefinder/models/defense-finder-models/metadata.yml").exists() || !file("${params.beav_dir}/models/defensefinder/models/CasFinder/metadata.yml").exists()) && !params.skip_defensefinder )  {
        log.info("DefenseFinder models not found and DefenseFinder not skipped. Downloading...")
        txss_dl = DEFENSEFINDER_MODELS(peripherals_signal)
        df_db   = txss_dl.db
    }

    // BAKTA DB
    def baktaDir = file("${params.beav_dir}/databases/bakta/db_bakta")
    def internaldbExists = baktaDir.exists()
    if( !internaldbExists && !params.bakta_db && !params.skip_bakta){
        println "Downloading ${params.bakta_db_type} bakta database. To change this, run again with --bakta_db_type [light|full]. If you already have a bakta database on this filesystem, specify its path with --bakta_db [path/to/baktadb]"
        bakta_dl_ch = BAKTA_BAKTADBDOWNLOAD(peripherals_signal)
        ch_bakta_db_dl = bakta_dl_ch.db
    }

    // ANTISMASH DB
    if( !file("${params.beav_dir}/databases/as/antismash_db/as-js/0.16/antismash.js").exists() && !params.skip_antismash && !params.antismash_db){
        log.info("AntiSMASH database not found and antiSMASH not skipped. Downloading...")
        antismash_dl_ch = ANTISMASH_ANTISMASHDOWNLOADDATABASES(peripherals_signal)
        ch_antismash_db_dl = antismash_dl_ch.database
    }

    // GAPMIND DB and singularity image creation
    if ( !file("${params.beav_dir}/databases/gapmind/PaperBLAST_db/README.md").exists() && !params.skip_gapmind ){
        log.info("GapMind database not found and GapMind not skipped. Downloading...")
        gapprep = PREPARE_GAPMIND(peripherals_signal)
        gap_db = gapprep.papb
    }

    emit:
    ch_bakta_db_dl
    ch_antismash_db_dl
    df_db
    mf_db
    gap_db
    t_db
    peripherals_signal

}