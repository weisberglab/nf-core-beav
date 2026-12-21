/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/


include { preCheckInstall              } from '../subworkflows/local/precheckinstall.nf'

include { softwareVersionsToYAML        } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText        } from '../subworkflows/local/utils_nfcore_beav_pipeline'
include { fileParser                    } from '../subworkflows/local/fileparser.nf'

include { annotateBacterialAssembly     } from '../subworkflows/local/annotatebacterialassembly.nf'

include { collectVersions               } from 'plugin/nf-core-utils'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow BEAV {

    take:
    ch_input // channel: input file or files from --input

    main:
    ch_versions = channel.empty()

    // Check the models, databases, and other dependencies
    def beavDir = file(params.beav_dir).toAbsolutePath().normalize()
    def beavParent = beavDir.parent ?: beavDir
    precheck            = preCheckInstall(channel.value(tuple(beavDir.toString(), beavParent.toString())))
    ch_bakta_db_dl      = precheck.ch_bakta_db_dl
    ch_antismash_db_dl  = precheck.ch_antismash_db_dl
    df_db               = precheck.df_db
    mf_db               = precheck.mf_db
    gap_db              = precheck.gap_db
    t_db                = precheck.t_db
    forcewait_signal    = precheck.peripherals_signal

    //
    // Parse input to separate into genbank and fasta files
    //
    ch_parsed       = fileParser(ch_input, forcewait_signal)
    ch_bakta_input  = ch_parsed.ch_meta_needsbakta
    ch_meta_gbff    = ch_parsed.ch_meta_genbank
    ch_meta_fasta   = ch_parsed.ch_meta_fasta
    ch_meta_gff     = ch_parsed.ch_meta_gff
    ch_meta_faa     = ch_parsed.ch_meta_faa
    ch_meta_ffn     = ch_parsed.ch_meta_ffn
    ch_tiger_tuple  = channel.empty()
    ch_tiger_tuple  = ch_tiger_tuple.mix(ch_meta_fasta, ch_meta_gff, ch_meta_faa).groupTuple().map{ meta, files -> tuple(meta, files[0], files[1], files[2]) }
    ch_filecount    = ch_parsed.ch_filecount

    annotateBacterialAssembly(
        ch_bakta_input,
        ch_bakta_db_dl,
        ch_meta_gbff,
        ch_meta_gff,
        ch_meta_fasta,
        ch_meta_faa,
        ch_meta_ffn,
        ch_antismash_db_dl,
        df_db,
        mf_db,
        gap_db,
        ch_tiger_tuple,
        t_db,
        ch_filecount
    )

    //
    // Collate and save software versions
    //
    ch_collated_versions = channel.topic('versions')
        .toList() // not .collect(), which flattens the tuples
        .map { versions -> collectVersions(versions) }
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_beav_software_versions.yml',
            sort: true,
            newLine: true
        )

    emit:
    versions       = ch_collated_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
