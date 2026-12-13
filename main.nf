nextflow.enable.dsl=2

include { VALIDATE_INPUTS } from './modules/local/validate_inputs'
include { CATALOG_ADAPTER } from './modules/local/catalog_adapter'
include { TRGT } from './modules/local/trgt'
include { LONGTR } from './modules/local/longtr'
include { ATARVA } from './modules/local/atarva'
include { STRDUST } from './modules/local/strdust'
include { STRKIT } from './modules/local/strkit'
include { MEDAKA } from './modules/local/medaka'
include { NORMALIZE_TRGT } from './modules/local/normalize_trgt'
include { NORMALIZE_LONGTR } from './modules/local/normalize_longtr'
include { NORMALIZE_ATARVA } from './modules/local/normalize_atarva'
include { NORMALIZE_STRDUST } from './modules/local/normalize_strdust'
include { NORMALIZE_STRKIT } from './modules/local/normalize_strkit'
include { NORMALIZE_MEDAKA } from './modules/local/normalize_medaka'
include { CONSENSUS } from './modules/local/consensus'


def normalizeCallers(value) {
    if (value == null) {
        error "--callers is required (for example: --callers trgt,longtr)"
    }
    def names = (value instanceof Collection ? value : value.toString().split(/,/)).collect { it.toString().trim().toLowerCase() }.findAll { it }
    if (!names) {
        error '--callers must not be empty'
    }
    def unknown = names.findAll { !(it ==~ /trgt|longtr|atarva|strdust|strkit|medaka/) }
    if (unknown) {
        error(/Unknown caller name; allowed: trgt,longtr,atarva,strdust,strkit,medaka/)
    }
    if (names.size() != names.toSet().size()) {
        error "Duplicate caller name(s) are not allowed: ${names.join(',')}"
    }
    return names
}

workflow STRpadre {
    take:
    samplesheet
    locus_manifest
    reference
    reference_fai
    callers
    outdir

    main:
    callers = normalizeCallers(callers)
    // Preserve value-channel semantics when cached references are already bound.
    referenceAssets = reference.merge(reference_fai)
    trgtConfig = file(params.trgt_config, checkIfExists: true)
    longtrConfig = file(params.longtr_config, checkIfExists: true)
    atarvaConfig = file(params.atarva_config, checkIfExists: true)
    strdustConfig = file(params.strdust_config, checkIfExists: true)
    strkitConfig = file(params.strkit_config, checkIfExists: true)
    medakaConfig = file(params.medaka_config, checkIfExists: true)
    consensusConfig = file(params.consensus_config, checkIfExists: true)
    caller_config_validation_schema = file(params.caller_config_validation_schema, checkIfExists: true)
    consensus_config_validation_schema = file(params.consensus_config_validation_schema, checkIfExists: true)
    CATALOG_ADAPTER(locus_manifest.combine(reference_fai)
        .map { manifest, referenceFai -> tuple(manifest, referenceFai, 'trgt,longtr,atarva,strdust,strkit,medaka') }, outdir)
    catalogAssets = CATALOG_ADAPTER.out.catalogs.map { catalogDir ->
        tuple(
            catalogDir.resolve('trgt.bed'),
            catalogDir.resolve('longtr.bed'),
            catalogDir.resolve('atarva.bed.gz'),
            catalogDir.resolve('atarva.bed.gz.tbi'),
            catalogDir.resolve('strdust.bed'),
            catalogDir.resolve('strkit.bed'),
            catalogDir.resolve('medaka.bed')
        )
    }
    validationInput = catalogAssets.combine(samplesheet).combine(referenceAssets).combine(locus_manifest)
        .map { trgtCatalog, longtrCatalog, atarvaCatalog, atarvaCatalogIndex, strdustCatalog, strkitCatalog, medakaCatalog, sampleSheet, referencePath, referenceFai, manifest ->
        tuple(
            sampleSheet, referencePath, referenceFai, manifest,
            caller_config_validation_schema, consensus_config_validation_schema,
            trgtConfig, trgtCatalog, longtrConfig, longtrCatalog,
            atarvaConfig, atarvaCatalog, atarvaCatalogIndex,
            strdustConfig, strdustCatalog, strkitConfig, strkitCatalog, medakaConfig, medakaCatalog, consensusConfig, callers.join(',')
        )
    }
    alignmentAssets = samplesheet
        .splitCsv(header: true, quote: '"')
        .map { row -> [file(row.alignment.toString(), checkIfExists: true), file(row.alignment_index.toString(), checkIfExists: true)] }
        .flatten()
        .collect()
    VALIDATE_INPUTS(validationInput, alignmentAssets, outdir)
    validationGate = VALIDATE_INPUTS.out.validated
    trgtCatalog = catalogAssets.map { it[0] }
    longtrCatalog = catalogAssets.map { it[1] }
    atarvaCatalog = catalogAssets.map { it[2] }
    atarvaCatalogIndex = catalogAssets.map { it[3] }
    strdustCatalog = catalogAssets.map { it[4] }
    strkitCatalog = catalogAssets.map { it[5] }
    medakaCatalog = catalogAssets.map { it[6] }

    samples = samplesheet
        .splitCsv(header: true, quote: '"')
        .map { row ->
            tuple(
                row.sample_id.toString(), row.platform.toString().toLowerCase(),
                file(row.alignment.toString(), checkIfExists: true),
                file(row.alignment_index.toString(), checkIfExists: true),
                row.sex ? row.sex.toString() : '', row.ploidy ? row.ploidy.toString() : ''
            )
        }

    TRGT(samples.filter { it[1] == 'hifi' && callers.contains('trgt') }
        .combine(validationGate).combine(trgtCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, trgtConfig, gate)
        }, outdir)
    LONGTR(samples.filter { it[1] in ['hifi', 'ont'] && callers.contains('longtr') }
        .combine(validationGate).combine(longtrCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, longtrConfig, gate)
        }, outdir)
    ATARVA(samples.filter { it[1] in ['hifi', 'ont'] && callers.contains('atarva') }
        .combine(validationGate).combine(atarvaCatalog).combine(atarvaCatalogIndex).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, catalogIndex, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, catalogIndex, atarvaConfig, gate)
        }, outdir)
    STRDUST(samples.filter { it[1] in ['hifi', 'ont'] && callers.contains('strdust') }
        .combine(validationGate).combine(strdustCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, strdustConfig, gate)
        }, outdir)
    STRKIT(samples.filter { it[1] in ['hifi', 'ont'] && callers.contains('strkit') }
        .combine(validationGate).combine(strkitCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, strkitConfig, gate)
        }, outdir)
    MEDAKA(samples.filter { it[1] == 'ont' && callers.contains('medaka') }
        .combine(validationGate).combine(medakaCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, medakaConfig, gate)
        }, outdir)

    NORMALIZE_TRGT(TRGT.out.calls.combine(locus_manifest), outdir)
    NORMALIZE_LONGTR(LONGTR.out.calls.combine(locus_manifest), outdir)
    NORMALIZE_ATARVA(ATARVA.out.calls.combine(locus_manifest), outdir)
    NORMALIZE_STRDUST(STRDUST.out.calls.combine(locus_manifest), outdir)
    NORMALIZE_STRKIT(STRKIT.out.calls.combine(locus_manifest), outdir)
    NORMALIZE_MEDAKA(MEDAKA.out.calls.combine(locus_manifest), outdir)

    normalized = NORMALIZE_TRGT.out.calls
        .mix(NORMALIZE_LONGTR.out.calls)
        .mix(NORMALIZE_ATARVA.out.calls)
        .mix(NORMALIZE_STRDUST.out.calls)
        .mix(NORMALIZE_STRKIT.out.calls)
        .mix(NORMALIZE_MEDAKA.out.calls)
    consensusAssets = locus_manifest.combine(samplesheet)
        .map { manifest, sampleSheet -> tuple(manifest, sampleSheet, consensusConfig, callers.join(',')) }
    CONSENSUS(normalized.map { sample_id, platform, normalized_file -> normalized_file }.collect(), consensusAssets, outdir)

    emit:
    results = CONSENSUS.out.results
}

workflow {
    callers = normalizeCallers(params.callers)
    required = ['samplesheet', 'reference', 'reference_fai', 'locus_manifest']
    required.each { key -> if (!params[key]) error "--${key.replace('_','-')} is required" }
    STRpadre(
        Channel.fromPath(params.samplesheet, checkIfExists: true),
        Channel.fromPath(params.locus_manifest, checkIfExists: true),
        Channel.fromPath(params.reference, checkIfExists: true),
        Channel.fromPath(params.reference_fai, checkIfExists: true),
        callers,
        params.outdir,
    )
}
