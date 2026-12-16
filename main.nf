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
    def names = (value instanceof Collection ? value : value.toString().split(/,/)).collect { it -> it.toString().trim().toLowerCase() }
    if (!names) {
        error '--callers must not be empty'
    }
    def unknown = names.findAll { it -> !(it ==~ /trgt|longtr|atarva|strdust|strkit|medaka/) }
    if (unknown) {
        error(/Unknown caller name; allowed: trgt,longtr,atarva,strdust,strkit,medaka/)
    }
    if (names.size() != names.toSet().size()) {
        error "Duplicate caller name(s) are not allowed: ${names.join(',')}"
    }
    return names
}

def strpadreBundleComplete(directory, names, allowEmpty = false) {
    names.every { name ->
        def artifact = directory.resolve(name)
        artifact.isFile() && (allowEmpty || artifact.size() > 0)
    }
}


def strpadreConsensusComplete(directory, normalizedFiles, callers) {
    if (!strpadreBundleComplete(directory, [
        'consensus.vcf.gz', 'consensus.vcf.gz.tbi', 'consensus.tsv.gz',
        'caller_matrix.tsv.gz', 'discordant_calls.tsv.gz', 'locus_summary.tsv.gz',
        'provenance.json', 'qc_report.md', 'versions.yml',
    ])) return false
    try {
        def provenance = new groovy.json.JsonSlurper().parseText(directory.resolve('provenance.json').text)
        // A prior partial cohort must not hide subsequently recovered caller outputs.
        return provenance.selected_callers == callers &&
            provenance.normalization_inputs.collect { it -> it.path.tokenize('/').last() }.toSet() ==
            normalizedFiles.collect { it -> it.name }.toSet()
    } catch (Exception _ignored) {
        return false
    }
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
    schemas_dir = file(params.schemas_dir, checkIfExists: true)
    publishedCatalogs = file("${outdir}/catalogs")
    catalogSources = locus_manifest.combine(reference_fai)
        .map { manifest, referenceFai -> tuple(manifest, referenceFai, 'trgt,longtr,atarva,strdust,strkit,medaka') }
        .branch {
            existing: strpadreBundleComplete(publishedCatalogs, [
                'trgt.bed', 'longtr.bed', 'strdust.bed', 'strkit.bed', 'medaka.bed',
            ], true) && strpadreBundleComplete(publishedCatalogs, [
                'atarva.bed.gz', 'atarva.bed.gz.tbi',
                'catalog_locus_mapping.tsv', 'omitted_duplicates.tsv', 'catalog_adaptation_report.json',
            ])
            pending: true
        }
    CATALOG_ADAPTER(catalogSources.pending, outdir)
    catalogAssets = CATALOG_ADAPTER.out.catalogs
        .mix(catalogSources.existing.map { publishedCatalogs })
        .map { catalogDir ->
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
            schemas_dir,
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
    publishedValidation = file("${outdir}/validation/validated")
    validationSources = validationInput.branch {
        existing: strpadreBundleComplete(publishedValidation, ['preflight_report.json', 'locus_mapping.tsv', 'versions.yml'])
        pending: true
    }
    VALIDATE_INPUTS(validationSources.pending, alignmentAssets, outdir)
    validationGate = VALIDATE_INPUTS.out.validated
        .mix(validationSources.existing.map { publishedValidation })
    trgtCatalog = catalogAssets.map { it -> it[0] }
    longtrCatalog = catalogAssets.map { it -> it[1] }
    atarvaCatalog = catalogAssets.map { it -> it[2] }
    atarvaCatalogIndex = catalogAssets.map { it -> it[3] }
    strdustCatalog = catalogAssets.map { it -> it[4] }
    strkitCatalog = catalogAssets.map { it -> it[5] }
    medakaCatalog = catalogAssets.map { it -> it[6] }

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

    callRequests = samples.flatMap { sample ->
        callers.findAll { caller ->
            caller == 'trgt' ? sample[1] == 'hifi' : caller == 'medaka' ? sample[1] == 'ont' : sample[1] in ['hifi', 'ont']
        }.collect { caller ->
            def nativeDir = file("${outdir}/raw/${caller}/${sample[0]}.${caller}.native")
            def normalizedDir = file("${outdir}/normalized/${caller}")
            def normalizedName = "${sample[0]}.${caller}.normalized.tsv.gz"
            [sample: sample, caller: caller, nativeDir: nativeDir,
             normalizedFile: normalizedDir.resolve(normalizedName),
             normalizedComplete: strpadreBundleComplete(normalizedDir, [normalizedName, "${sample[0]}.${caller}.normalize.versions.yml"])]
        }
    }
    callSources = callRequests.branch { request ->
        normalized: request.normalizedComplete
        raw: strpadreBundleComplete(request.nativeDir, ['calls.vcf.gz', 'calls.vcf.gz.tbi', 'command.json', 'versions.yml'])
        pending: true
    }
    allNormalizedReused = callRequests.map { it -> it.normalizedComplete }.collect().map { it -> it.every() }
    reusedNative = callSources.raw.combine(validationGate).map { request, _gate -> request }
    reusedNormalized = callSources.normalized.combine(validationGate).map { request, _gate ->
        tuple(request.sample[0], request.sample[1], request.normalizedFile)
    }

    TRGT(callSources.pending.filter { it -> it.caller == 'trgt' }.map { it -> it.sample }
        .combine(validationGate).combine(trgtCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, trgtConfig, gate)
        }, outdir)
    LONGTR(callSources.pending.filter { it -> it.caller == 'longtr' }.map { it -> it.sample }
        .combine(validationGate).combine(longtrCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, longtrConfig, gate)
        }, outdir)
    ATARVA(callSources.pending.filter { it -> it.caller == 'atarva' }.map { it -> it.sample }
        .combine(validationGate).combine(atarvaCatalog).combine(atarvaCatalogIndex).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, catalogIndex, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, catalogIndex, atarvaConfig, gate)
        }, outdir)
    STRDUST(callSources.pending.filter { it -> it.caller == 'strdust' }.map { it -> it.sample }
        .combine(validationGate).combine(strdustCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, strdustConfig, gate)
        }, outdir)
    STRKIT(callSources.pending.filter { it -> it.caller == 'strkit' }.map { it -> it.sample }
        .combine(validationGate).combine(strkitCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, strkitConfig, gate)
        }, outdir)
    MEDAKA(callSources.pending.filter { it -> it.caller == 'medaka' }.map { it -> it.sample }
        .combine(validationGate).combine(medakaCatalog).combine(referenceAssets)
        .map { sampleId, platform, alignment, alignmentIndex, sex, ploidy, gate, catalog, referencePath, referenceFai ->
            tuple(sampleId, platform, alignment, alignmentIndex, sex, ploidy, referencePath, referenceFai, catalog, medakaConfig, gate)
        }, outdir)

    NORMALIZE_TRGT(TRGT.out.calls
        .mix(reusedNative.filter { it -> it.caller == 'trgt' }.map { it -> tuple(it.sample[0], it.sample[1], it.nativeDir) })
        .combine(locus_manifest), outdir)
    NORMALIZE_LONGTR(LONGTR.out.calls
        .mix(reusedNative.filter { it -> it.caller == 'longtr' }.map { it -> tuple(it.sample[0], it.sample[1], it.nativeDir) })
        .combine(locus_manifest), outdir)
    NORMALIZE_ATARVA(ATARVA.out.calls
        .mix(reusedNative.filter { it -> it.caller == 'atarva' }.map { it -> tuple(it.sample[0], it.sample[1], it.nativeDir) })
        .combine(locus_manifest), outdir)
    NORMALIZE_STRDUST(STRDUST.out.calls
        .mix(reusedNative.filter { it -> it.caller == 'strdust' }.map { it -> tuple(it.sample[0], it.sample[1], it.nativeDir) })
        .combine(locus_manifest), outdir)
    NORMALIZE_STRKIT(STRKIT.out.calls
        .mix(reusedNative.filter { it -> it.caller == 'strkit' }.map { it -> tuple(it.sample[0], it.sample[1], it.nativeDir) })
        .combine(locus_manifest), outdir)
    NORMALIZE_MEDAKA(MEDAKA.out.calls
        .mix(reusedNative.filter { it -> it.caller == 'medaka' }.map { it -> tuple(it.sample[0], it.sample[1], it.nativeDir) })
        .combine(locus_manifest), outdir)

    normalized = NORMALIZE_TRGT.out.calls
        .mix(NORMALIZE_LONGTR.out.calls)
        .mix(NORMALIZE_ATARVA.out.calls)
        .mix(NORMALIZE_STRDUST.out.calls)
        .mix(NORMALIZE_STRKIT.out.calls)
        .mix(NORMALIZE_MEDAKA.out.calls)
        .mix(reusedNormalized)
    consensusAssets = locus_manifest.combine(samplesheet)
        .map { manifest, sampleSheet -> tuple(manifest, sampleSheet, consensusConfig, callers.join(',')) }
    publishedConsensus = file("${outdir}/consensus/consensus")
    consensusSources = normalized.map { _sample_id, _platform, normalized_file -> normalized_file }
        .collect().map { it -> [it] }
        .combine(consensusAssets).combine(allNormalizedReused)
        .map { files, manifest, sampleSheet, config, selectedCallers, reused ->
            tuple(files, tuple(manifest, sampleSheet, config, selectedCallers), reused)
        }
        .branch { files, _assets, reused ->
            existing: reused && strpadreConsensusComplete(publishedConsensus, files, callers)
            pending: true
        }
    CONSENSUS(consensusSources.pending.map { it -> it[0] }, consensusSources.pending.map { it -> it[1] }, outdir)

    emit:
    results = CONSENSUS.out.results.mix(consensusSources.existing.map { publishedConsensus })
}

workflow {
    callers = normalizeCallers(params.callers)
    required = ['samplesheet', 'reference', 'reference_fai', 'locus_manifest']
    required.each { key -> if (!params[key]) error "--${key.replace('_','-')} is required" }
    STRpadre(
        channel.fromPath(params.samplesheet, checkIfExists: true),
        channel.fromPath(params.locus_manifest, checkIfExists: true),
        channel.fromPath(params.reference, checkIfExists: true),
        channel.fromPath(params.reference_fai, checkIfExists: true),
        callers,
        params.outdir,
    )
}
