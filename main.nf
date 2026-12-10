#!/usr/bin/env nextflow
/*
 * pmbb-nf-toolkit-exwas-meta-analysis
 *
 * Meta-analysis of SAIGE ExWAS summary statistics (gene-based region tests and rare
 * single-variant tests) from several cohorts or biobanks. For each analysis in --analyses
 * (a name -> list of cohorts) and each phenotype it combines the cohorts with a sample-size
 * weighted Stouffer test on every p-value column, plus inverse-variance weighted effects and a
 * chi-square heterogeneity test where effect sizes are given.
 *
 * Inputs: --sumstats_dir (<dir>/<cohort>/Sumstats/<cohort>.<pheno><suffix>, the
 * pmbb-nf-toolkit-saige-family exwas layout) or --input (a CSV sample sheet). See README.md.
 */

nextflow.enable.dsl = 2

include { validateParameters } from 'plugin/nf-schema'

include { MERGE_GROUP_FILES }  from './modules/merge_group_files/main.nf'
include { MUNGE_SUMSTATS }     from './modules/munge_sumstats/main.nf'
include { REGIONS_META_TESTS } from './modules/regions_meta_tests/main.nf'
include { SINGLES_META_TESTS } from './modules/singles_meta_tests/main.nf'
include { WRITE_DROPPED_FILE } from './modules/write_dropped_file/main.nf'
include { SUMMARY_TABLE }      from './modules/summary_table/main.nf'
include { DUMP_PARAMS }        from './modules/dump_params/main.nf'

// ---------------------------------------------------------------------------------------------
// Helpers (run before any task is submitted)
// ---------------------------------------------------------------------------------------------

def isSet(v) {
    !(v == null || v == '' || ((v instanceof Collection || v instanceof Map) && v.isEmpty()))
}

// A list param may arrive as a comma-separated String from the command line
List asList(v) {
    if (!isSet(v)) return []
    return v instanceof Collection ? v.collect { it.toString() } : v.toString().split(',').collect { it.trim() }.findAll { it }
}

boolean doRegions() { [params.burden_cols, params.skat_p_col, params.skato_p_col].any { isSet(it) } }
boolean doSingles() { isSet(params.singles_effect_cols) }

List phenotypes() { asList(params.bin_pheno_list) + asList(params.quant_pheno_list) }

// analysis name -> cohort list, in params order. An analysis set to null is skipped: Nextflow
// merges an --analyses map from a params file into one set in a config, so null is the way to
// drop an analysis that a profile defines.
Map analyses() {
    def out = new LinkedHashMap<String, List<String>>()
    params.analyses.each { a, cohorts -> if (cohorts != null) out[a.toString()] = asList(cohorts) }
    return out
}

def checkParams() {
    def errors = []
    if (!(params.analyses instanceof Map) || !isSet(params.analyses)) {
        errors << '--analyses must map each analysis name to its list of cohorts (use a params file)'
    } else {
        params.analyses.findAll { a, cohorts -> cohorts != null && !asList(cohorts) }.each { a, c -> errors << "--analyses: '${a}' has no cohorts" }
        if (!analyses()) errors << '--analyses: every analysis is null'
    }
    if (!phenotypes()) errors << 'give at least one phenotype in --bin_pheno_list or --quant_pheno_list'
    if (isSet(params.sumstats_dir) == isSet(params.input)) errors << 'give exactly one of --sumstats_dir and --input'
    if (!doRegions() && !doSingles()) errors << 'nothing to meta-analyze: set burden_cols, skat_p_col or skato_p_col (regions) and/or singles_effect_cols (singles)'
    if (doRegions() && !isSet(params.gene_location_file)) errors << 'region tests need --gene_location_file'
    if (isSet(params.group_file_prefixes) != isSet(params.group_file_chromosomes)) {
        errors << '--group_file_prefixes and --group_file_chromosomes go together'
    }
    if (errors) error "Invalid parameters:\n  - " + errors.join('\n  - ')
}

// [cohort, pheno, type] -> Path, from the sample sheet or the sumstats_dir layout
Map sumstatsPaths(List cohorts, List phenos, List types) {
    def paths = [:]
    if (isSet(params.input)) {
        def sheet = file(params.input, checkIfExists: true)
        def rows = sheet.splitCsv(header: true)
        def need = ['cohort', 'phenotype', 'type', 'sumstats']
        rows.eachWithIndex { row, i ->
            def missing = need.findAll { !isSet(row[it]) }
            if (missing) error "--input ${params.input}: row ${i + 2} is missing ${missing.join(', ')}"
            if (!(row.type in ['regions', 'singles'])) error "--input ${params.input}: row ${i + 2}: type must be regions or singles, got '${row.type}'"
            def key = [row.cohort, row.phenotype, row.type]
            if (paths.containsKey(key)) error "--input ${params.input}: more than one row for ${key.join(', ')}"
            def p = row.sumstats.toString()
            // relative paths resolve against the sample sheet's folder
            paths[key] = (p.contains('://') || p.startsWith('/')) ? file(p) : sheet.parent.resolve(p)
        }
    } else {
        def suffix = [regions: params.regions_sumstats_suffix, singles: params.singles_sumstats_suffix]
        cohorts.each { c -> phenos.each { p -> types.each { t ->
            paths[[c, p, t]] = file("${params.sumstats_dir}/${c}/Sumstats/${c}.${p}${suffix[t]}")
        } } }
    }
    return paths
}

// Missing files are dropped (and listed in sumstats_dropped.txt). Region files of 100 bytes or
// less hold no tests (a gzipped header only), as in the workbench.
boolean usable(f, String type) {
    if (f == null || !f.exists()) return false
    if (type == 'regions' && f.scheme == 'file') return f.size() > 100
    return true
}

Map colnames(String type) {
    if (type == 'regions') {
        def m = new LinkedHashMap(params.regions_info_cols ?: [:])
        if (isSet(params.burden_cols)) m.putAll(params.burden_cols)
        m.p_skat = params.skat_p_col
        m.p_skato = params.skato_p_col
        return m.findAll { k, v -> isSet(v) }
    }
    def m = new LinkedHashMap(params.singles_info_cols ?: [:])
    m.putAll(params.singles_effect_cols)
    return m.findAll { k, v -> isSet(v) }
}

def paramsJson() {
    def p = new TreeMap(params.findAll { k, v -> !(k instanceof String && k.contains('-')) && !(k in ['help', 'helpFull', 'showHidden']) })
    groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(p))
}

// ---------------------------------------------------------------------------------------------
// Workflow
// ---------------------------------------------------------------------------------------------

workflow {
    validateParameters()
    checkParams()

    def analysis_map = analyses()
    def cohorts = analysis_map.values().flatten().unique()
    def phenos = phenotypes()
    def types = (doRegions() ? ['regions'] : []) + (doSingles() ? ['singles'] : [])

    def paths = sumstatsPaths(cohorts, phenos, types)
    def present = []
    def dropped = []
    cohorts.each { c -> phenos.each { p -> types.each { t ->
        def f = paths[[c, p, t]]
        if (usable(f, t)) present << [t, c, p, f, colnames(t)]
        else dropped << "${c}, ${p}, ${t}"
    } } }
    if (!present) error 'None of the expected sumstats files exist; see the sumstats_dir / input parameters'
    dropped.each { log.warn "Missing or empty sumstats, left out: ${it}" }
    WRITE_DROPPED_FILE(dropped.sort())

    // Joint group files (optional): one per chromosome over every prefix that has it
    def group_files = Channel.value([])
    if (isSet(params.group_file_prefixes)) {
        def per_chr = asList(params.group_file_chromosomes).collectMany { chr ->
            def files = asList(params.group_file_prefixes).collect { file("${it}${chr}.txt") }.findAll { it.exists() }
            files ? [[chr, files]] : []
        }
        if (!per_chr) error 'No group file found for any --group_file_prefixes x --group_file_chromosomes'
        MERGE_GROUP_FILES(Channel.fromList(per_chr))
        group_files = MERGE_GROUP_FILES.out.joint_group_file.toSortedList { a, b -> a.name <=> b.name }
    }

    MUNGE_SUMSTATS(Channel.fromList(present))

    // (type, cohort, pheno, file) -> one (type, analysis, pheno, cohorts, files) per analysis,
    // cohorts in the order --analyses lists them
    def by_analysis = MUNGE_SUMSTATS.out.munged
        .flatMap { t, c, p, f ->
            analysis_map.findAll { a, cl -> c in cl }.collect { a, cl -> [t, a, p, cl.indexOf(c), c, f] }
        }
        .groupTuple(by: [0, 1, 2])
        .map { t, a, p, idx, cl, fl ->
            def order = (0..<idx.size()).toList().sort { idx[it] }
            [t, a, p, order.collect { cl[it] }, order.collect { fl[it] }]
        }
        .branch {
            regions: it[0] == 'regions'
            singles: it[0] == 'singles'
        }

    def filtered_regions = Channel.empty()
    def filtered_singles = Channel.empty()
    def sample_sizes = Channel.empty()
    def test_counts = Channel.empty()

    if (doRegions()) {
        REGIONS_META_TESTS(by_analysis.regions.map { it[1..4] }, file(params.gene_location_file, checkIfExists: true))
        filtered_regions = REGIONS_META_TESTS.out.filtered.map { it[2] }
        sample_sizes = sample_sizes.mix(REGIONS_META_TESTS.out.sample_sizes.map { it[2] })
        test_counts = test_counts.mix(REGIONS_META_TESTS.out.test_counts)
    }
    if (doSingles()) {
        SINGLES_META_TESTS(by_analysis.singles.map { it[1..4] }, group_files)
        filtered_singles = SINGLES_META_TESTS.out.filtered.map { it[2] }
        sample_sizes = sample_sizes.mix(SINGLES_META_TESTS.out.sample_sizes.map { it[2] })
        test_counts = test_counts.mix(SINGLES_META_TESTS.out.test_counts)
    }

    def byName = { a, b -> a.name <=> b.name }
    def tables = filtered_regions.toSortedList(byName).filter { it }.map { ['suggestive', 'regions', 'exwas_regions_meta_all_suggestive.csv', it] }
        .mix(filtered_singles.toSortedList(byName).filter { it }.map { ['suggestive', 'singles', 'exwas_singles_meta_all_suggestive.csv', it] })
        .mix(sample_sizes.toSortedList(byName).filter { it }.map { ['sizes', '', 'exwas_meta_analysis_sizes.csv', it] })
        .mix(test_counts.toSortedList(byName).filter { it }.map { ['test_counts', '', 'exwas_meta_test_counts.csv', it] })
    SUMMARY_TABLE(tables)

    DUMP_PARAMS(paramsJson())
}

// manifest.json per the I/O standard v0 (pmbb-geno-pheno-toolkit standards/v0/manifest.schema.json)
def writeRunManifest() {
    def outdir = file(params.outdir)
    def formatOf = { String rel ->
        def name = rel.tokenize('/').last().toLowerCase()
        def ext = name.endsWith('.gz') ? name.tokenize('.')[-2] : name.tokenize('.').last()
        ['tsv', 'csv', 'png', 'html', 'txt', 'json'].contains(ext) ? ext : 'other'
    }
    def skip = ['manifest.json', 'pipeline_report.html', 'pipeline_timeline.html'] as Set
    def outputs = []
    outdir.eachFileRecurse(groovy.io.FileType.FILES) { f ->
        def rel = outdir.relativize(f).toString()
        if (!skip.contains(rel)) outputs << [path: rel, format: formatOf(rel)]
    }
    outputs.sort { it.path }
    def manifest = [
        pipeline   : workflow.manifest.name,
        version    : workflow.manifest.version,
        io_standard: 'v0',
        started    : workflow.start.toString(),
        params     : new TreeMap(params.findAll { k, v -> !(k instanceof String && k.contains('-')) && !(k in ['help', 'helpFull', 'showHidden']) }),
        outputs    : outputs,
    ]
    outdir.resolve('manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest)) + '\n'
}

workflow.onComplete {
    if (workflow.success && !workflow.stubRun) writeRunManifest()
}
