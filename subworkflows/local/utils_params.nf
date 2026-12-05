/*
Parameter checks that a JSON schema cannot express: retired names, required
inputs, enumerations and cross-field rules.

The point of failing loudly here is that several parameters in the previous
version were silently ignored -- a run would look successful while doing
something other than what the command line asked for.
*/

/*
Coerce a parameter to a boolean.

Nextflow passes `--flag false` from the command line as the *string* "false",
and a non-empty string is truthy in Groovy. Gating on params.flag directly
would therefore treat `--run_streamlit false` as enabled, which is exactly the
kind of silent surprise this refactor is removing. Every boolean gate goes
through this helper.
*/
def asFlag(value) {
    if (value == null)            return false
    if (value instanceof Boolean) return value
    def text = value.toString().trim().toLowerCase()
    if (text in ["true", "yes", "on", "1"])        return true
    if (text in ["false", "no", "off", "0", ""])   return false
    error "Expected a true/false value but got ''"
}

// Retired parameter -> message explaining what to use instead.
def RETIRED_PARAMS() {
    return [
        results             : "renamed to --outdir",
        reads_prefix        : "renamed to --reads_dir (and it is no longer overwritten by the pipeline)",
        bowtie_optional_args: "renamed to --bowtie2_args",
        iedb_database       : "renamed to --iedb_tsv",
        version             : "removed: the pipeline version comes from the manifest, see `nextflow run . -version`",
        neutralization_db   : "removed with the neutralization scoring stage",
        max_workers         : "no longer used: IEDB matching now runs once per library instead of in a worker pool per sample",
        chunk_size          : "no longer used: the IEDB export is streamed in fixed chunks"
    ]
}

def checkRetiredParams(params) {
    def problems = []
    RETIRED_PARAMS().each { name, advice ->
        if (params.containsKey(name) && params[name] != null) {
            problems << "  --${name}: ${advice}"
        }
    }
    // Parameters of the removed neutralization stage, which had no single
    // replacement: report them together.
    def neutralization = params.keySet().findAll { key ->
        key.startsWith('neutralization_') || key.endsWith('_weight') || key == 'sasa_buried_threshold' || key == 'spatial_cluster_angstrom'
    }
    neutralization.each { name ->
        if (params[name] != null) {
            problems << "  --${name}: removed with the neutralization scoring stage"
        }
    }
    return problems
}

def checkRequiredParams(params) {
    def problems = []
    if (!params.sample_table)  problems << "  --sample_table is required"
    if (!params.peptide_table) problems << "  --peptide_table is required"
    if (asFlag(params.run_iedb_annotation) && !params.iedb_tsv) {
        problems << "  --iedb_tsv is required when --run_iedb_annotation is enabled (or pass --run_iedb_annotation false)"
    }
    if (asFlag(params.run_streamlit) && !params.pdb_dir) {
        problems << "  --pdb_dir is required when --run_streamlit is enabled (or pass --run_streamlit false)"
    }
    return problems
}

/*
Numbers given on the command line arrive as strings, in the same way booleans
do, so the schema accepts the string form and the ranges are checked here
instead. A value that is not a number at all is caught here rather than
surfacing later as a confusing failure inside a script.
*/
def asNumber(name, value) {
    if (value == null) return null
    if (value instanceof Number) return value as BigDecimal
    try {
        return (value.toString().trim() as BigDecimal)
    }
    catch (NumberFormatException ignored) {
        error "--${name} must be a number, got '${value}'"
    }
}

def checkNumericParams(params) {
    def problems = []
    def positive = [
        zscore_threshold           : params.zscore_threshold,
        virus_score_epitope_len    : params.virus_score_epitope_len,
        zscore_min_peptides_per_bin: params.zscore_min_peptides_per_bin,
        streamlit_port             : params.streamlit_port,
        max_cpus                   : params.max_cpus
    ]
    positive.each { name, value ->
        def number = asNumber(name, value)
        if (number == null || number <= 0) {
            problems << "  --${name} must be greater than 0, got '${value}'"
        }
    }

    def fractions = [
        fdr_alpha                 : params.fdr_alpha,
        edgeR_threshold           : params.edgeR_threshold,
        beer_probability_threshold: params.beer_probability_threshold,
        zscore_lower_quantile     : params.zscore_lower_quantile,
        zscore_upper_quantile     : params.zscore_upper_quantile
    ]
    fractions.each { name, value ->
        def number = asNumber(name, value)
        if (number == null || number <= 0 || number > 1) {
            problems << "  --${name} must be greater than 0 and at most 1, got '${value}'"
        }
    }

    if (asNumber('zscore_lower_quantile', params.zscore_lower_quantile) >= asNumber('zscore_upper_quantile', params.zscore_upper_quantile)) {
        problems << "  --zscore_lower_quantile (${params.zscore_lower_quantile}) must be below --zscore_upper_quantile (${params.zscore_upper_quantile})"
    }
    if (asNumber('streamlit_port', params.streamlit_port) > 65535) {
        problems << "  --streamlit_port must be below 65536, got '${params.streamlit_port}'"
    }
    return problems
}

def checkParamValues(params) {
    def problems = []
    if (!(params.fastq_stream_func in ['zcat', 'cat'])) {
        problems << "  --fastq_stream_func must be 'zcat' (gzipped FASTQ) or 'cat' (plain FASTQ), got '${params.fastq_stream_func}'"
    }
    if (asFlag(params.require_replicate_concordance) && !params.sample_grouping_col) {
        problems << "  --require_replicate_concordance needs --sample_grouping_col, the sample-table column that says which samples are replicates of each other"
    }
    if (!(params.hit_rule in ['fdr', 'zscore', 'fdr_and_zscore'])) {
        problems << "  --hit_rule must be 'fdr', 'zscore' or 'fdr_and_zscore', got '${params.hit_rule}'"
    }
    if (!(params.fhir_observations in ['hits', 'all'])) {
        problems << "  --fhir_observations must be 'hits' or 'all', got '${params.fhir_observations}'"
    }
    if (!(params.publish_dir_mode in ['copy', 'copyNoFollow', 'link', 'rellink', 'symlink', 'move'])) {
        problems << "  --publish_dir_mode '${params.publish_dir_mode}' is not a valid Nextflow publish mode"
    }
    if ((params.epitope_length_min as Integer) > (params.epitope_length_max as Integer)) {
        problems << "  --epitope_length_min (${params.epitope_length_min}) cannot exceed --epitope_length_max (${params.epitope_length_max})"
    }
    if ((params.epitope_length_min as Integer) < 6) {
        log.warn "--epitope_length_min is ${params.epitope_length_min}: short k-mers match IEDB almost everywhere by chance, which makes the 'novel peptide' output meaningless. 8 or more is recommended."
    }
    if (asFlag(params.run_BEER) && !asFlag(params.run_edgeR)) {
        problems << "  --run_BEER requires --run_edgeR, because BEER consumes the PhIPData object edgeR produces"
    }
    if (asFlag(params.run_visualization) && !asFlag(params.run_virus_score_analysis)) {
        problems << "  --run_visualization requires --run_virus_score_analysis, because the plots are built from virus scores"
    }
    if (asFlag(params.run_virus_score_analysis) && !asFlag(params.run_zscore_fdr_analysis)) {
        problems << "  --run_virus_score_analysis requires --run_zscore_fdr_analysis, because virus scores are computed from called hits"
    }
    if (asFlag(params.summarize_by_organism) && !params.public_epitopes_csv) {
        problems << "  --summarize_by_organism currently requires --public_epitopes_csv (a CSV of public epitopes)"
    }
    if (asFlag(params.summarize_by_organism) && !asFlag(params.output_tall_csv)) {
        log.warn "--summarize_by_organism is enabled but --output_tall_csv is false: the aggregation stage consumes the tall table as well as the wide one."
    }
    return problems
}

def checkWideCsvConsumers(params) {
    // Every downstream stage reads the exported wide tables. Previously they
    // were wired to a positional output, so turning the wide export off
    // disabled all of them without a word.
    def consumers = [
        run_zscore_fdr_analysis : params.run_zscore_fdr_analysis,
        run_virus_score_analysis: params.run_virus_score_analysis,
        run_iedb_annotation     : params.run_iedb_annotation,
        run_visualization       : params.run_visualization,
        run_streamlit           : params.run_streamlit,
        output_fhir_report      : params.output_fhir_report
    ].findAll { name, enabled -> asFlag(enabled) }.keySet()

    if (!asFlag(params.output_wide_csv) && consumers) {
        return ["  --output_wide_csv false leaves nothing for these stages to read: " + consumers.join(", ") + ". Enable the wide export, or disable those stages."]
    }
    return []
}

def validateTypedParams(params) {
    def problems = checkRetiredParams(params) + checkRequiredParams(params) + checkParamValues(params) + checkNumericParams(params) + checkWideCsvConsumers(params)
    if (problems) {
        error "Invalid pipeline configuration:\n\n" + problems.join('\n') + "\n"
    }
}

// Resolve the peptide metadata used for virus scoring: it defaults to the
// peptide table, which is what the previous version hardcoded.
def oligoMetadata(params) {
    return params.oligo_metadata ?: params.peptide_table
}

// Where relative fastq_filepath entries in the sample table resolve against.
def readsDir(params) {
    return params.reads_dir ?: "${workflow.launchDir}"
}
