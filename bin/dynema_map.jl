#!/usr/bin/env julia
# ---------------------------------------------------------------------------- #
#                                 dynema_map.jl                                #
# ---------------------------------------------------------------------------- #
#
# Command-line wrapper around `Dynema.map_locus` for users who don't want to
# write any Julia code. Maps a batch of one or more genes (the rows of the
# --bed file): per gene, extracts its expression from an --expr-prefix
# Matrix Market triplet (via Dynema.extract_gene_expression, instant with a
# .dgx index), extracts donor-level genotype dosages for its cis-window on
# the fly from a tabix-indexed --vcf (via Dynema.extract_geno_dataframe),
# builds the eQTL model formula(s) from a handful of flags, runs Dynema for
# each requested --effect, and writes one summary statistics table per gene
# x effect plus a batch-level lead-variant summary. The full console
# transcript, plus the exact command run, is also saved to --log (default:
# the --out prefix with .log appended) -- see cli_output.jl.
#
# Only these two indexed, random-access input formats are supported -- both
# are what upstream pipelines produce anyway, and per-gene runs pay seconds
# of I/O regardless of study size.
#
# The VCF and Matrix Market extraction this script uses are core Dynema
# library functions, not CLI-only code -- `Dynema.extract_geno_dataframe`
# and `Dynema.extract_gene_expression`/`Dynema.resolve_mtx_triplet` can be
# called directly from any Julia session/script (`using Dynema`), without
# this CLI wrapper at all.
#
# Usage:
#   julia --project=<this-dir> dynema_map.jl --expr-prefix expr \
#       --vcf genotypes.vcf.gz --bed genes.bed [options]
#
# or, via the bundled launcher (auto-activates this environment):
#   ./dynema-map [options]
#
# Run with --help for the full list of options and see README.md /
# docs/src/tutorials for a description of the expected input file layout.
#
# ---------------------------------------------------------------------------- #
#                        Self-bootstrap on first run                          #
# ---------------------------------------------------------------------------- #

import Pkg

const CLI_DIR = @__DIR__
Pkg.activate(CLI_DIR)

# Always re-develop/instantiate (not just on first run): this environment is
# shared with the dynema-prepare-* scripts, so a dependency added for one
# script must not be left unresolved when only another has been run before. Both
# calls are fast no-ops once the manifest already satisfies Project.toml --
# but not on a genuine first run: Pkg.develop's own dependency resolution
# (and, on a brand-new Julia/juliaup install, updating the General registry
# before it can resolve anything) can silently take several minutes. That
# work is normally silenced below (`io = devnull`) so a repeat, already-set-up
# run doesn't print noisy "Resolving package versions..." on every
# invocation -- but on first run we deliberately let it print to stdout
# instead, so the user sees real progress rather than nothing.
first_run = !isfile(joinpath(CLI_DIR, "Manifest.toml"))
if first_run
    println("First run detected: setting up the shared bin/ environment " *
            "(installing dependencies and, if needed, updating Julia's package " *
            "registry -- this can take several minutes; please wait)...")
    flush(stdout)
end
Pkg.develop(Pkg.PackageSpec(path = joinpath(CLI_DIR, "..")); io = first_run ? stdout : devnull)
Pkg.instantiate()

# --workers N must take effect *before* `using Dynema` below, so that the
# package is automatically loaded on the new worker processes too. It is
# therefore scanned from the raw ARGS here; ArgParse still declares it for
# --help/validation. Equivalent to launching with `julia -p N`.
using Distributed
using LinearAlgebra: BLAS

# --threads N: Julia's thread count is fixed at startup, so the bash launcher
# (bin/dynema-map) translates --threads into `julia -t N` before this script
# runs. Here we only (a) warn when the flag was given but the process is
# single-threaded (direct .jl invocation without -t), and (b) divide BLAS
# threads across Julia threads so the GEMM/IRLS steps don't oversubscribe.
let i = findfirst(==("--threads"), ARGS)
    if i !== nothing && i < length(ARGS)
        nt = tryparse(Int, ARGS[i + 1])
        if nt !== nothing && nt > 1 && Threads.nthreads() == 1
            @warn "--threads $nt requested but Julia is running single-threaded. " *
                  "Use the ./bin/dynema-map launcher (it starts Julia with -t automatically), " *
                  "or invoke julia with `-t $nt` / export JULIA_NUM_THREADS=$nt."
        end
    end
end
Threads.nthreads() > 1 && BLAS.set_num_threads(max(1, Sys.CPU_THREADS ÷ Threads.nthreads()))

let i = findfirst(==("--workers"), ARGS)
    if i !== nothing && i < length(ARGS)
        nw = tryparse(Int, ARGS[i + 1])
        if nw !== nothing && nw > 0 && nworkers() < nw
            println("Starting $nw worker process(es)...")
            flush(stdout)
            addprocs(nw - (nworkers() > 1 ? nworkers() : 0); exeflags = "--project=$CLI_DIR")
            # Divide the machine's BLAS threads across the workers: left at
            # its default, every worker's BLAS assumes it owns all cores, and
            # nw competing thread pools oversubscribe the CPU during the
            # GEMM/IRLS steps.
            blas_threads = max(1, Sys.CPU_THREADS ÷ nworkers())
            @everywhere workers() begin
                using LinearAlgebra: BLAS
                BLAS.set_num_threads($blas_threads)
            end
        end
    end
end

# --boot needs the optional WildBootTests package (Dynema's own direct score
# test covers everything else). On first --boot use, install it into this
# shared bin/ environment, then load it so Dynema's bootstrap extension
# activates. Scanned from the raw ARGS (like --workers) since ArgParse runs
# later; placed after the --workers block so a `using` here also reaches any
# freshly started worker processes.
if "--boot" in ARGS
    if !haskey(Pkg.project().dependencies, "WildBootTests")
        println("--boot uses the optional WildBootTests package; installing it into the " *
                "bin/ environment (one-time, may take a minute)...")
        flush(stdout)
        Pkg.add("WildBootTests"; io = stdout)
    end
    @eval using WildBootTests
end

using ArgParse
using CSV
using DataFrames
using StatsModels
using Dynema # also brings in extract_geno_dataframe, extract_gene_expression, resolve_mtx_triplet

include(joinpath(CLI_DIR, "cli_output.jl")) # section, bullet, elapsed_str, with_tee_log, shell_quote

# ---------------------------------------------------------------------------- #
#                              Argument parsing                                #
# ---------------------------------------------------------------------------- #

function parse_commandline()

    s = ArgParseSettings(
        prog = "dynema_map.jl",
        description = "Map single-cell eQTL effects for one or more genes (a batch, defined by --bed) with Dynema. No Julia code required.",
    )

    @add_arg_table! s begin
        "--expr-prefix"
            help = "Filename prefix of a Matrix Market gene expression export (genes as rows, cells as columns): resolves to <prefix>.mtx, <prefix>.features, <prefix>.barcodes, each tried gzipped first then plain (e.g. 'expr_0.05' -> expr_0.05.mtx.gz/.features.gz/.barcodes.gz). If a <prefix>.dgx index built by dynema-prepare-expr exists, the gene loads from it in milliseconds; otherwise the matrix is streamed once for the tested gene, never loaded in full."
            arg_type = String
            required = true
        "--vcf"
            help = "Bgzipped, tabix-indexed VCF (.vcf.gz or .vcf.bgz) to extract each gene's cis-window genotypes from on the fly (run dynema-prepare-vcf once if yours isn't compressed/indexed yet). Tuned with --window/--field/--samples/--maf/--max-missing below."
            arg_type = String
            required = true
        "--bed"
            help = "Bed-like file that specifies WHAT to map and WHERE: a plain-text (optionally gzipped) table with columns chr, start, end, gene, strand (standard 6-column BED with a score column also works; header/# lines are skipped). Each data row is one gene to map, so a multi-row file defines a batch mapped sequentially in this run -- split a genome-wide bed into chunks (dynema-prepare-bed) and submit one dynema-map job per chunk to parallelize on a cluster. The gene column -- a name/symbol or a gene id -- names each gene: with a single-column features file (e.g. a Seurat export) it must match that column; with a 10x features file (gene_id, gene_name, ...) it is searched against gene_name first, then gene_id (Ensembl id version suffixes ignored). The TSS is derived FastQTL-style: start on the + strand, end on the - strand. Chromosome naming must match the VCF's."
            arg_type = String
            required = true
        "--window"
            help = "Cis-window half-width in bp around the TSS."
            arg_type = Int
            default = 500_000
        "--field"
            help = "Which VCF FORMAT field to convert to dosage: 'auto' (prefer GP, fall back to DS per-variant), 'GP', or 'DS'."
            arg_type = String
            default = "auto"
            range_tester = x -> x in ("auto", "GP", "DS")
        "--samples"
            help = "Optional TSV/CSV with columns 'vcf_id','donor_id' mapping VCF sample names to single-cell donor ids."
            default = nothing
        "--maf"
            help = "Minimum minor allele frequency (among the matched donors) to retain a variant."
            arg_type = Float64
            default = 0.0
        "--max-missing"
            help = "Maximum fraction of donors allowed to have a missing dosage/GP value before a variant is dropped; retained missing values are mean-imputed."
            arg_type = Float64
            default = 0.1
        "--meta"
            help = "TSV/CSV file with single-cell metadata: cell id, donor id, cell-state contexts, and any covariates -- one row per cell."
            arg_type = String
            required = true
        "--cell-id-col"
            help = "Column name for the cell identifier in --meta."
            arg_type = String
            default = "cell_id"
        "--donor-col"
            help = "Column name for the donor identifier in --meta."
            arg_type = String
            default = "donor_id"
        "--variants"
            help = "Comma-separated list of variant names to test, from the --vcf extraction. Default: test every variant found."
            default = nothing
        "--covariates"
            help = "Comma-separated list of column names in --meta to include as additive covariates (e.g. age,sex,nUMI,percent_mito,gPC1,gPC2)."
            arg_type = String
            default = ""
        "--scale-covariates"
            help = "Standardize every numeric --covariates and --interaction-with (context) column to mean 0 and variance 1 before model fitting, computed over the cells in --meta. Genotype dosages and gene expression are never scaled. Non-numeric columns (categorical covariates such as sex, which the formula dummy-codes), boolean columns and constant columns are left as given and reported in the log. Centering the contexts makes the genotype main effect G the effect at the average cell state (rather than at context = 0), and scaling puts every G x context coefficient on a per-standard-deviation scale, so effect sizes are comparable across contexts and the GLM is better conditioned when contexts differ widely in scale. Default: true (pass '--scale-covariates false' to use the columns exactly as given in --meta)."
            arg_type = Bool
            default = true
        "--effect"
            help = "Effect(s) to test, comma-separated: any of 'main' (context-independent), 'interaction' (single- or multi-context), and 'total' (main + interaction jointly), e.g. 'main,interaction,total'. Always required -- no default or shortcut -- so what is being tested is always explicit. Multiple effects share each gene's data extraction and write separate output files, <out>_<effect>_<gene>.tsv. In a multi-effect run, 'main' uses the classic model without G x context terms; a standalone --effect main can still adjust for (untested) interactions via --interaction-with."
            arg_type = String
            required = true
            range_tester = x -> !isempty(x) && all(t -> strip(t) in ("main", "interaction", "total"), split(x, ","))
        "--interaction-with"
            help = "Comma-separated cell-state/context column names in --meta (e.g. C1,C2,C3) to include as G-by-context interaction terms; their main effects are added to the model automatically. Required (and must be non-empty) when --effect includes interaction/total -- never defaulted or guessed. Optional with a standalone --effect main: if given, the interaction terms are added to the formula (adjusted for) but not tested. Contexts you only want to adjust for (no interaction) belong in --covariates."
            default = nothing
        "--boot"
            help = "Also compute bootstrap p-values via adaptive score bootstrapping (recommended for small or imbalanced cohorts). Adds two columns: p_boot, the empirical bootstrap p-value (floored at ~2/B), and p_boot_approx, a FastQTL-style beta approximation fitted to the bootstrap distribution that extrapolates smoothly below that floor. Uses the optional WildBootTests package, installed automatically into the bin/ environment on first use."
            action = :store_true
        "--B"
            help = "Comma-separated adaptive bootstrap iteration schedule. Only used with --boot."
            arg_type = String
            default = "200,200,1600,2000,16000,20000"
        "--ptype"
            help = "Bootstrap p-value type: equaltail or symmetric. Only used with --boot."
            arg_type = String
            default = "equaltail"
            range_tester = x -> x in ("equaltail", "symmetric")
        "--small"
            help = "Apply a small-sample correction to ALL analytical and bootstrap results (default: off). With --small: the cluster-robust (donor-clustered) variance is inflated by G/(G-1) (G = number of donors), the statistic is rescaled accordingly, and p-values use Student's t with G-1 df for single-term tests (summary column 't' instead of 'z') or an F distribution with (q, G-1) df for joint tests (column 'F' instead of 'χ²'). Bootstrap statistics use the same correction (p_boot, being rank-based, is unaffected by the rescaling; p_boot_approx uses the t/F reference), and the reported standard errors (se, se_wald_<term>) include the same factor. Mirrors WildBootTests.jl's small = true. Recommended for cohorts with few donors."
            action = :store_true
        "--no-hotelling"
            help = "Disable the default finite-sample correction of multi-context (joint, q > 1) analytical p-values. By default (one-way donor clustering) the joint statistic is referred to an approximate-Hotelling F with constant df eta = G-1 (G = number of donors): F = chi2 (G-q) / (G q) ~ F(q, G-q), instead of chi2(q). The joint F is the same with and without --small (the small-sample variance scaling G/(G-1) is already contained in it; --small then only affects single-term tests and the bootstrap). The reported joint statistic is this Hotelling F (summary column 'F', also without --small); single-term tests, per-context p-values and p_boot are unaffected. Skipped automatically (with a warning) when G <= q. With --no-hotelling the plain chi2(q) (or, with --small, F(q, G-1)) reference is used."
            action = :store_true
        "--betas"
            help = "Which variants to fit the unrestricted model for, attaching per-variant effect-size estimates as extra output columns (the score test itself never needs them): 'lead' (default) fits only the lead variant(s) -- smallest analytical p-value, including all exactly tied variants -- leaving the estimate columns empty for the rest; 'all' fits every variant (substantially slower); 'none' skips estimates entirely (fastest). Each estimate column also gets an se_wald_<term> column with its cluster-robust (CRVE) standard error at the unrestricted fit (a Wald-type SE, distinct from the null-fit score test behind z/t and p; small-sample corrected only with --small). Independently of --betas, every single-term test (main effect G, or a single-context interaction G & context) reports beta and se for every variant: the one-step estimate and CRVE SE from the null fit, with beta / se equal to the reported z (t with --small)."
            arg_type = String
            default = "lead"
            range_tester = x -> x in ("all", "none", "lead")
        "--per-context"
            help = "For multi-context interaction tests (--effect interaction with 2+ --interaction-with contexts): also report a marginal 1-df p-value column per tested context (p_<context>), computed from the same per-variant null fit and cluster-robust covariance as the joint test -- no extra model fitting. Each accounts for the main effects of all contexts but not for the other G x context interactions (as in a single-context run with the other contexts as covariates); with correlated contexts a true effect in one context also shows up in the others' p-values, so the joint p-value remains the primary inference. Ignored for main/total effects and single-context interaction tests. With --boot, the bootstrap p-values (p_boot, p_boot_approx) always refer to the joint test; per-context p-values are analytical only. Default: true (pass '--per-context false' to omit the columns)."
            arg_type = Bool
            default = true
        "--threads"
            help = "Number of Julia threads to map each gene's variants with (contiguous variant blocks, one per thread, within this single process). Lighter than --workers (no extra processes, no data serialization) and the recommended way to parallelize on one node. The ./bin/dynema-map launcher starts Julia with this thread count automatically; if you invoke bin/dynema_map.jl directly, start Julia with `-t N` (or export JULIA_NUM_THREADS) yourself -- thread count cannot change after startup. Ignored when worker processes are active (--workers or julia -p), and not used with --boot (the bootstrap library manages its own threading). Like --workers, interaction-test results are reproducible for a fixed thread count but can differ at IRLS convergence tolerance (~1e-7) across thread counts."
            arg_type = Int
            default = 0
        "--workers"
            help = "Number of local worker processes to start for parallel mapping. Worker processes started outside this flag (e.g. `julia -p 4 --project=bin bin/dynema_map.jl ...`) are detected and used automatically. For single-node runs prefer --threads (lower memory, no serialization); --workers remains useful with --boot or across-process setups."
            arg_type = Int
            default = 0
        "--skip-existing"
            help = "Skip any gene x effect whose output file already exists -- lets a killed or partially completed batch job be resubmitted without recomputing finished genes. Skipped entries appear in the batch summary with status 'skipped' (lead statistics re-read from the existing file when possible)."
            action = :store_true
        "--check"
            help = "Validate all inputs and exit without mapping: files exist and parse, metadata columns are present, every --bed gene is found in the expression data, the annotation's chromosomes exist in the VCF index, and metadata donors are covered by the VCF samples. Run this before submitting large batches."
            action = :store_true
        "--out"
            help = "Output prefix. Each gene writes its own summary statistics table, named <out>_<gene>.tsv (or <out><gene>.tsv if the prefix ends with '/'; a trailing .tsv on the prefix is stripped; directories are created). Useful to distinguish analyses of the same genes, e.g. --out main vs --out interaction. Default: <gene>.tsv in the current directory."
            arg_type = String
            default = ""
        "--log"
            help = "Path to save a full transcript of this run (the exact command invoked, plus everything printed to the console -- progress, warnings, and the results tables, for every gene in the batch). Default: <out prefix>.log, or dynema_map.log if no --out is given."
            default = nothing
    end

    return parse_args(s)

end

# ---------------------------------------------------------------------------- #
#                                   Helpers                                    #
# ---------------------------------------------------------------------------- #

splitcsv(x::Nothing) = String[]
splitcsv(x::AbstractString) = isempty(strip(x)) ? String[] : String.(strip.(split(x, ",")))

readtable(path::AbstractString) = CSV.read(path, DataFrame)

"""
    scale_columns!(df, cols) -> (scaled, skipped)

Standardizes each numeric column in `cols` of `df` in place to mean 0 and
variance 1 (sample standard deviation, computed over the non-missing rows;
`missing` entries are preserved). Implements `--scale-covariates`: applies to
--covariates and --interaction-with (context) columns only -- genotype dosages
and gene expression are never touched.

Columns are left as they are, and reported in `skipped` as `(name, reason)`,
when they are non-numeric (categorical covariates such as sex are dummy-coded
by the formula machinery and must keep their labels), boolean, or constant
(standardizing would divide by zero; a constant covariate is redundant with
the intercept anyway).
"""
function scale_columns!(df::DataFrame, cols::Vector{String})
    scaled, skipped = String[], Tuple{String, String}[]
    for c in cols
        x = df[!, c]
        T = nonmissingtype(eltype(x))
        if !(T <: Real) || T <: Bool
            push!(skipped, (c, "non-numeric"))
            continue
        end
        obs = collect(skipmissing(x))
        n = length(obs)
        if n < 2
            push!(skipped, (c, "fewer than 2 observed values"))
            continue
        end
        m = sum(obs) / n
        s = sqrt(sum(abs2, obs .- m) / (n - 1))
        if !(isfinite(s) && s > 0)
            push!(skipped, (c, "constant"))
            continue
        end
        df[!, c] = [ismissing(v) ? missing : (Float64(v) - m) / s for v in x]
        push!(scaled, c)
    end
    return scaled, skipped
end

"""
    resolve_interactions(effect, interaction_with_arg) -> Vector{String}

Resolves the context columns that should appear as `G & context` terms in
the model formula (passed to `build_formula`, and used to validate --meta's
columns before that):

- If `--effect` is `interaction`/`total` (which always test at least one
  `G & context` term), `--interaction-with` must be given explicitly and
  non-empty -- errors immediately otherwise, rather than guessing.
- If `--effect` is `main`, `--interaction-with` is optional: given
  explicitly, its interaction terms are still added to the formula (e.g. so
  `--effect main --interaction-with CV1` can adjust for a G x CV1
  interaction without testing it); omitted, no interaction terms are added.

Every interaction context automatically gets a main-effect term in the
model (see `build_formula`); contexts to adjust for *without* an
interaction belong in `--covariates`.
"""
function resolve_interactions(effect::String,
                               interaction_with_arg::Union{Nothing,Vector{String}})

    if effect in ("interaction", "total")
        (interaction_with_arg === nothing || isempty(interaction_with_arg)) &&
            error("--effect $effect requires --interaction-with (a non-empty, comma-separated " *
                  "list of context columns to test G-by-context interactions for)")
    end

    # Duplicates within --interaction-with would create identical G & context
    # terms (and a rank-deficient joint test). Error rather than silently
    # deduplicate: the user must be explicit about which interactions are
    # being tested.
    if interaction_with_arg !== nothing
        dupes = unique([c for c in interaction_with_arg if count(==(c), interaction_with_arg) > 1])
        isempty(dupes) ||
            error("--interaction-with lists context(s) more than once ($(join(dupes, ", "))); " *
                  "each context to test must appear exactly once")
    end

    return interaction_with_arg === nothing ? String[] : interaction_with_arg

end

"""
    build_formula(covariates, effect, interaction_with)

Builds a `FormulaTerm` and the `termtest` argument for `map_locus`
programmatically (equivalent to writing e.g. `@formula(0 ~ 1 + G + C1 + G & C1)`
by hand), from plain lists of column names supplied on the command line.
Each context in `interaction_with` (see `resolve_interactions`) contributes
both its main-effect term and a `G & context` term (an interaction without
its main effect would be an unusual, generally statistically improper
model); the interaction terms are only added to `termtest` (i.e. actually
tested, alongside/instead of `G`) when `effect` is `interaction`/`total`.
"""
function build_formula(covariates::Vector{String},
                        effect::String, interaction_with::Vector{String})

    rhs_terms = Any[term(1), term(:G)]
    for c in unique(covariates)
        push!(rhs_terms, term(Symbol(c)))
    end
    # A context listed in both --covariates and --interaction-with (easy to
    # do by mistake) is harmless: its main effect enters the model once.
    for c in interaction_with
        c in covariates || push!(rhs_terms, term(Symbol(c)))
    end
    for c in interaction_with
        push!(rhs_terms, term(:G) & term(Symbol(c)))
    end

    termtest = String[]

    if effect in ("main", "total")
        push!(termtest, "G")
    end

    if effect in ("interaction", "total")
        isempty(interaction_with) &&
            error("--effect $effect requires a non-empty --interaction-with (this should have been caught earlier by resolve_interactions)")
        for c in interaction_with
            push!(termtest, "G & $(c)")
        end
    end

    rhs = reduce(+, rhs_terms)
    f = FormulaTerm(term(0), rhs)

    return f, (length(termtest) == 1 ? termtest[1] : termtest)

end

# ---------------------------------------------------------------------------- #
#                                     Main                                     #
# ---------------------------------------------------------------------------- #

"""
    run_map(args; term_size = displaysize(stdout))

The actual body of `dynema_map.jl`, factored out from `main()` so it can be
run inside `with_tee_log` (see cli_output.jl) -- everything it prints via
`section`/`bullet`/`@warn`/`show` etc. is thereby captured to `--log` as
well as the console.

`term_size` should be the real terminal's `displaysize(stdout)`, captured in
`main()` *before* `with_tee_log` redirects stdout to a pipe -- a pipe isn't
a TTY and can't report a terminal size, so without this the results table
would fall back to wrapping at Julia's narrow non-interactive default width
instead of what actually fits the user's terminal.
"""
function run_map(args; term_size = displaysize(stdout))

    covariates           = splitcsv(args["covariates"])
    interaction_with_arg = args["interaction-with"] === nothing ? nothing : splitcsv(args["interaction-with"])

    # Effects to test: a comma-separated subset of main/interaction/total.
    # Each effect gets its own model; in a multi-effect run, 'main' is the
    # classic main-effect model *without* G x context terms (matching a
    # standalone --effect main run), while interaction/total include them.
    effects = unique(String.(strip.(split(args["effect"], ","))))

    # Fails immediately (before any file loading below) if interaction/total
    # was requested without a non-empty --interaction-with -- see
    # resolve_interactions's docstring.
    effect_iw = Dict(e => resolve_interactions(e,
                        (e == "main" && length(effects) > 1) ? nothing : interaction_with_arg)
                     for e in effects)
    all_iw = unique(reduce(vcat, values(effect_iw); init = String[]))
    variant_filter       = splitcsv(args["variants"])
    B                = parse.(Int, splitcsv(args["B"]))
    ptype            = Symbol(args["ptype"])
    id_col           = args["cell-id-col"]
    donor_col        = args["donor-col"]

    # ------------------------------- Gene batch ------------------------------- #

    # The --bed file specifies both WHAT to map (its gene column drives the
    # expression lookup) and WHERE (positions/strand give each TSS for the
    # VCF extraction). Each of its rows is one gene: a multi-row file is a
    # batch, mapped sequentially within this run.
    genes = Dynema.read_gene_bed(args["bed"])

    section("Gene batch")
    bullet("file: $(args["bed"])")
    shown = join([g.gene for g in first(genes, 8)], ", ") * (length(genes) > 8 ? ", ..." : "")
    bullet("$(length(genes)) gene(s): $shown")

    # Validate --meta's columns (cell id, donor id, contexts, covariates) up
    # front, before the potentially slow genotype/expression reads below --
    # so a typo'd column name fails fast instead of after a multi-minute
    # VCF/Matrix Market extraction.
    section("Reading metadata")
    bullet("file: $(args["meta"])")
    meta = readtable(args["meta"])
    id_col in names(meta) || error("--meta is missing cell-id column '$id_col'")
    donor_col in names(meta) || error("--meta is missing donor-id column '$donor_col'")
    for c in vcat(covariates, all_iw)
        c in names(meta) || error("Column '$c' not found in --meta")
    end
    bullet("cell-id column: $id_col, donor-id column: $donor_col")
    isempty(covariates) || bullet("covariates: $(join(covariates, ", "))")
    isempty(all_iw) || bullet("interaction context(s): $(join(all_iw, ", "))")
    bullet("found $(nrow(meta)) cell(s)")
    bullet("found $(length(unique(meta[:, donor_col]))) donor(s)")

    # --scale-covariates: standardize numeric covariates and contexts over the
    # analysis cells (every --meta row is a modelled cell -- expression is
    # aligned to --meta below, never the other way round). Done once here so
    # every gene and effect in the batch sees identical, consistently scaled
    # columns; G and the expression counts are never touched.
    scale_cols = unique(vcat(covariates, all_iw))
    if args["scale-covariates"] && !isempty(scale_cols)
        scaled, skipped = scale_columns!(meta, scale_cols)
        bullet("scaled to mean 0, variance 1: $(isempty(scaled) ? "none" : join(scaled, ", "))")
        for (c, why) in skipped
            bullet("not scaled ($why): $c", indent = 2)
        end
    elseif !isempty(scale_cols)
        bullet("covariates/contexts used as given (--scale-covariates false)")
    end

    # --------------------- Batch-shared inputs, read once --------------------- #

    mtx, features, barcodes = resolve_mtx_triplet(args["expr-prefix"])
    section("Gene expression (Matrix Market)")
    bullet("matrix:    $mtx")
    bullet("features:  $features")
    bullet("barcodes:  $barcodes")

    # The model formulas are gene-independent: build and report them once.
    models = map(effects) do e
        f_e, tt_e = build_formula(covariates, e, effect_iw[e])
        (effect = e, f = f_e, termtest = tt_e)
    end
    section(length(models) > 1 ? "Models" : "Model")
    for mdl in models
        bullet("[$(mdl.effect)] formula: $(mdl.f)")
        bullet("testing term(s): $(mdl.termtest isa AbstractVector ? join(mdl.termtest, ", ") : mdl.termtest)", indent = 2)
    end

    # ------------------------------ Output naming ----------------------------- #

    out_prefix = args["out"]
    endswith(out_prefix, ".tsv") && (out_prefix = out_prefix[1:end - 4])
    # With a single effect, filenames stay <out>_<gene>.tsv; with several,
    # the effect is included: <out>_<effect>_<gene>.tsv.
    outpath_for(glabel, effect) = begin
        tag = length(effects) > 1 ? "$(effect)_$(glabel)" : glabel
        isempty(out_prefix) ? "$(tag).tsv" :
            endswith(out_prefix, "/") ? out_prefix * tag * ".tsv" :
            out_prefix * "_" * tag * ".tsv"
    end
    outdir = dirname(out_prefix)
    isempty(outdir) || mkpath(outdir)
    endswith(out_prefix, "/") && mkpath(out_prefix)

    # ------------------------------- Check mode -------------------------------- #

    # --check: validate everything a batch job will need -- in seconds, without
    # mapping -- so a typo fails one interactive command instead of a hundred
    # submitted jobs. Hard failures above (missing files, bad meta columns,
    # malformed bed) have already surfaced by this point; here the per-gene
    # and cross-file consistency checks run, accumulating every problem found.
    if args["check"]
        section("Check mode (--check): validating inputs without mapping")
        issues = String[]

        # Expression: every bed gene must be resolvable
        feats = Dynema.read_feature_fields(features)
        isfile(Dynema.dgx_sidecar_path(mtx)) ||
            bullet("note: no .dgx index next to $mtx -- each gene will trigger a full matrix scan; run dynema-prepare-expr once")
        for g in genes
            try
                Dynema.match_feature_row(feats, g.gene; features_path = String(features))
            catch err
                push!(issues, "expression: $(sprint(showerror, err))")
            end
        end

        # Genotypes: index, chromosomes, and donor coverage
        try
            isfile(args["vcf"]) || error("VCF not found: $(args["vcf"])")
            (isfile(args["vcf"] * ".tbi") || isfile(args["vcf"] * ".csi")) ||
                error("no tabix index (.tbi/.csi) next to $(args["vcf"]) -- run dynema-prepare-vcf once")
            for c in unique([g.chr for g in genes])
                try
                    Dynema.verify_chr(args["vcf"], c)
                catch err
                    push!(issues, "vcf: $(sprint(showerror, err))")
                end
            end
            vsamples = Dynema.vcf_samples(args["vcf"])
            donor_set = if args["samples"] !== nothing
                smap = readtable(args["samples"])
                for c in ("vcf_id", "donor_id")
                    c in names(smap) || error("--samples is missing required column '$c'")
                end
                Set(smap.donor_id[map(v -> v in Set(vsamples), smap.vcf_id)])
            else
                Set(vsamples)
            end
            missing_donors = setdiff(unique(meta[:, donor_col]), donor_set)
            isempty(missing_donors) ||
                push!(issues, "donors: $(length(missing_donors)) --meta donor(s) have no genotype " *
                              "(e.g. $(join(first(collect(missing_donors), 3), ", "))); check --vcf/--samples")
        catch err
            push!(issues, "vcf: $(sprint(showerror, err))")
        end

        if isempty(issues)
            bullet("all checks passed -- ready to map $(length(genes)) gene(s) x $(length(effects)) effect(s)")
            return
        end
        for i in issues
            bullet("PROBLEM: $i")
        end
        error("--check found $(length(issues)) problem(s); nothing was mapped")
    end

    # --------------------------- Resume support helpers ------------------------- #

    # Summary row for a gene x effect skipped via --skip-existing: lead
    # statistics are re-read from the existing output so a resumed batch still
    # produces a complete summary table.

    # Lead-variant effect sizes for the batch summary: the genotype main effect
    # `G` and every `G & <context>` coefficient present in a per-gene table,
    # each with its Wald CRVE SE (`se_wald_<term>`), as `lead_<term>` /
    # `lead_se_wald_<term>` columns. Empty when the run used --betas none.
    # Effects differ in which terms exist, so the union of columns is taken
    # when the summary frame is assembled (see summary_frame).
    function lead_estimates(df, li)
        terms = filter(t -> t == "G" || startswith(t, "G & "), names(df))
        pairs = Pair{Symbol, Any}[]
        for t in terms
            push!(pairs, Symbol("lead_" * t) => df[li, t])
            se = "se_wald_" * t
            push!(pairs, Symbol("lead_" * se) => (se in names(df) ? df[li, se] : missing))
        end
        return (; pairs...)
    end

    # Rows carry different key sets (effects with different tested terms;
    # failed/skipped rows with none): union the columns, fill with missing,
    # and keep the fixed summary columns first (ordered by first appearance).
    function summary_frame(rows)
        cols = Symbol[]
        for r in rows, k in keys(r)
            k in cols || push!(cols, k)
        end
        # out_file last for readability
        cols = vcat(filter(!=(:out_file), cols), filter(==(:out_file), cols))
        DataFrame([c => [haskey(r, c) ? r[c] : missing for r in rows] for c in cols])
    end

    function skipped_row(glabel, g, effect, path)
        base = (gene = glabel, effect = effect, status = "skipped",
                chr = g.chr, tss = g.tss)
        try
            df = readtable(path)
            li = argmin(df.p)
            statcol_i = findfirst(c -> c in ("z", "t", "χ²", "F"), names(df))
            statcol = statcol_i === nothing ? nothing : names(df)[statcol_i]
            return merge(base, (n_variants = nrow(df),
                lead_variant = df.variant[li],
                lead_pos = "pos" in names(df) ? df.pos[li] : missing,
                stat_type = statcol === nothing ? missing : statcol,
                lead_stat = statcol === nothing ? missing : df[li, statcol],
                lead_p = df.p[li],
                lead_p_boot = "p_boot" in names(df) ? df.p_boot[li] : missing,
                lead_p_boot_approx = "p_boot_approx" in names(df) ? df.p_boot_approx[li] : missing),
                lead_estimates(df, li), (out_file = path,))
        catch
            return merge(base, (n_variants = missing, lead_variant = missing, lead_pos = missing,
                stat_type = missing, lead_stat = missing, lead_p = missing,
                lead_p_boot = missing, lead_p_boot_approx = missing, out_file = path))
        end
    end

    # -------------------------------- Map one gene ---------------------------- #

    function map_gene(g)

        # --skip-existing: when every requested effect's output already
        # exists, skip the gene before paying for any extraction.
        if args["skip-existing"] &&
           all(isfile(outpath_for(g.gene, mdl.effect)) for mdl in models)
            bullet("all output file(s) already exist; skipping (--skip-existing)")
            return [skipped_row(g.gene, g, mdl.effect, outpath_for(g.gene, mdl.effect)) for mdl in models]
        end

        gene = g.gene

        # Genotypes first: VCF extraction is normally much faster than an
        # unindexed Matrix Market scan, so genotype failures surface early.
        geno_t0 = time()
        bullet("extracting genotypes from $(args["vcf"])")
        r = extract_geno_dataframe(
            vcf = args["vcf"],
            chr = g.chr,
            tss = g.tss,
            window = args["window"],
            field = args["field"],
            samples_file = args["samples"],
            donor_col = donor_col,
            maf = args["maf"],
            max_missing = args["max-missing"],
            verbose = false,
        )
        bullet("cis-window: $(r.chr):$(r.start_pos)-$(r.end_pos) (TSS $(r.tss) +/- $(args["window"]) bp, from --bed)", indent = 2)
        bullet("samples: $(r.n_samples_vcf) in VCF, $(r.n_samples_matched) retained after sample matching", indent = 2)
        bullet("variants in region: $(r.n_variants_total); retained: $(r.n_retained) " *
               "(skipped: $(r.n_multiallelic) multiallelic, $(r.n_no_field) missing GP/DS, " *
               "$(r.n_high_missing) high-missingness)", indent = 2)
        vcf_pos_map = Dict(zip(names(r.geno)[2:end], r.positions))
        geno_df = r.geno
        ncol(geno_df) == 1 &&
            error("No variants extracted (0 columns besides '$donor_col'); nothing to test. " *
                  "Check --bed/--window (and that the annotation's chromosome naming matches the VCF's), " *
                  "and --maf/--max-missing.")
        bullet("genotypes ready in $(elapsed_str(geno_t0))")

        expr_t0 = time()
        re = extract_gene_expression(
            mtx = mtx,
            features = features,
            barcodes = barcodes,
            gene = gene,
            id_col = id_col,
            verbose = false,
        )
        bullet("gene '$gene' found at expression row $(re.target_row) of $(re.n_genes); " *
               "$(re.n_found) nonzero entries across $(re.n_cells) cell(s)")
        expr_df = re.expr
        id_col in names(expr_df) || error("Expression table is missing cell-id column '$id_col'")

        gene_cols = setdiff(names(expr_df), [id_col])
        isempty(gene_cols) && error("Expression table has no gene columns besides '$id_col'")
        hits = filter(c -> Dynema.stripver(c) == Dynema.stripver(gene), gene_cols)
        isempty(hits) && error("Gene '$gene' not found in the expression table")
        length(hits) > 1 &&
            error("Gene '$gene' matches multiple expression columns ($(join(hits, ", ")))")
        gene_col = hits[1]
        gene_label = gene
        bullet("expression ready in $(elapsed_str(expr_t0))")

        # ----------------------- Align expression to metadata ------------------ #

        expr_lookup = Dict(zip(expr_df[:, id_col], expr_df[:, gene_col]))
        missing_expr = setdiff(meta[:, id_col], expr_df[:, id_col])
        isempty(missing_expr) ||
            error("$(length(missing_expr)) cell(s) in --meta are absent from the expression barcodes (e.g. $(first(missing_expr)))")
        pheno = Float64.([expr_lookup[cid] for cid in meta[:, id_col]])

        # ------------------------ Expand genotypes to cells -------------------- #

        donor_ids = geno_df[:, donor_col]
        snp_cols  = isempty(variant_filter) ? setdiff(names(geno_df), [donor_col]) : variant_filter
        for v in snp_cols
            v in names(geno_df) || error("Variant '$v' not found in the --vcf extraction")
        end

        missing_donors = setdiff(unique(meta[:, donor_col]), donor_ids)
        isempty(missing_donors) ||
            error("$(length(missing_donors)) donor(s) in --meta have no matching genotype (e.g. $(first(missing_donors))); check --vcf and --samples")

        geno_mat = Matrix(geno_df[:, snp_cols])
        ex_geno = expand_genotypes(geno_mat, donor_ids, meta[:, donor_col], snp_cols)

        # Positions come from the VCF automatically. Resolved once per gene,
        # shared across effects.
        gene_pos = nothing
        pos = get.(Ref(vcf_pos_map), snp_cols, missing)
        if any(ismissing, pos)
            missing_pos = snp_cols[ismissing.(pos)]
            @warn "No position found for $(length(missing_pos)) variant(s) (e.g. $(first(missing_pos))); positions not attached"
        else
            gene_pos = Int.(pos)
        end

        # ------------------------- Run Dynema (per effect) ---------------------- #

        rows = NamedTuple[]
        for mdl in models
            tag = length(models) > 1 ? "[$(mdl.effect)] " : ""
            outpath = outpath_for(gene_label, mdl.effect)
            if args["skip-existing"] && isfile(outpath)
                bullet("$(tag)$outpath exists; skipping (--skip-existing)")
                push!(rows, skipped_row(gene_label, g, mdl.effect, outpath))
                continue
            end
            try
                bullet("$(tag)mapping $(length(snp_cols)) variant(s)...")
                res = map_locus(mdl.f;
                    pheno = pheno,
                    geno = ex_geno,
                    meta = meta,
                    groups = meta[:, donor_col],
                    termtest = mdl.termtest,
                    parallel = args["workers"] > 0 || nworkers() > 1,
                    betas = Symbol(args["betas"]),
                    boot = args["boot"],
                    B = B,
                    ptype = ptype,
                    gene = gene_label,
                    chr = g.chr,
                    percontext = args["per-context"],
                    small = args["small"],
                    hotelling = args["no-hotelling"] ? false : nothing,
                )
                gene_pos === nothing || set_pos!(res, gene_pos)

                # Dynema only defines the MIME"text/plain" show method (used
                # for REPL auto-display), so invoke it explicitly to get the
                # pretty-printed summary instead of Julia's generic fallback.
                show(IOContext(stdout, :displaysize => term_size), MIME("text/plain"), res)
                println()

                summ = copy(get_summary(res))
                if get_pos(res) !== nothing
                    insertcols!(summ, 2, :pos => get_pos(res))
                    insertcols!(summ, 2, :chr => fill(g.chr, nrow(summ)))
                end
                CSV.write(outpath, summ; delim = '\t')
                bullet("$(tag)wrote summary statistics for $(nrow(summ)) variant(s) to $outpath")

                # One summary row per gene x effect, for the batch summary table.
                li = argmin(summ.p)
                statcol = get_stattype(res)
                push!(rows, merge((gene = gene_label,
                    effect = mdl.effect,
                    status = "ok",
                    chr = g.chr,
                    tss = g.tss,
                    n_variants = nrow(summ),
                    lead_variant = summ.variant[li],
                    lead_pos = "pos" in names(summ) ? summ.pos[li] : missing,
                    stat_type = statcol,
                    lead_stat = summ[li, statcol],
                    lead_p = summ.p[li],
                    lead_p_boot = "p_boot" in names(summ) ? summ.p_boot[li] : missing,
                    lead_p_boot_approx = "p_boot_approx" in names(summ) ? summ.p_boot_approx[li] : missing),
                    lead_estimates(summ, li), (out_file = outpath,)))
            catch err
                # Single gene + single effect: fail loudly (rethrown again by
                # the batch loop); otherwise one failed effect must not sink
                # the others.
                (length(batch) == 1 && length(models) == 1) && rethrow()
                bt = catch_backtrace()
                @warn "Mapping failed for gene $gene_label, effect $(mdl.effect); continuing" exception = (err, bt)
                push!(rows, (gene = gene_label, effect = mdl.effect, status = "failed",
                    chr = g.chr,
                    tss = g.tss,
                    n_variants = missing, lead_variant = missing, lead_pos = missing,
                    stat_type = missing, lead_stat = missing, lead_p = missing,
                    lead_p_boot = missing, lead_p_boot_approx = missing, out_file = missing))
            end
        end

        return rows

    end

    # ---------------------------- Map the whole batch -------------------------- #

    batch = genes
    n_ok = 0
    failed = String[]
    gene_rows = NamedTuple[]
    batch_t0 = time()

    for (gi, g) in enumerate(batch)
        glabel = g.gene
        section(length(batch) > 1 ? "Gene $glabel [$gi/$(length(batch))]" : "Gene $glabel")
        try
            rows = map_gene(g)
            append!(gene_rows, rows)
            all(r -> r.status in ("ok", "skipped"), rows) ? (n_ok += 1) : push!(failed, glabel)
        catch err
            # For a single-gene run, fail loudly (as before); in a batch, one
            # bad gene (e.g. absent from the features file) must not sink the
            # rest of the job.
            length(batch) == 1 && rethrow()
            bt = catch_backtrace()
            @warn "Mapping failed for gene $glabel; continuing with the remaining genes" exception = (err, bt)
            push!(failed, glabel)
            for mdl in models
                push!(gene_rows, (gene = glabel, effect = mdl.effect, status = "failed",
                    chr = g.chr,
                    tss = g.tss,
                    n_variants = missing, lead_variant = missing, lead_pos = missing,
                    stat_type = missing, lead_stat = missing, lead_p = missing,
                    lead_p_boot = missing, lead_p_boot_approx = missing, out_file = missing))
            end
        end
    end

    # ------------------------- Batch-level gene summary ------------------------- #

    # One row per gene (lead variant and its statistics), so a batch's -- or,
    # concatenated across chunks, a whole study's -- top associations can be
    # inspected without parsing every per-gene table.
    summary_path = isempty(out_prefix) ? "dynema_summary.tsv" :
        endswith(out_prefix, "/") ? out_prefix * "summary.tsv" : out_prefix * "_summary.tsv"
    CSV.write(summary_path, summary_frame(gene_rows); delim = '\t')

    section("Done")
    bullet("$n_ok/$(length(batch)) gene(s) fully mapped ($(join(effects, ", "))) in $(elapsed_str(batch_t0))")
    n_skipped = count(r -> r.status == "skipped", gene_rows)
    n_skipped > 0 && bullet("$n_skipped gene x effect output(s) skipped (--skip-existing)")
    isempty(failed) || bullet("gene(s) with failures: $(join(failed, ", "))")
    bullet("per-gene summary (lead variants): $summary_path")

end

"""
    main()

Parses CLI arguments, prints the invoking command, then runs `run_map(args)`
wrapped in `with_tee_log` so the whole run's console output -- and that same
command -- is saved to `--log` (default: the --out prefix with `.log`
appended, or `dynema_map.log`) in addition to being shown on the terminal as
usual.
"""
function main()

    args = parse_commandline()

    out_stem = args["out"]
    endswith(out_stem, ".tsv") && (out_stem = out_stem[1:end - 4])
    log_path = args["log"] !== nothing ? args["log"] :
        isempty(out_stem)          ? "dynema_map.log" :
        endswith(out_stem, "/")    ? out_stem * "dynema_map.log" :
                                     out_stem * ".log"
    command  = "dynema_map.jl " * join(shell_quote.(ARGS), " ")

    section("Command")
    bullet(command)

    # Captured before with_tee_log redirects stdout to a (non-TTY) pipe, so
    # the results table below still wraps at the real terminal's width.
    term_size = displaysize(stdout)

    with_tee_log(log_path; command = command) do
        run_map(args; term_size = term_size)
    end

end

main()
