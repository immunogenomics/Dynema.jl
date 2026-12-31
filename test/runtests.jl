using Dynema
using Test
using LinearAlgebra
using Random
using Distributions
using DataFrames
using StatsModels
using WildBootTests   # optional dependency: enables boot = true and the self-check of the direct score test

# Internal helpers under test (not exported)
using Dynema: smallsample_factors, crvetest_direct, crve_percomponent,
              crve_se, pass_counts, combine_pass, compute_pvalue,
              check_reserved_columns, hotelling_pvalue

# Synthetic score-test ingredients: G clusters, k parameters, tested columns `tested`
function synth(; G = 12, k = 4, nobs = 480, seed = 1)
    rng = MersenneTwister(seed)
    Sg = randn(rng, G, k)
    M = randn(rng, k, k)
    A = inv(M' * M + k * I)
    counts = rand(rng, 1:5, G)
    clustshare = counts ./ sum(counts)
    return A, Sg, clustshare, nobs
end

@testset "Dynema.jl" begin

    @testset "reserved output column names" begin
        # ordinary terms pass
        @test check_reserved_columns(["(Intercept)", "G", "tbru_age", "gPC1", "G & CV1"]) === nothing
        # fixed reserved names, including the t / F statistic types
        for bad in ("p", "z", "t", "χ²", "F", "variant", "p_boot", "pos")
            @test_throws ArgumentError check_reserved_columns(["(Intercept)", "G", bad])
        end
        # per-context p-value columns
        @test check_reserved_columns(["G", "p_CV1x"], ["p_CV1", "p_CV2"]) === nothing
        @test_throws ArgumentError check_reserved_columns(["G", "p_CV1"], ["p_CV1", "p_CV2"])
        # se_wald_<term> of another term
        @test_throws ArgumentError check_reserved_columns(["G", "age", "se_wald_age"])
        @test check_reserved_columns(["G", "se_wald_age"]) === nothing   # no term `age` -> no clash
        # the message names the offenders
        err = nothing
        try
            check_reserved_columns(["G", "p", "pos"])
        catch e
            err = e
        end
        @test err isa ArgumentError
        @test occursin("\"p\"", err.msg) && occursin("\"pos\"", err.msg)

        # end to end: a covariate called `pos` is rejected up front
        rng = MersenneTwister(2)
        G, per = 6, 10; n = G * per
        didx = repeat(1:G, inner = per)
        geno = Float64.(rand(rng, 0:2, G, 2)[didx, :])
        y = Float64[rand(rng, Poisson(2.0)) for _ in 1:n]
        meta = DataFrame(pos = randn(rng, n))
        @test_throws ArgumentError map_locus(@formula(0 ~ 1 + G + pos); pheno = y, geno = geno,
                                             meta = meta, groups = string.("d", didx), termtest = "G")
    end

    @testset "smallsample_factors" begin
        @test smallsample_factors(false, 12, 480) == (1.0, 1.0, 0.0)
        cm, ss, dofr = smallsample_factors(true, 12, 480)
        @test cm ≈ 12 / 11
        @test ss ≈ 480 / 479
        @test dofr == 11.0
        @test_throws ArgumentError smallsample_factors(true, 1, 480)
    end

    @testset "crvetest_direct: z/t, χ²/F and SE consistency" begin
        A, Sg, share, nobs = synth()
        G = size(Sg, 1)

        # 1 df ------------------------------------------------------------
        R1 = BitMatrix([0 0 0 1])
        d0 = crvetest_direct(R1, A, Sg, share)                       # small = false
        d1 = crvetest_direct(R1, A, Sg, share; small = true, nobs = nobs)

        @test d0.stattype == "z" && d1.stattype == "t"
        # Statistic is exactly beta / se in both modes
        @test d0.stat ≈ d0.beta[1] / d0.se[1]
        @test d1.stat ≈ d1.beta[1] / d1.se[1]
        # beta (one-step estimate) does not depend on `small`; SE does
        @test d0.beta ≈ d1.beta
        cm, ss, _ = smallsample_factors(true, G, nobs)
        @test d1.se[1] ≈ d0.se[1] * sqrt(cm / ss)
        # Reference distributions
        @test d0.p ≈ 2 * ccdf(Normal(), abs(d0.stat))
        @test d1.p ≈ 2 * ccdf(TDist(G - 1), abs(d1.stat))
        @test d1.p >= d0.p   # t(G-1) + inflated variance is never more significant

        # > 1 df ------------------------------------------------------------
        R2 = BitMatrix([0 0 1 0; 0 0 0 1])
        j0 = crvetest_direct(R2, A, Sg, share)
        j1 = crvetest_direct(R2, A, Sg, share; small = true, nobs = nobs)
        @test j0.stattype == "χ²" && j1.stattype == "F"
        @test j0.p ≈ ccdf(Chisq(2), j0.stat)
        @test j1.p ≈ ccdf(FDist(2, G - 1), j1.stat)
        # per-component p-values use the same 1-df reference as the 1-df test
        @test j1.pk ≈ crve_percomponent(R2, A, Sg, share; small = true, nobs = nobs)
        @test j0.pk ≈ crve_percomponent(R2, A, Sg, share)
        @test all(j1.pk .>= j0.pk)
        # ... and are marginal: identical to the 1-df test in the model without the
        # other tested term (its row/column dropped from the information matrix)
        H = inv(A)
        for (k, keep) in ((1, [1, 2, 3]), (2, [1, 2, 4])), (j, small) in ((j0, false), (j1, true))
            m = crvetest_direct(BitMatrix([0 0 1]), inv(H[keep, keep]), Sg[:, keep], share;
                                small = small, nobs = nobs)
            @test j.pk[k] ≈ m.p
        end
    end

    @testset "hotelling_pvalue / crvetest_direct(hotelling = true)" begin
        A, Sg, share, nobs = synth()
        G = size(Sg, 1)
        R2 = BitMatrix([0 0 1 0; 0 0 0 1])
        j0 = crvetest_direct(R2, A, Sg, share)
        jh = crvetest_direct(R2, A, Sg, share; hotelling = true)
        # reported statistic is our own F = χ²₀ (G-q)/(G q) ~ F(q, G-q) (η = G-1, CR0 meat)
        @test jh.stattype == "F" && jh.dof_r == G - 2
        @test jh.stat ≈ j0.stat * (G - 2) / (G * 2)
        @test jh.p ≈ ccdf(FDist(2, G - 2), jh.stat)
        @test jh.p ≈ hotelling_pvalue(j0.stat, 2, G)
        @test jh.p >= j0.p                       # never more significant than χ²(q)
        @test jh.pk ≈ j0.pk                      # per-context 1-df p-values unchanged
        # q = 1 is untouched by the flag; incompatible/invalid settings error
        R1 = BitMatrix([0 0 0 1])
        @test crvetest_direct(R1, A, Sg, share; hotelling = true).p ≈ crvetest_direct(R1, A, Sg, share).p
        # with `small`: built from the CR1-scaled χ² (= χ²₀ (G-1)/G) -> the identical F and p
        js = crvetest_direct(R2, A, Sg, share; small = true, nobs = nobs)
        jsh = crvetest_direct(R2, A, Sg, share; small = true, nobs = nobs, hotelling = true)
        χ²cm = js.stat * 2 / (nobs / (nobs - 1))
        @test jsh.stattype == "F" && jsh.stat ≈ χ²cm * (G - 2) / ((G - 1) * 2)
        @test jsh.stat ≈ jh.stat && jsh.p ≈ jh.p          # small and non-small agree for joint tests
        @test jsh.p ≈ ccdf(FDist(2, G - 2), jsh.stat)
        @test χ²cm ≈ j0.stat * (G - 1) / G
        @test_throws ArgumentError hotelling_pvalue(5.0, 12, 12)
        # null calibration: χ² from genuinely null scores is ≈ uniform under the F reference
        rng = MersenneTwister(7); q = 5; Gn = 40
        ps = map(1:4000) do _
            Z = randn(rng, Gn, q); sh = fill(1 / Gn, Gn)
            Rq = BitMatrix(hcat(zeros(Int, q, 0), Matrix(I, q, q)))
            crvetest_direct(Rq, Matrix(1.0I, q, q), Z, sh; hotelling = true).p
        end
        @test 0.035 < mean(ps .< 0.05) < 0.065
    end

    @testset "crve_percomponent keyword method (row-level scores)" begin
        rng = MersenneTwister(7)
        G, per, k = 9, 25, 3
        clustid = repeat(1:G, inner = per)
        n = length(clustid)
        scores = randn(rng, n, k)
        M = randn(rng, k, k); A = inv(M' * M + k * I)
        R = BitMatrix([0 0 1])

        Sg = zeros(G, k); share = zeros(G)
        for i in 1:n
            Sg[clustid[i], :] .+= scores[i, :]; share[clustid[i]] += 1
        end
        share ./= n

        for small in (false, true)
            @test crve_percomponent(R, A; scores = scores, clustid = clustid, small = small) ≈
                  crve_percomponent(R, A, Sg, share; small = small, nobs = n)
        end
    end

    @testset "crve_se (unrestricted Wald-type CRVE SE)" begin
        rng = MersenneTwister(3)
        G, per = 10, 30
        clustid = repeat(1:G, inner = per); n = length(clustid)
        X = hcat(ones(n), randn(rng, n), randn(rng, n))
        β = [0.4, 0.1, -0.2]
        y = Float64[rand(rng, Poisson(m)) for m in exp.(X * β)]
        groups = reshape(clustid, :, 1)

        # Naive per-cluster sandwich
        μ = exp.(X * β)
        bread = inv(X' * (μ .* X))
        meat = zeros(3, 3)
        for g in 1:G
            idx = clustid .== g
            s = X[idx, :]' * (y[idx] .- μ[idx])
            meat .+= s * s'
        end
        V = bread * meat * bread

        @test crve_se(X, y, β, groups) ≈ sqrt.(diag(V))
        cm, ss, _ = smallsample_factors(true, G, n)
        @test crve_se(X, y, β, groups; small = true) ≈ sqrt.(diag(V) .* (cm / ss))
        # multiway clustering is not implemented -> NaN
        @test all(isnan, crve_se(X, y, β, hcat(clustid, clustid)))
    end

    @testset "bootstrap helpers: t/F behave like z/χ²" begin
        boot = [-2.0, -1.0, -0.5, 0.2, 0.9, 1.4, 2.5]
        # signed (z, t): two-sided, min of tail counts
        for st in ("z", "t")
            c1, c2 = pass_counts(1.0, boot, st)
            @test (c1, c2) == (count(<(1.0), boot), count(>(1.0), boot))
            @test combine_pass(c1, c2, st) == min(c1, c2)
            @test compute_pvalue(3, 100, st) ≈ 2 * 3 / 100
            @test compute_pvalue(0, 100, st) ≈ 2 / 101
        end
        # upper-tailed (χ², F)
        for st in ("χ²", "F")
            c1, c2 = pass_counts(1.0, boot, st)
            @test (c1, c2) == (count(>=(1.0), boot), 0)
            @test combine_pass(c1, c2, st) == c1
            @test compute_pvalue(3, 100, st) ≈ 3 / 100
            @test compute_pvalue(0, 100, st) ≈ 1 / 101
        end
        @test_throws ArgumentError compute_pvalue(3, 100, "bogus")
    end

    @testset "map_locus end to end: small switches z/t and adds SEs" begin
        rng = MersenneTwister(11)
        G, per, nv = 14, 30, 3
        didx = repeat(1:G, inner = per); n = length(didx)
        donor = string.("d", didx)
        geno = Float64.(rand(rng, 0:2, G, nv)[didx, :])
        ctx = randn(rng, n)
        μ = exp.(0.3 .+ 0.15 .* geno[:, 1] .+ 0.1 .* ctx .* geno[:, 1] .+ (0.2 .* randn(rng, G))[didx])
        y = Float64[rand(rng, Poisson(m)) for m in μ]
        meta = DataFrame(C = ctx)
        cmss = (G / (G - 1)) / (n / (n - 1))

        # ---- main effect (shared null), 1 df ------------------------------
        run(small) = map_locus(@formula(0 ~ 1 + G); pheno = y, geno = geno, meta = meta,
                               groups = donor, termtest = "G", betas = :all, small = small)
        s0 = get_summary(run(false)); s1 = get_summary(run(true))
        @test get_stattype(run(false)) == "z" && get_stattype(run(true)) == "t"
        @test "z" in names(s0) && "t" in names(s1) && !("t" in names(s0))
        @test !("beta" in names(s0)) && !("se" in names(s0))   # no one-step outputs
        @test s1.p ≈ 2 .* ccdf.(TDist(G - 1), abs.(s1.t))
        @test all(s1.p .>= s0.p)
        @test all(isfinite, s0.se_wald_G) && all(s0.se_wald_G .> 0)
        @test !("se_wald_(Intercept)" in names(s0))   # SEs for genotype terms only
        @test s1.se_wald_G ≈ s0.se_wald_G .* sqrt(cmss)
        @test s0.G ≈ s1.G                       # unrestricted estimates unaffected

        # ---- single-context interaction (per-variant null), 1 df -----------
        runi(small; kw...) = map_locus(@formula(0 ~ 1 + G + C + G & C); pheno = y, geno = geno,
                                meta = meta, groups = donor, termtest = "G & C",
                                betas = :all, small = small, kw...)
        i0 = get_summary(runi(false)); i1 = get_summary(runi(true))
        @test !("beta" in names(i0)) && !("se" in names(i1))
        @test all(isfinite, i1[!, "se_wald_G & C"])

        # ---- joint (2 df) test: χ² vs F, no single beta / se ----
        runj(small; kw...) = map_locus(@formula(0 ~ 1 + G + C + G & C); pheno = y, geno = geno,
                                meta = meta, groups = donor, termtest = ["G", "G & C"],
                                betas = :none, small = small, kw...)
        j0 = get_summary(runj(false)); j1 = get_summary(runj(true))
        @test !("beta" in names(j0))
        # default: our own Hotelling F (η = G-1) for joint tests, with and without `small`
        j0n = get_summary(runj(false; hotelling = false)); j1n = get_summary(runj(true; hotelling = false))
        @test "F" in names(j0) && !("χ²" in names(j0)) && "F" in names(j1)
        χ²0 = j0n[!, "χ²"]; χ²1 = j1n.F .* 2 ./ (n / (n - 1))
        @test j0.F ≈ χ²0 .* (G - 2) ./ (G * 2)
        @test j1.F ≈ χ²1 .* (G - 2) ./ ((G - 1) * 2)
        @test j0.F ≈ j1.F && j0.p ≈ j1.p                    # joint tests: --small makes no difference
        @test j0.p ≈ ccdf.(FDist(2, G - 2), j0.F) && j1.p ≈ ccdf.(FDist(2, G - 2), j1.F)
        # opt-out restores the plain statistics and references
        @test j0n.p ≈ ccdf.(Chisq(2), χ²0)
        @test j1n.p ≈ ccdf.(FDist(2, G - 1), j1n.F)
        # univariate tests keep their references regardless of the flag
        @test i0.p ≈ get_summary(runi(false; hotelling = false)).p
    end

    @testset "map_locus: p_<context> equals the single-context test" begin
        rng = MersenneTwister(21)
        G, per, nv = 20, 40, 2
        didx = repeat(1:G, inner = per); n = length(didx)
        donor = string.("d", didx)
        geno = Float64.(rand(rng, 0:2, G, nv)[didx, :])
        c1 = randn(rng, n); c2 = 0.8 .* c1 .+ 0.6 .* randn(rng, n); c3 = randn(rng, n)
        μ = exp.(0.2 .+ 0.1 .* geno[:, 1] .+ 0.15 .* c1 .* geno[:, 1] .+ (0.2 .* randn(rng, G))[didx])
        y = Float64[rand(rng, Poisson(m)) for m in μ]
        meta = DataFrame(C1 = c1, C2 = c2, C3 = c3)
        run(f, t; kw...) = get_summary(map_locus(f; pheno = y, geno = geno, meta = meta,
                                       groups = donor, termtest = t, betas = :none, kw...))
        full = @formula(0 ~ 1 + G + C1 + C2 + C3 + G & C1 + G & C2 + G & C3)
        for small in (false, true)
            joint = run(full, ["G & C1", "G & C2", "G & C3"]; small = small)
            s1 = run(@formula(0 ~ 1 + G + C1 + C2 + C3 + G & C1), "G & C1"; small = small)
            s2 = run(@formula(0 ~ 1 + G + C1 + C2 + C3 + G & C2), "G & C2"; small = small)
            s3 = run(@formula(0 ~ 1 + G + C1 + C2 + C3 + G & C3), "G & C3"; small = small)
            @test joint.p_C1 ≈ s1.p rtol = 1e-5
            @test joint.p_C2 ≈ s2.p rtol = 1e-5
            @test joint.p_C3 ≈ s3.p rtol = 1e-5
        end
    end

    @testset "bootstrap: p_boot_<context> equals the single-context bootstrap" begin
        rng = MersenneTwister(22)
        G, per, nv = 20, 40, 2
        didx = repeat(1:G, inner = per); n = length(didx)
        donor = string.("d", didx)
        geno = Float64.(rand(rng, 0:2, G, nv)[didx, :])
        c1 = randn(rng, n); c2 = 0.8 .* c1 .+ 0.6 .* randn(rng, n)
        μ = exp.(0.2 .+ 0.1 .* geno[:, 1] .+ 0.1 .* c1 .* geno[:, 1] .+ (0.2 .* randn(rng, G))[didx])
        y = Float64[rand(rng, Poisson(m)) for m in μ]
        meta = DataFrame(C1 = c1, C2 = c2)
        run(f, t; kw...) = get_summary(map_locus(f; pheno = y, geno = geno, meta = meta, groups = donor,
                                       termtest = t, betas = :none, boot = true, B = [200, 200, 1600], kw...))
        full = @formula(0 ~ 1 + G + C1 + C2 + G & C1 + G & C2)
        both = ["G & C1", "G & C2"]
        for small in (false, true)
            joint = run(full, both; small = small)      # fails for every variant if the WildBootTests self-check errors
            @test nrow(joint) == nv
            s1 = run(@formula(0 ~ 1 + G + C1 + C2 + G & C1), "G & C1"; small = small)
            s2 = run(@formula(0 ~ 1 + G + C1 + C2 + G & C2), "G & C2"; small = small)
            @test joint.p_boot_C1 ≈ s1.p_boot
            @test joint.p_boot_C2 ≈ s2.p_boot
            @test joint.p_C1 ≈ s1.p rtol = 1e-5
            # the joint bootstrap is not affected by the per-context ones
            @test joint.p_boot == run(full, both; small = small, percontext = false).p_boot
            @test !any(contains("approx"), names(joint))
        end
        @test !("p_boot_C1" in names(run(full, both; boot = false)))
    end

    # Private TBRU regression test: local-only
    let f = joinpath(@__DIR__, "tbru_mini_tests.jl")
        isfile(f) && include(f)
    end

end
