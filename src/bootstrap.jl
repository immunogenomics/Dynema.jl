
"""
    scorebootstrap(R, r; resp, scores, betas, A, clustid, small = false, rng, ptype, B)

Adaptive score bootstrapping via `WildBootTests.wildboottest`. WildBootTests
is an *optional* dependency: the real method lives in the
DynemaWildBootTestsExt extension, loaded automatically when the WildBootTests
package is installed and loaded alongside Dynema. This stub errors with
install instructions otherwise.
"""
function scorebootstrap(R, r; kwargs...)
    error("Score bootstrapping (boot = true) needs the optional WildBootTests package. " *
          "Install and load it with:\n" *
          "    using Pkg; Pkg.add(\"WildBootTests\"); using WildBootTests\n" *
          "alongside `using Dynema` (the dynema-map CLI does this automatically when --boot is used).")
end


"""
    percontext_bootstrap!(res, pcnames, R, r; scores, betas, A, rng, kwargs...)

Adds one `p_boot_<context>` column per tested term to `res`: the score bootstrap
of the *marginal* 1-df test behind `p_<context>` (see [`crve_percomponent`](@ref)),
i.e. of the model with all null terms plus that term only. The null fit is shared
with the joint test, so the other tested terms are simply dropped from the scores
and the information matrix; no model is refit. Every context starts from the same
`rng` state as the joint bootstrap, so the result equals a separate `map_locus`
run with only that interaction in the formula. `rng` itself is not advanced.
"""
function percontext_bootstrap!(res, pcnames, R::AbstractMatrix, r::AbstractVector;
                               scores::AbstractMatrix, betas::AbstractVector,
                               A::AbstractMatrix, rng, kwargs...)
    for (k, nm) in enumerate(pcnames)
        keep, Rk, Ak = _marginal_model(R, A, k)
        pboot, _ = scorebootstrap(Rk, r[k:k]; scores = scores[:, keep], betas = betas[keep],
                                  A = Ak, rng = deepcopy(rng), kwargs...)
        res[!, _pboot_name(nm)] = [pboot]
    end
    return res
end

# "p_<context>" -> "p_boot_<context>"
_pboot_name(pcname::AbstractString) = "p_boot_" * chopprefix(pcname, "p_")
