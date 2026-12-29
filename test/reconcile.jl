# Version 2.0: older totals, uncertain totals, subtotals, standard errors.
# reconciliation.csv contains the inputs and results of 28 calls made with
# the R package, one value per line (k: earlier table, i: row, j: column).
using LinearAlgebra, Random

const IG = ImputedGRAS

const FLAGS = Dict("gls" => (reports="gls",),
                   "bounded" => (reports="bounded",),
                   "rescale" => (conflict="rescale",),
                   "no_impute" => (impute=false,),
                   "exact_diagonal" => (zero_diagonal="exact",),
                   "tmpinvi_r1_alpha1" => (r=1, alpha=1))

function saved_cases(file)
    table(z) = (m = fill(NaN, maximum(t -> t.i, z), maximum(t -> t.j, z));
                foreach(t -> m[t.i, t.j] = t.v, z); m)
    lines = Dict{String,Dict{String,Vector{Any}}}()
    for line in Iterators.drop(eachline(joinpath(@__DIR__, file)), 1)
        case, name, k, i, j, v = split(line, ',')
        z = get!(get!(lines, case, Dict{String,Vector{Any}}()), name, [])
        push!(z, (k=parse(Int, k), i=parse(Int, i), j=parse(Int, j),
                  v=parse(Float64, v)))
    end
    saved = Dict{String,Any}()
    for (case, names) in lines
        args = (gras_tolerance=1e-12, gras_iterations=20000)
        out = Dict{String,Matrix{Float64}}()
        for (name, z) in names
            if startswith(name, "out_") || startswith(name, "note_")
                out[chopprefix(name, "out_")] = table(z)
            elseif haskey(FLAGS, name)
                args = (; args..., FLAGS[name]...)
            else
                v = name == "history" ?
                        [table(filter(t -> t.k == k, z))
                         for k in 1:maximum(t -> t.k, z)] :
                    name == "level" || length(z) == 1 && name == "doubt" ?
                        z[1].v :
                    name in ("ival", "sub", "bounds") ? table(z) :
                    vec(table(z))
                args = (; args..., Symbol(name) => v)
            end
        end
        saved[case] = (; args, out)
    end
    saved
end
const SAVED = saved_cases("reconciliation.csv")

function near(a, b, tol=1e-9, size=1e-3)
    a, b = vec(collect(a)), vec(collect(b))
    isnan.(a) == isnan.(b) || return false
    k = .!isnan.(b)
    maximum(abs, (a .- b)[k]; init=0.0) <=
        tol*max(maximum(abs, b[k]; init=0.0), size)
end

@testset "saved cases of version 2.0" begin
    @test length(SAVED) == 28
    for (case, (args, out)) in SAVED
        f = igras(; args...)
        if startswith(case, "version1")
            @test f.reconcile === f.se === f.lower === f.upper === nothing
        else
            @test f.reconcile isa Reconciliation
            @test iszero.(f.x) == iszero.(out["x"])
        end
        for (name, v) in out
            part = split(name, '_')
            w = name == "seed" ? f.x_seed :
                name in ("x", "se", "lower", "upper") ?
                    getfield(f, Symbol(name)) :
                length(part) == 2 ?
                    getfield(f.reconcile, Symbol(part[1]))[Symbol(part[2])] :
                    getfield(f.reconcile, Symbol(name))
            ok = near(w, v, name in ("x", "seed", "se", "lower", "upper") ?
                            1e-9 : 1e-8)
            ok || @error "saved case differs" case name
            @test ok
        end
    end
end

@testset "calls of version 1.0" begin
    a = SAVED["version1_tmpinvi"].args
    f, g = igras(; a...), igras(; a..., reports="gls", level=.5, doubt=true)
    @test f.x == g.x && g.reconcile === nothing
    @test propertynames(summary(g)) == (:seed, :gras)
end

@testset "rounding noise of the first stage" begin
    # Before, its sign decided whether this call was solved.
    a = SAVED["version1_rounding_noise"].args
    f = igras(; a...)
    @test iszero.(f.x_seed) == iszero.(f.x) == iszero.(a.ival)
end

@testset "signs, zeros and exact information" begin
    for case in ("negative_cells", "empty_lines", "zero_diagonal",
                 "cell_limit")
        f = igras(; SAVED[case].args...)
        @test sign.(f.x) == sign.(f.x_seed)
    end
    a = SAVED["exact_subtotals"].args
    f = igras(; a...)
    @test near(sum(f.x; dims=2), a.b_row, 1e-10)
    @test near(sum(f.x; dims=1), a.b_col, 1e-10)
    @test near(a.sub*vec(permutedims(f.x)), a.b_sub, 1e-10)
    a, more = SAVED["exact_totals"].args, SAVED["user_bounds"].args
    f = igras(; a..., more.b_sub, more.se_sub, more.sub)
    @test near(sum(f.x; dims=2), a.b_row, 1e-10)
    @test all(iszero, f.reconcile.rows.se)
end

@testset "order of lines and units" begin
    a = SAVED["gross_error_huber"].args
    f, p, q = igras(; a...), [3, 1, 4, 2], [5, 2, 1, 4, 3]
    cells = permutedims(reshape(1:20, 5, 4))[p, q]
    g = igras(; a..., ival=a.ival[p, q], history=[x[p, q] for x in a.history],
              b_row=a.b_row[p], se_row=a.se_row[p], a_row=a.a_row[p],
              b_col=a.b_col[q], se_col=a.se_col[q], a_col=a.a_col[q],
              sub=a.sub[:, vec(permutedims(cells))])
    @test near(g.x, f.x[p, q]) && near(g.se, f.se[p, q])
    larger = (; (n => 1000 .* a[n] for n in (:ival, :b_row, :b_col, :se_row,
                 :se_col, :a_row, :a_col, :b_sub, :se_sub, :history))...)
    g = igras(; a..., larger...)
    @test near(g.x ./ 1000, f.x) && near(g.se ./ 1000, f.se)
end

# Step 4 alone, for the errors phi*w of the update.
function step4(y, cov, phi, L, b, s; lo=fill(-Inf, 20), hi=fill(Inf, 20),
               reports="gls")
    om, miss = phi .* abs.(y), 1e-15 .* IG._of(IG._Sums(5, 4), abs.(y))
    IG._subtotals(y, cov.totals.line .+ cov.update(om).line,
                  cov.errors(om, miss), L, b, s, lo, hi, reports,
                  fill(1e-12, 20), fill(1e-6, 20), abs.(b) .+ L*abs.(y))
end

@testset "information never increases a standard error" begin
    # Only if the standard errors use the variance law of the weights.
    rng, B = Xoshiro(4), IG._Sums(5, 4)
    for _ in 1:20
        z = randexp(rng, 20) .* rand(rng, [1, 1, 1, -1], 20)
        b = IG._of(B, z) .+ .05 .* randn(rng, 9)
        total = IG._totals(z, b, fill(.05, 9), [.01, .02], .1, "error",
                           1e-10, B)
        t = total.estimate
        y = vec(IG._update(reshape(z, 5, 4), t[1:5], t[6:9], 1e-12, 20000))
        cov = IG._covariance(abs.(y), total, B)
        parts = (cov.update(.1 .* abs.(y)), cov.totals)
        L = 1.0 .* (rand(rng, 3, 20) .< .3)
        L[:, 1] .= 1
        se = map(0:3) do m
            M = L[1:m, :]
            now = step4(y, cov, .1, M, M*y .+ .1 .* randn(rng, m), fill(.1, m))
            IG._standard_errors(IG._sources(parts, M), M, now.K, now.s1, B,
                                now.exact)
        end
        @test all(all(se[m+1].cell .<= se[m].cell .+ 1e-9) &&
                  all(se[m+1].line .<= se[m].line .+ 1e-9) for m in 1:3)
    end
end

@testset "huber weights solve their problem" begin
    # A subtotal in the distance r from the table pulls with the force r/s^2,
    # but at most 1.345/s. The table must follow from these forces, also if
    # precise subtotals contradict each other.
    B = IG._Sums(5, 4)
    for k in 1:40
        rng = Xoshiro(k)
        z = randexp(rng, 20)
        total = IG._totals(z, IG._of(B, z), fill(.05, 9), [.01, .02], .1,
                           "error", 1e-10, B)
        cov = IG._covariance(z, total, B)
        parts = (cov.update(.1 .* z), cov.totals)
        L = 1.0 .* (rand(rng, 8, 20) .< .4)
        b = L*z .* rand(rng, [.5, 1, 1.02, 1.6], 8)
        s = exp10.(-1 .- 2 .* rand(rng, 8)) .* (L*z)
        f = step4(z, cov, .1, L, b, s; reports="huber")
        r = (b .- L*f.x) ./ s
        pull = L'*(clamp.(r, -1.345, 1.345) ./ s)
        @test near(f.x, z .+ sum(p.times(pull) for p in parts), 1e-7)
        @test near(s.^2 ./ f.s1, 1.345 ./ max.(abs.(r), 1.345), 1e-7)
        @test f.rounds > 1 || all(abs.(r) .< 1.346)
    end
end

@testset "limits give the nearest point" begin
    B, L, tau2, none = IG._Sums(5, 4), zeros(0, 20), [.01, .02], Float64[]
    unit = 1.0 .* ((1:20) .== (1:20)')
    local z
    for k in 1:30
        rng = Xoshiro(k)
        z = randexp(rng, 20) .+ .1
        total = IG._totals(z, IG._of(B, z), fill(.05, 9), tau2, .1, "error",
                           1e-10, B)
        cov = IG._covariance(z, total, B)
        V = cov.update(.1 .* z).times(unit) .+ cov.totals.times(unit)
        lo = z .- .1 .* randexp(rng, 20) .+ .05
        hi = z .+ .1 .* randexp(rng, 20) .+ .05
        x = step4(z, cov, .1, L, none, none; lo, hi).x
        @test all(lo .- 1e-9 .<= x .<= hi .+ 1e-9)
        # x = z + V nu: nu > 0 at lower, < 0 at upper limits, 0 elsewhere
        nu = V \ (x .- z)
        low, high = x .<= lo .+ 1e-9, x .>= hi .- 1e-9
        @test any(low .| high)
        @test maximum(abs, nu[.!low .& .!high]; init=0.0) <=
              1e-6*maximum(abs, nu)
        @test all(nu[low] .> 0) && all(nu[high] .< 0)
    end
    # Two cells of a column with an exact total cannot both become larger.
    total = IG._totals(z, IG._of(B, z), zeros(9), tau2, .1, "error", 1e-10, B)
    lo = fill(-Inf, 20)
    lo[1:5] = z[1:5] .+ [1, 1, -.1, -.1, -.1]
    cov = IG._covariance(z, total, B)
    @test_throws "no table meets" step4(z, cov, .1, L, none, none; lo)
end

@testset "wrong inputs of version 2.0" begin
    a = SAVED["gross_error_huber"].args
    for (message, new) in (
            ("subtotals need b_sub", (sub=nothing,)),
            ("at least one earlier table", (history=nothing, r=1, alpha=1)),
            ("inconsistent grand totals", (se_row=0, se_col=0)),
            ("se_sub must not be negative", (se_sub=-1,)),
            ("one row per subtotal", (sub=a.sub[:, 2:end],)),
            ("level must be a number between 0 and 1", (level=95,)),
            ("level must be a number between 0 and 1", (level=(.9, .95),)),
            ("history[1] must be a complete",
             (history=[a.history[1][2:end, :]],)),
            ("TMPinvi is not used here", (alpha=1,)),
            ("a_col must hold 5 finite numbers", (a_col=nothing,)),
            ("cannot be updated to the older", (a_row=1.01 .* a.a_row,)),
            ("must have the same sign", (b_row=-a.b_row, b_col=-a.b_col)),
            ("must be complete", (impute=false,)),
            ("bounds contradict the sign", (bounds=(nothing, 0),)),
            ("update=true needs missing cells",
             (ival=a.history[3], a_row=nothing, a_col=nothing, update=true)),
            ("reports must be", (reports="student",)),
            ("conflict must be", (conflict="ignore",)))
        @test_throws message igras(; a..., new...)
        @test_throws IGRASError igras(; a..., new...)
    end
    # Also in a call of version 1.0
    @test_throws("level must be a number between 0 and 1",
                 igras(; b_row=[1, 1], b_col=[1, 1], ival=ones(2, 2),
                       impute=false, level=1.5))
end

@testset "older totals and determined cells" begin
    a = SAVED["noisy_totals"].args
    a_row, a_col = vec(sum(a.ival; dims=2)), vec(sum(a.ival; dims=1))
    @test igras(; a...).x == igras(; a..., a_row, a_col).x
    @test_throws "its sums differ" igras(; a..., a_row=1.1 .* a_row, a_col)
    # A cell that is given by a total takes its sign from the total.
    history = SAVED["missing_cells"].args.history
    A = copy(history[3])
    A[2, 3] *= -1
    r, c = vec(sum(A; dims=2)), vec(sum(A; dims=1))
    ival = Matrix{Union{Missing,Float64}}(A)
    ival[2, 3] = missing
    f = igras(; b_row=r, b_col=c, ival, a_row=r, a_col=c, history)
    @test near(f.x_seed, A, 1e-10)
end

@testset "small errors beside large cells" begin
    a = SAVED["rounded_totals"].args
    q = igras(; a...).reconcile
    @test all(v -> all(.2 .< v.se .< .3), (q.rows, q.cols, q.subtotals))
    # Exact totals have no error; the first two subtotals determine each other.
    q = igras(; a..., se_row=nothing, se_col=nothing).reconcile
    @test all(iszero, q.rows.se) && all(iszero, q.cols.se)
    @test near(q.subtotals.se, .29 ./ sqrt.([2, 2, 1]), 1e-5)
end

@testset "earlier tables without error" begin
    q = igras(; SAVED["exact_history"].args...).reconcile
    @test q.a == q.b == 0
    @test any(contains("phi was set to its lower limit"), q.notes)
end

@testset "contradictions of exact information" begin
    a = SAVED["exact_subtotals"].args
    sub, b_sub = copy(a.sub), copy(a.b_sub)
    sub[2, :] = 1:20 .> 15
    b_sub[2] = 1.1*a.b_row[4]
    message = "exact subtotal 2 contradicts the totals or the other exact " *
              "subtotals"
    @test_throws message igras(; a..., sub, b_sub)
    line(x...) = reshape(collect(Float64, x), 3, 1)
    @test_throws IG._NO_TABLE igras(;
        b_row=[10, 20, 30], b_col=[61], se_col=1, ival=line(9, 21, 29),
        history=[line(8, 20, 30)], bounds=[NaN 5; NaN NaN; NaN NaN])
end

@testset "printed reconciliation" begin
    f = igras(; SAVED["one_earlier_table"].args...)
    text = sprint(show, MIME"text/plain"(), f)
    @test occursin("Learned from 1 earlier update:", text)
    @test occursin("instead of 3", text)
    @test summary(f).reconcile === f.reconcile
    # The same text in all packages.
    f = igras(; SAVED["gross_error_huber"].args...)
    @test split(sprint(show, MIME"text/plain"(), f), '\n')[1:4] == [
        "iGRAS: older table completed with an earlier table",
        "Totals: reconciled, largest change 0.748 stated standard errors",
        "Subtotals: 3 (huber), largest change 13.3 stated standard errors, " *
        "smallest weight 0.101",
        "Learned from 3 earlier updates: tau 0.0602, 0.0147; phi 0.125; " *
        "variance 0.0796|x| + 0.00529 x^2"]
end
