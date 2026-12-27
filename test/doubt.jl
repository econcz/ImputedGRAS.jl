# Version 2.1: doubt, reports="bounded", the message about subtotals that do not
# fit, and intervals of the cells cut at the known sign.
# cases3.csv is shared by all ports: inputs and results of 71 calls made with
# the R package, one value per line (k: earlier table, i: row, j: column).
# The functions saved_cases, near and step4 are those of reconcile.jl.

const DOUBT = saved_cases("cases3.csv")

# The numbers of the subtotals in the note with this text, 0 without a note. A
# note has to name a subtotal: there is no subtotal 0.
function named(f, text)
    for note in filter(contains(text), f.reconcile.notes)
        k = match(r"(?:for subtotal |above 50%\): )([1-9][0-9, ]*)", note)[1]
        return parse.(Int, split(k, ','))
    end
    [0]
end
far(f) = named(f, "disagree more than the standard errors allow")
doubtful(f) = named(f, "doubtful subtotals")

same(f, g) = all(isequal(getfield(f, name), getfield(g, name))
                 for name in (:x, :se, :lower, :upper))

# A 4 x 4 table of 100, one earlier table, and the sum of a block of 2 x 2 cells
# reported once or several times with the standard error se
function hand(value, se=4; options...)
    A, b, block = fill(100.0, 4, 4), fill(400.0, 4), zeros(4, 4)
    P = [1, -1, 1, -1]*[1 -1 -1 1] .+ [1, 1, -1, -1]*[1 1 -1 -1]
    block[1:2, 1:2] .= 1
    igras(; b_row=b, b_col=b, ival=A, history=[A .+ 6 .* P],
          sub=repeat(vec(block)', length(value)), b_sub=[value...],
          se_sub=se isa Number ? se : [se...], options...)
end

@testset "saved cases of version 2.1" begin
    @test length(DOUBT) == 71
    for (case, (args, out)) in DOUBT
        f = igras(; args...)
        for (name, v) in out
            part = split(name, '_'; limit=2)
            w = name == "seed" ? f.x_seed :
                name in ("x", "se", "lower", "upper") ?
                    getfield(f, Symbol(name)) :
                name == "note_far" ? far(f) :
                name == "note_doubtful" ? doubtful(f) :
                length(part) == 2 ?
                    getfield(f.reconcile, Symbol(part[1]))[Symbol(part[2])] :
                    getfield(f.reconcile, Symbol(name))
            ok = startswith(name, "note_") ? w == vec(v) :
                 near(w, v, name in ("x", "seed") ? 1e-9 : 1e-6)
            ok || @error "saved case differs" case name
            @test ok
        end
    end
end

@testset "doubt is the average of its explanations" begin
    # The variances of the sum, before the subtotal is used: that of the weights
    # from a precise report, that of the errors from a useless one
    z = hand(401, 1; reports="gls").reconcile.subtotals.estimate[1] - 400
    g = z/(1 - z)
    wide = hand(401, 1e7).reconcile.subtotals.se[1]^2
    function by_hand(value, se, share)
        n, d = length(value), value .- 400
        jump = 99*(g + n/sum(1 ./ se.^2))
        # Table and report of the same sum are never both wrong.
        flags = [[f...] for f in Iterators.product(fill(0:1, n + 1)...)
                 if f[n+1] == 0 || iszero(sum(f[1:n]))]
        p = [fill(share[1], n); share[2]]
        log_w, mean, var = (zeros(length(flags)) for _ in 1:3)
        for (i, f) in enumerate(flags)
            v, more = se.^2 .+ jump .* f[1:n], jump*f[n+1]
            S = fill(g + more, n, n) + Diagonal(v)
            K = (g + more) .* vec(sum(inv(S); dims=1))
            log_w[i] = sum(log, ifelse.(f .== 1, p, 1 .- p)) -
                       (logdet(S) + d'*(S \ d))/2
            mean[i] = K'd
            var[i] = (1 - sum(K))^2*(wide + more) + sum(K.^2 .* v)
        end
        w = exp.(log_w .- maximum(log_w))
        w ./= sum(w)
        sum(w .* flags), w'mean, w'*(var .+ mean.^2) - (w'mean)^2
    end
    for value in (410, 420, 430, 440, 460, 500, (430, 430), (440, 440),
                  (440, 400), (440, 360), (420, 430, 460))
        n = length(value)
        for se in (4, 1, (2, 5, 9)[1:n])
            old = hand(value, se).reconcile.subtotals
            for share in ((.02, .02), (.2, .2), (.05, .3))
                p, mean, var = by_hand([value...], ones(n) .* se, share)
                f = hand(value, se; doubt=share).reconcile.subtotals
                # The table is that of the choice, only the errors change.
                ok = f.estimate == old.estimate &&
                     near(f.se, sqrt.(var .+
                                      (400 + mean .- old.estimate).^2)) &&
                     near(f.p_report, p[1:n]) &&
                     near(f.p_table, fill(p[n+1], n))
                ok || @error "not the average" value se share
                @test ok
            end
        end
    end
end

@testset "doubt changes only the standard errors" begin
    a = DOUBT["gross"].args
    f, g = igras(; a...), igras(; a..., doubt=false)
    @test f.x == g.x && g.reconcile.doubt === nothing
    @test f.reconcile.doubt == (.02, .02)
    @test !haskey(g.reconcile.subtotals, :p_report)
    for name in (:estimate, :change, :weight)
        @test f.reconcile.subtotals[name] == g.reconcile.subtotals[name]
    end
    # true, one share and two shares
    for doubt in (true, .02, (.02, .02), [.02], [.02, .02])
        @test same(igras(; a..., doubt), f)
    end
    for doubt in (nothing, 0, (0, 0))
        @test same(igras(; a..., doubt), g)
    end
end

@testset "a prior share of zero rules an explanation out" begin
    q = hand(500; doubt=(.05, 0)).reconcile.subtotals
    @test q.p_table == [0] && q.p_report[1] > .99
    q = hand(500; doubt=(0, .05)).reconcile.subtotals
    @test q.p_report == [0] && q.p_table[1] > .99
    # Both zero: the option is off.
    f, g = hand(500; doubt=(0, 0)), hand(500)
    @test same(f, g)
    @test string(f.reconcile) == string(g.reconcile)
    @test keys(f.reconcile.subtotals) == keys(g.reconcile.subtotals)
end

@testset "wrong values of doubt and reports" begin
    a = DOUBT["usual"].args
    for v in (NaN, "yes", "0.02", [true, false], -.1, .51, (.1, .1, .1), [],
              (a=.1,), (.1, nothing), Inf, 1im, missing, [.1 .1; .1 .1])
        @test_throws("doubt must be true, false, or one or two numbers from " *
                     "0 to 0.5", igras(; a..., doubt=v))
    end
    @test_throws("reports must be \"huber\", \"gls\" or \"bounded\"",
                 igras(; a..., reports="best"))
    @test_throws("more than 10 subtotals report the same sum",
                 hand(fill(410, 11); doubt=true))
    @test hand(fill(410, 10); doubt=true) isa IGRASResult
    # ... also beside the reports of other sums
    k = [fill(1, 11); 2; 3]
    @test_throws("more than 10 subtotals report the same sum",
                 igras(; a..., sub=a.sub[k, :], b_sub=a.b_sub[k],
                       se_sub=a.se_sub[k], doubt=true))
    # The largest share that is allowed
    @test hand(410; doubt=.5).reconcile.doubt == (.5, .5)
    # Without an uncertain subtotal there is nothing to doubt.
    for case in ("no_subtotal", "only_exact")
        f = igras(; DOUBT[case].args..., doubt=(.05, 0)).reconcile
        @test any(contains("nothing was changed"), f.notes)
        @test f.doubt == (.05, 0)
    end
end

@testset "bounded weights solve their problem" begin
    # The force of a subtotal is at most min(1.345, 1.96 s sqrt(h))/s, where h
    # is its own element of the inverse of all variances.
    B, smaller = IG._Sums(5, 4), 0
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
        G = L*sum(p.times(permutedims(L)) for p in parts)
        limit = min.(1.345, 1.96 .* s .* sqrt.(diag(inv(G + Diagonal(s.^2)))))
        smaller += count(<(1.344), limit)
        f = step4(z, cov, .1, L, b, s; reports="bounded")
        r = (b .- L*f.x) ./ s
        pull = L'*(clamp.(r, -limit, limit) ./ s)
        @test near(f.x, z .+ sum(p.times(pull) for p in parts), 1e-7)
        @test near(s.^2 ./ f.s1, min.(1, limit ./ abs.(r)), 1e-7)
    end
    @test smaller > 40
end

@testset "the message comes at its limit" begin
    # One subtotal: the limit is d^2/(g + s^2) = 3.84.
    z = hand(401, 1; reports="gls").reconcile.subtotals.estimate[1] - 400
    g = z/(1 - z)
    edge = sqrt(3.84*(g + 16))
    @test far(hand(400 + .999*edge)) == [0]
    @test far(hand(400 + 1.001*edge)) == [1]
    @test far(hand(400 - 1.001*edge)) == [1]
    for reports in ("huber", "gls", "bounded")
        @test far(hand((400, 480); reports)) == [2]
    end
    # An exact subtotal counts, too.
    @test far(hand(400 + 1.001*sqrt(3.84*g), 0)) == [1]
end

@testset "intervals of the cells do not cross a known sign" begin
    # A table that changed a lot since the earlier one has wide intervals.
    x = [20 90 -40; 10 -45 100; -4 12 15]
    change = [.4 1.6 1.5; 1.9 .5 .7; 1.8 .6 1.7]
    a = (b_row=1.1 .* vec(sum(x; dims=2)), b_col=1.1 .* vec(sum(x; dims=1)),
         ival=x, history=[change .* x], level=.9)
    f = igras(; a...)
    wide, up = 1.6448536269514727 .* f.se, f.x .> 0
    @test any(up .& (f.x .< wide)) && any(.!up .& (-f.x .< wide))
    @test any(abs.(f.x) .> wide)
    @test near(f.lower, max.(f.x .- wide, ifelse.(up, 0, -Inf)), 1e-12)
    @test near(f.upper, min.(f.x .+ wide, ifelse.(up, Inf, 0)), 1e-12)
    # Totals and subtotals can be of either sign.
    q = f.reconcile.rows
    @test near(q.upper .- q.estimate, q.estimate .- q.lower, 1e-12)
    # The bounds of the user hold as well (row by row, a pair per cell).
    lo, hi = f.x .- .5 .* wide, f.x .+ .7 .* wide
    g = igras(; a..., bounds=[vec(permutedims(lo)) vec(permutedims(hi))])
    @test near(g.x, f.x)
    @test near(g.lower, max.(f.lower, lo)) && near(g.upper, min.(f.upper, hi))
end

@testset "the printed text shows the doubt" begin
    text(f) = split(sprint(show, MIME"text/plain"(), f.reconcile), '\n')
    now = text(hand(440; doubt=true))
    @test now[4] == "Doubt: prior shares 0.02, 0.02; largest probability of " *
                    "a wrong report 0.485, of a wrong sum of the table 0.485"
    @test any(contains("doubtful subtotals"), now)
    @test !any(contains("Doubt"), text(hand(440)))
end
