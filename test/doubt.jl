# Version 2.1: doubt, reports="bounded", the message about subtotals that do not
# fit, and intervals of the cells cut at the known sign.
# cases3.csv is shared by all ports: inputs and results of 108 calls made with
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
approximate(f) = any(contains("too many subtotals depend on each other"),
                     f.reconcile.notes)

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

# Two sums of four cells whose errors do not depend on each other. u: unit of
# all figures, k: the subtotals that are used.
function two(b, u=1, se=4; k=1:2)
    A, total, sub = fill(100.0, 4, 4), fill(400.0*u, 4), zeros(2, 16)
    old = copy(A)
    old[1:2, 1:2] = [108 92; 92 108]
    sub[1, [1, 2, 5, 6]] .= 1
    sub[2, [2, 3, 6, 7]] .= 1
    igras(; b_row=total, b_col=total, ival=A .* u, history=[old .* u],
          sub=sub[k, :], b_sub=([b, 403] .* u)[k], se_sub=([se, 4] .* u)[k],
          doubt=true).reconcile.subtotals
end

@testset "saved cases of version 2.1" begin
    @test length(DOUBT) == 108
    for (case, (args, out)) in DOUBT
        f = igras(; args...)
        for (name, v) in out
            part = split(name, '_'; limit=2)
            w = name == "seed" ? f.x_seed :
                name in ("x", "se", "lower", "upper") ?
                    getfield(f, Symbol(name)) :
                name == "note_far" ? far(f) :
                name == "note_doubtful" ? doubtful(f) :
                name == "note_approximate" ? [approximate(f)] :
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
        # Variances of the errors of wrong figures: usually a difference of ten
        # standard errors, beyond that the whole distance
        h = n/sum(1 ./ se.^2)
        far = max.(0, d.^2 .- 100 .* (g .+ se.^2))
        wrong, jump = 99*(g + h) .+ far, 99*(g + h) + maximum(far)
        # Prior odds. Reports that are more than ten times less precise than the
        # table say little about it.
        odds = [fill(share[1]/(1 - share[1]), n);
                share[2]/(1 - share[2])*min(1, 10*sqrt(g/h))^4]
        # Table and report of the same sum are never both wrong.
        flags = [[f...] for f in Iterators.product(fill(0:1, n + 1)...)
                 if f[n+1] == 0 || iszero(sum(f[1:n]))]
        log_w, mean, var = (zeros(length(flags)) for _ in 1:3)
        for (i, f) in enumerate(flags)
            v, more = se.^2 .+ wrong .* f[1:n], jump*f[n+1]
            S = fill(g + more, n, n) + Diagonal(v)
            K = (g + more) .* vec(sum(inv(S); dims=1))
            log_w[i] = f'log.(odds) - (logdet(S) + d'*(S \ d))/2
            mean[i] = K'd
            var[i] = (1 - sum(K))^2*(wide + more) + sum(K.^2 .* v)
        end
        w = exp.(log_w .- maximum(log_w))
        w ./= sum(w)
        sum(w .* flags), w'mean, w'*(var .+ mean.^2) - (w'mean)^2
    end
    for value in (410, 420, 430, 440, 460, 500, (430, 430), (440, 440),
                  (440, 400), (440, 360), (700, 1000), (420, 430, 460), 1e4,
                  (4e5, 403), (403, 4e4, 398))
        n = length(value)
        for se in (4, 1, (2, 5, 9)[1:n], 150, 1e3, (1e5, 4, 2)[1:n],
                   (100, 1, 1)[1:n])
            old = hand(value, se).reconcile.subtotals
            for share in ((.02, .02), (.2, .2), (.05, .3))
                p, mean, var = by_hand([value...], ones(n) .* se, share)
                f = hand(value, se; doubt=share).reconcile.subtotals
                # Every cell keeps 1/10,000 of its size, so the sum is at most
                # 800 - 4*0.01.
                mean = min(400 + mean, 799.96)
                # The table is that of the choice, only the errors change.
                ok = f.estimate == old.estimate &&
                     near(f.se, sqrt.(var .+ (mean .- old.estimate).^2)) &&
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

@testset "a wrong unit does not make other figures doubtful" begin
    for reports in ("huber", "gls", "bounded")
        right = hand(403; reports, doubt=true).reconcile.subtotals
        for unit in (10, 100, 1e3, 1e6, 1e12)
            f = hand((400*unit, 403); reports, doubt=true).reconcile.subtotals
            ok = f.p_report[1] > .97 && f.p_report[2] < .005 &&
                 f.p_table[1] < .005 &&
                 (reports != "huber" || f.se[1] < 1.6*right.se[1])
            ok || @error "a correct figure is doubtful" reports unit
            @test ok
        end
    end
    # Alone it can be the report or the table, and the error has its size.
    for value in (1e4, 1e8, 1e18, 1e92)
        f = hand(value; doubt=true).reconcile.subtotals
        @test near([f.p_report; f.p_table], [.5, .5], 1e-3)
        @test near(f.se ./ value, .5, .05)
    end
    old = fill(100, 3, 3)
    old[1:2, 1:2] = [108 92; 92 108]
    f(b_sub, se_sub; options...) =
        igras(; b_row=fill(300, 3), b_col=fill(300, 3), ival=fill(100, 3, 3),
              history=[old], sub=Matrix(1.0I, 9, 9)[[1, 5], :], b_sub, se_sub,
              options...)
    # So far away that no digit of the other figures is left
    @test_throws("subtotal 1 is too far from the table to be used: check its " *
                 "value and its unit",
                 f([1e16, 104], [1, 0]; reports="gls"))
    @test_throws("doubt: subtotal 1 is too far from the table, check its " *
                 "value and its unit",
                 f([1e140, 104], [2, 0]; doubt=true))
    @test f([1e140, 104], [2, 0]).x[2, 2] ≈ 104
end

@testset "a wrong figure of any size does not reach the others" begin
    alone = two(0; k=2:2)
    # If the table is wrong in the first sum, its cells move to their limits.
    # The second sum is 400 there, and 401.5 with its own report.
    right = [401.5, hypot(alone.se[1], 1.5), alone.p_report[1],
             alone.p_table[1]]
    for u in (1, 1e-6), p in (4, 6, 9, (12:24)..., 40, 60)
        s = two(10.0^p, u)
        ok = near([s.estimate[2]/u, s.se[2]/u, s.p_report[2], s.p_table[2]] ./
                  right, ones(4), 1e-6)
        ok || @error "the wrong figure reaches the other sum" u p
        @test ok
    end
    # A report of a sum that an exact subtotal determines
    A = [10.0 41 17; 23 12 31; 37 29 13]
    old = A .* [1.1 .95 1; .9 1.05 .9; 1 1.1 1.05]
    sub = zeros(3, 9)
    sub[1:2, [1, 2, 4, 5]] .= 1
    sub[3, [2, 3, 5, 6]] .= 1
    function known(b, k)
        s = igras(; b_row=vec(sum(A; dims=2)), b_col=vec(sum(A; dims=1)),
                  ival=old, history=[old], sub=sub[k, :],
                  b_sub=[86, b, 104][k], se_sub=[0, 2, 3][k],
                  doubt=true).reconcile.subtotals
        [s.se[end], s.p_report[end], s.p_table[end]]
    end
    right = known(0, [1, 3])
    for p in (4, 6, 9, (12:20)..., 40, 60)
        ok = near(known(10.0^p, 1:3) ./ right, ones(3), 1e-6)
        ok || @error "the wrong figure reaches the other sum" p
        @test ok
    end
    # Where the numbers would leave the range of the computer, the call stops.
    for (text, b, se) in (
            ("subtotal 1 is too far from the table", 1e115, 4),
            ("the standard error of subtotal 1 is too large for the table",
             440, 1e115))
        @test_throws("doubt: $text, check its value and its unit",
                     two(b, 1e-20, se))
    end
end

@testset "the unit of the figures does not matter" begin
    right = two(440)
    for u in (1e-90, 1e-80, 1e77, 1e90)
        s = two(440, u)
        @test near(s.estimate ./ u, right.estimate)
        @test near(s.se ./ u, right.se)
        @test near(s.p_report, right.p_report)
        @test near(s.p_table, right.p_table)
    end
end

@testset "exact subtotals of very different size are all met" begin
    # The first one is the sum of two others, and the last two are the same.
    small, change = 1e-13, [1.05 .95; .95 1.05]
    x = zeros(4, 4)
    x[1:2, 1:2] .= 100
    x[3:4, 3:4] .= small
    old = copy(x)
    old[1:2, 1:2] .*= change
    old[3:4, 3:4] .*= change
    sub = zeros(4, 16)
    sub[1, [1, 11]] .= 1
    sub[2, 1] = 1
    sub[3:4, 11] .= 1
    y = igras(; b_row=vec(sum(x; dims=2)), b_col=vec(sum(x; dims=1)), ival=x,
              history=[old], sub, se_sub=0,
              b_sub=[103 + 1.02*small, 103, 1.02*small, 1.02*small]).x
    @test near(y[1:2, 1:2], [103 97; 97 103])
    @test near(y[3:4, 3:4] ./ small, [1.02 .98; .98 1.02])
end

@testset "an exact subtotal has no standard error" begin
    # Far away from the table only rounding would be left of it.
    A, b, turn = fill(100.0, 3, 3), fill(300.0, 3), 12*[0 -1 1; 0 1 -1; 0 -1 1]
    sub = zeros(2, 9)
    sub[1, 1:3] .= 1
    sub[2, 8] = 1
    for p in (0, 6, 14, 20)
        s = igras(; b_row=b, b_col=b, ival=A, se_row=20, se_col=20,
                  history=[A .+ turn, A .- turn, A .+ turn, A .- turn], sub,
                  b_sub=[300*10.0^p, 100], se_sub=[10, 0],
                  doubt=true).reconcile.subtotals
        @test s.se[2] == 0
        @test near(s.estimate[2:2], [100.0])
    end
end

@testset "a report that says little changes little" begin
    alone = hand(410, 1e7).reconcile.subtotals.se
    for se in (1e3, 1e5, 1e9), value in (300, 410, 1000)
        f = hand(value, se; doubt=true).reconcile.subtotals
        ok = f.p_table[1] < 1e-6 && near(f.se, alone, 1e-3)
        ok || @error "the report changes the errors" value se
        @test ok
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
