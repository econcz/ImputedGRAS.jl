using Test, ImputedGRAS, TMPinvi

function check(g, r, c, expected)
    cell = maximum(abs, g.x - expected)
    dr = Float64.(abs.([sum(BigFloat, row) for row in eachrow(g.x)] .- r))
    dc = Float64.(abs.([sum(BigFloat, col) for col in eachcol(g.x)] .- c))
    # No fixed cell in these examples exceeds its targets or free cells.
    scaled = maximum([dr ./ max.(1, abs.(r), vec(maximum(abs, g.x; dims=2)));
                      dc ./ max.(1, abs.(c), vec(maximum(abs, g.x; dims=1)))])
    @test cell <= 1e-10
    @test g.converged && scaled <= 1e-12
    @test g.row_error ≈ maximum(dr) atol=1e-15
    @test g.col_error ≈ maximum(dc) atol=1e-15
    @test g.error ≈ scaled atol=1e-15
    [cell, max(maximum(dr), maximum(dc)), scaled]
end

@testset "complete seeds" begin
    a, r, c = [4 -1 3; 1 -5 -2], [13.75,-8.5], [8.5,-5.25,2]
    x = [8 -0.25 6; 0.5 -5 -4]
    cases = ((a,r,c,x),
             ([4 -1 3; 1 5 -2], [13.75,1.5], [8.5,4.75,2],
              [8 -0.25 6; 0.5 5 -4]),
             ([1 0 2; 3 4 0], [4,15], [5,12,2], [2 0 2; 3 12 0]),
             (a',c,r,x'))
    worst = zeros(3)
    for (seed, rows, cols, expected) in cases
        original = copy(seed)
        g = gras(seed, rows, cols; tolerance=1e-12)
        worst = max.(worst, check(g, rows, cols, expected))
        @test seed == original
        @test gras(expected, rows, cols).iterations == 0
    end
    println("Standalone max cell, margin, scaled: ", worst)
    check(gras([1 -2; -3 4], zeros(2), zeros(2); tolerance=1e-12),
          zeros(2), zeros(2), 24^0.25 .* [1 -1; -1 1])
    b = fill(NaN, 6, 2)
    b[3,:] .= 5
    check(gras(ones(2,3), [9,5], [3,3,8]; bounds=b, tolerance=1e-12),
          [9,5], [3,3,8], [2 2 5; 1 1 3])
    check(gras([1 2; 3 4], [4,6], [6,4]; zero_diagonal="exact"),
          [4,6], [6,4], [0 4; 6 0])
    @test gras([1e200 -1e200], [-1.5e200], [5e199,-2e200]).x ≈ [5e199 -2e200]
end

@testset "cancellation in margins and fixed offsets" begin
    for L in (2.0^55, 2.0^200)
        a = [L 5 -L; -L -5 L]
        b = [L, NaN, -L, -L, NaN, L]
        g = gras(a, [8,-8], zeros(3); bounds=[b b])
        @test (g.iterations, g.seed_error) == (1, .375)
        check(g, [8,-8], zeros(3), [L 8 -L; -L -8 L])
        a[:,2] = [1,-1]
        b = [L, NaN, -L, NaN, -L, NaN, L, NaN]
        g = gras([a [-.5,.5]], [-.5,.5], zeros(4); bounds=[b b])
        @test (g.iterations, g.seed_error) == (1, 1)
        @test g.x[:,[2,4]] ≈ [.5 -1; -.5 1] rtol=1e-14
        @test gras(a', zeros(3), [1,-1]).iterations == 0
        g = gras([L 1 -1], [L], [L,1,-1]; bounds=[L L; 1 1; NaN NaN])
        @test g.iterations == 0
        g = gras([L 1], [L], [L,1])
        @test (g.row_error, g.error) == (1, 1/L)
    end
    @test_throws IGRASError gras([2.0^55 1], [2.0^55], [2.0^55,1];
                                 tolerance=2.0^-60)
end

@testset "exact projections and intermediate overflow" begin
    for (a,b) in ((150000.,300000.), (524288.,prevfloat(2.0^20)))
        g = gras([a; -a;;], [b,-b], [0]; iterations=1)
        @test g.iterations == 1 && g.error == 0 && g.x == [b; -b;;]
    end
    # Positive mass and a naive partial sum both overflow.
    v = 3 * 2.0^1021
    x = [v v v -v -v]
    for a in (x, reverse(x; dims=2))
        @test gras(a, [v], vec(a)).iterations == 0
        @test gras(a, [v/2], vec(a)/2; iterations=1).x == a/2
    end
    # These ratios exceed Float64, but the cells are representable.
    tiny = 2.0^-1023
    for (a,b) in ((tiny,4.), (-4.,-tiny))
        @test gras(fill(a,2,2), fill(2b,2), fill(2b,2);
                   iterations=1).x == fill(b,2,2)
    end
    # A redundant 1/4 multiplier would erase the smallest positive cell.
    t = nextfloat(0.0)
    g = gras([4 t -t 0; 0 0 0 1; 0 0 0 2], [1,2,3], [1,t,-t,5]; iterations=1)
    @test g.x == [1 t -t 0; 0 0 0 2; 0 0 0 3]
end

@testset "shared zero margins and forced subnormals" begin
    a = [300000 -1200000; -600000 0]
    b = [0,-600000]
    for seed in (a, transpose(a))
        # Below the spacing of the cells only the exact table passes.
        g = gras(seed, b, b; tolerance=1e-17)
        @test g.error == 0 && g.x == [600000 -600000; -600000 0]
        @test gras(seed, b, b).x ≈ g.x rtol=1e-9
    end
    @test gras(a, b, b; tolerance=1e-17, iterations=1).iterations == 1
    g = gras([74954.5 74954.5 -599636; 74954 74954 -599632],
             [0,0], [299817,299817,-599634]; iterations=1)
    @test g.x == [149909 149909 -299818; 149908 149908 -299816]
    t = nextfloat(0.0)
    for s in (t,-t)
        g = gras([4*sign(s) s; s 0], [2s,s], [2s,s]; iterations=1)
        @test g.x == [s s; s 0]
    end
    g = gras([4 t -t; 0 -t t], [1,0], [1,0,0]; iterations=1)
    @test g.x == [1 t -t; 0 -t t]
end

@testset "tolerance relative to the free cells of a margin" begin
    a = [.5 -.5; .5 14]
    scales = (1.0, 2.0^21, 2.0^25, -2.0^21)
    runs = [gras(s*a, [0,8s], [2s,6s]) for s in scales]
    for (s, g) in zip(scales, runs)
        @test g.x / s ≈ [1 -1; 1 7] rtol=1e-9
        @test g.error <= 1e-10 && g.iterations == runs[1].iterations
    end
    @test runs[2].x / 2.0^21 == runs[3].x / 2.0^25
    # Fixed cells are constants and do not loosen the test.
    big = 2.0^40
    g = gras([big 5 -big], [8], [big,8,-big];
             bounds=[(big,big), (nothing,nothing), (-big,-big)])
    @test (g.iterations, g.seed_error, g.x[1,2]) == (1, .375, 8)
end

@testset "strict tolerance boundary" begin
    t = 2.0^-33
    x, b = t + 2.0^-85, 3 * 2.0^-87
    @test BigFloat(x) - b - t == 2.0^-87
    g = gras([x;;], [b], [b]; tolerance=t)
    @test (g.seed_error, g.iterations, g.error) == (t, 1, 0)
    @test_throws "grand totals" gras([x;;], [x], [b]; tolerance=t)
    @test_throws "empty support" gras([x;;], [b], [b]; tolerance=t,
                                      bounds=(x,x))
    @test gras([-3.5;;], [-5], [-5]; tolerance=.3).iterations == 1
    @test gras([5.5;;], [5], [5]; tolerance=.1).iterations == 0
    t = 2.0^-46
    a = 65 * (1+t)
    @test gras([a; -a;;], [65,-65], [0]; tolerance=t).iterations == 0
end

@testset "explicit failures" begin
    for args in (([NaN;;],[1],[1]), ([missing;;],[1],[1]), ([Inf;;],[1],[1]),
                 ([1;;],[1],[2]), ([1;;],[1,2],[3]), ([1e-14;;],[0],[0]),
                 ([-1;;],[1],[1]), ([0;;],[1],[1]), ([1;;],[NaN],[1]))
        @test_throws IGRASError gras(args...)
    end
    for options in ((tolerance=0,), (tolerance=Inf,), (iterations=0,),
                    (iterations=1.5,), (bounds=(0,1),), (bounds=(2,1),))
        @test_throws IGRASError gras([1;;], [2], [2]; options...)
    end
    @test_throws "in 1 sweeps at tolerance 1.0e-10" gras(
        [1 0 2; 3 4 0], [4,15], [5,12,2]; iterations=1)
end

@testset "two genuinely unknown cells" begin
    prior = [2.59 -2.53 3.59; missing -4.91 missing]
    opts = (b_row=[8.9,-6.2], b_col=[5.4,-6,3.3], ival=prior, r=1, alpha=1)
    seed, x = [4 -1.21 5; 1.1 -5 -2], [4.4 -1 5.5; 1 -5 -2.2]
    base = tmpinvi(; opts...)
    f = igras(; opts..., update=true, gras_tolerance=1e-12)
    se = maximum(abs, f.x_seed - seed)
    @test se <= 1e-10 && f.gras.seed_error > 0.1
    @test f.x_seed ≈ base.x
    @test f.x ≈ gras(base.x, opts.b_row, opts.b_col; tolerance=1e-12).x
    @test f.data ≈ [2.59 -2.53 3.59; 1 -4.91 -2.2]
    @test summary(f).gras === f.gras
    println("Analytic seed, cell, margin, scaled: ",
            [se; check(f.gras, opts.b_row, opts.b_col, x)])
    base.replaced[1,1] = true  # Even a finite substitute must be refused.
    @test_throws "replaced" ImputedGRAS._seed(base)
    for bad in ((i=2,), (j=2,), (symmetric=true,), (Z=ones(6,1),),
                (S=ones(5,1),), (gras_iterations=-1,))
        @test_throws IGRASError igras(; opts..., bad...)
    end
end

@testset "last reduced sweep" begin
    v = fill(NaN, 4, 4)
    v[1,:] .= 0.4
    opts = (b_row=ones(4), b_col=ones(4), ival=v, reduced=(3,3), alpha=1, r=1)
    calls = Int[]
    ref = @test_logs (:warn, r"unmet") tmpinvi(; opts...)
    post(m,i) = push!(calls,i)
    f = @test_logs (:warn, r"unmet") igras(; opts..., postestimation=post)
    @test calls == collect(eachindex(ref.model))
    @test f.check == ref.check && f.sweeps == ref.sweeps
    @test f.x_seed ≈ ref.x
    @test f.gras.iterations > 0 && f.x ≈ gras(ref.x, ones(4), ones(4)).x
    @test f.data == f.x
end

@testset "processed observations and hard bounds" begin
    log = Any[]
    function pre(v)
        push!(log,:pre)
        v[1,1] = 0.4
    end
    function limits(v)
        push!(log,v[1,1])
        [(nothing,nothing), (0.3,0.3), (nothing,nothing), (nothing,nothing)]
    end
    f = igras(b_row=ones(2), b_col=ones(2), ival=fill(0.2,2,2), alpha=1,
              update=true, preestimation=pre, ibounds=limits, bounds=(5,6),
              postestimation=m -> push!(log,:post))
    @test log == [:pre,0.4,:post]
    @test f.data[1,1] == 0.4 && f.x[1,2] == 0.3
    z = igras(b_row=ones(3), b_col=ones(3), alpha=1, zero_diagonal="exact")
    @test all(iszero(z.x[i,i]) for i in 1:3)
end

@testset "imputation skipped" begin
    a = [4 -1 3; 1 -5 -2]
    o = (b_row=[13.75,-8.5], b_col=[8.5,-5.25,2], impute=false)
    f = igras(; o..., ival=a, gras_tolerance=1e-12)
    g = gras(a, o.b_row, o.b_col; tolerance=1e-12)
    @test f.x == g.x == f.data && f.x_seed == a
    @test f.x ≈ [8 -0.25 6; 0.5 -5 -4]
    @test all(isnothing, (f.fit, f.full, f.model, f.replaced, f.sweeps,
                          f.converged, f.check))
    @test summary(f).seed === nothing
    @test occursin("no imputation", sprint(show, MIME"text/plain"(), f))
    z = igras(b_row=[1,1], b_col=[1,1], ival=[5 1; 1 5], impute=false,
              zero_diagonal="exact", ibounds=v -> (0,2))
    @test z.x == [0 1; 1 0]
    for bad in ((alpha=1,), (i=1,), (j=1,), (update=true,),
                (zero_diagonal=true,), (preestimation=identity,),
                (postestimation=identity,))
        @test_throws "accepts no solver" igras(; o..., ival=a, bad...)
    end
    @test_throws "must be complete" igras(; o..., ival=[4 missing 3; 1 -5 -2])
    @test_throws "must be complete" igras(; o..., ival=[4 NaN 3; 1 -5 -2])
    @test_throws "must be complete" igras(; o...)
end

@testset "missed small total" begin
    s = 1e9
    a = [s -s+0.0625; -s s-0.0625]
    g = @test_logs((:warn,
                    r"row 1 misses its target -0.01 by 0.0725.*size: 2"),
                   gras(a, [-0.01,0.01], [0,0]))
    @test g.x == a && g.iterations == 0
    @test_logs (:warn, r"misses its target") igras(
        b_row=[-0.01,0.01], b_col=[0,0], ival=a, impute=false)
    g = @test_logs gras(a, [-0.01,0.01], [0,0]; tolerance=1e-12)
    @test g.row_error < 1e-6
    @test_logs gras(a, [0,0], [0,0])
end

include("reconcile.jl")
include("corrections.jl")
include("doubt.jl")
include("bayes.jl")
include("dynamic.jl")
