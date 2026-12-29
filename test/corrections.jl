# Corrections of version 2.0.2, and additional checks.
# corrections.csv contains the inputs and results of 97 calls made with
# the R package, one value per line (k: earlier table, i: row, j: column).
# The function near is that of reconcile.jl.

function more_cases()
    table(z) = (m = fill(NaN, maximum(t -> t.i, z), maximum(t -> t.j, z));
                foreach(t -> m[t.i, t.j] = t.v, z); m)
    lines = map(Iterators.drop(eachline(joinpath(@__DIR__, "corrections.csv")),
                               1)) do line
        case, name, k, i, j, v = split(line, ',')
        (case=String(case), name=String(name), k=parse(Int, k),
         i=parse(Int, i), j=parse(Int, j), v=parse(Float64, v))
    end
    map(unique(t.case for t in lines)) do case
        own = filter(t -> t.case == case, lines)
        args = (gras_tolerance=1e-12, gras_iterations=20000)
        out = Dict{String,Matrix{Float64}}()
        for name in unique(t.name for t in own)
            z = filter(t -> t.name == name, own)
            if startswith(name, "out_")
                out[chopprefix(name, "out_")] = table(z)
            elseif name == "gls"
                args = (; args..., reports="gls")
            else
                v = name == "history" ?
                        [table(filter(t -> t.k == k, z))
                         for k in 1:maximum(t -> t.k, z)] :
                    name in ("ival", "sub", "bounds") ? table(z) :
                    vec(table(z))
                args = (; args..., Symbol(name) => v)
            end
        end
        (; case, args, out)
    end
end

@testset "more saved cases" begin
    more = more_cases()
    @test length(more) == 97
    for (case, args, out) in more
        # The first stage warns if the lines of a table differ by many orders.
        f = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            igras(; args...)
        end
        @test (f.reconcile === nothing) == startswith(case, "version1")
        for (name, v) in out
            part = split(name, '_')
            w = name == "seed" ? f.x_seed :
                name in ("x", "se", "lower", "upper") ?
                    getfield(f, Symbol(name)) :
                length(part) == 2 ?
                    getfield(f.reconcile, Symbol(part[1]))[Symbol(part[2])] :
                    getfield(f.reconcile, Symbol(name))
            # The same cells are zero, and very small cells are not lost. The
            # ends of the intervals are as exact as the standard errors.
            ok = name in ("x", "seed") ?
                 near(w, v, 1e-9) && all(abs.(w .- v) .<= 0.01 .* abs.(v)) :
                 name in ("lower", "upper") ?
                 near(w, v, 1e-6, maximum(filter(!isnan, out["se"]);
                                          init=1e-3)) :
                 near(w, v, 1e-6)
            ok || @error "saved case differs" case name
            @test ok
        end
    end
end

@testset "every line has its own tolerance" begin
    # A total that is missed by its own size gets a warning, by half of it
    # none.
    x = [1000.0 -1000.0]
    @test_logs((:warn, r"misses its target"),
               gras(x, [1.0], vec(x); tolerance=0.01))
    @test_logs((:warn, r"misses its target"),
               gras(permutedims(x), vec(x), [1.0]; tolerance=0.01))
    x = [1000.0 -999.5]
    @test_logs gras(x, [1.0], vec(x); tolerance=0.01)
    # The warning names the line, here the first column.
    @test_logs((:warn, r"column 1 misses its target"),
               gras([1e-20 2e-20], [3e-20], [4e-21, 2.6e-20]))
    # Fixed cells do not count in the tolerance of their row and column.
    x = [1e6 3 4; -1e6 6 5; 5.5 7 8]
    r, c = [1e6 + 7.5, -1e6 + 11, 20.5], [6.0, 16, 17]
    fixed(k) = (b = fill(NaN, 9, 2); b[k, :] .= [1e6, -1e6]; b)
    g = gras(x, r, c; tolerance=1e-6, bounds=fixed([1, 4]))
    @test g.iterations >= 1 && g.col_error < 2e-5
    g = gras(permutedims(x), c, r; tolerance=1e-6, bounds=fixed([1, 2]))
    @test g.iterations >= 1 && g.row_error < 2e-5
    # The errors of the rows and of the columns have their own names.
    x, r, c = [10.0 20; 30 40], [30.5, 69.5], [40.2, 59.8]
    for g in (gras(x, r, c; tolerance=0.05),
              igras(; b_row=r, b_col=c, ival=x, impute=false,
                    gras_tolerance=0.05).gras)
        @test g.row_error ≈ 0.5 && g.col_error ≈ 0.2
    end
end

@testset "unusual inputs of the new keywords" begin
    x = [10.0 15 12 9; 20 25 22 19; 30 35 32 29; 40 5 42 39]
    sums(z) = vec(sum(z; dims=2)), vec(sum(z; dims=1))
    r, c = 1.1 .* sums(x)[1], 1.1 .* sums(x)[2]
    a = (b_row=r, b_col=c, ival=x, se_row=1, se_col=1,
         history=[x .* [0.9, 1, 1.1, 1]])
    f = igras(; a...)
    # One row or one column is a vector. In a matrix with several rows and
    # columns the order of the cells would decide.
    @test igras(; a..., se_row=ones(4, 1), se_col=ones(1, 4)).x == f.x
    @test igras(; a..., update=0, zero_diagonal=false).x == f.x
    @test_throws "se_row must be a vector" igras(; a..., se_row=ones(2, 2))
    @test_throws("a_row must be a vector",
                 igras(; a..., a_row=reshape(sums(x)[1], 2, 2),
                       a_col=sums(x)[2]))
    # A table of true and false holds the numbers 1 and 0.
    one_ = (r=[2.0, 3, 4], c=[4.0, 2, 3])
    t = [true false true; true true true; true true true]
    b = (b_row=one_.r, b_col=one_.c, se_row=1, se_col=1)
    @test igras(; b..., ival=t).x == igras(; b..., ival=Float64.(t)).x
    for u in ("yes", 2, NaN, nothing)
        @test_throws "update must be true or false" igras(; a..., update=u)
    end
    @test_throws "zero_diagonal must be" igras(; a..., zero_diagonal="Exact")
    @test_throws "reports must be" igras(; a..., reports="hub")
    @test_throws "conflict must be" igras(; a..., conflict="rescal")
    # The squares of the standard errors have to be numbers.
    for s in (1e-100, 1e100)
        @test all(isfinite, igras(; a..., se_row=s).se)
    end
    for s in (1e-101, 1e101)
        @test_throws("se_row must be 0 or between 1e-100 and 1e+100",
                     igras(; a..., se_row=s))
    end
    # Also the distances of the subtotals in standard errors have to be numbers.
    for b_sub in (-1e201, 1e201)
        @test_throws("b_sub must be between -1e+200 and 1e+200",
                     igras(; a..., sub=ones(1, length(x)), b_sub, se_sub=1))
    end
    # A very precise but wrong report cannot change an exact cell.
    fit = igras(b_row=[200, 200], b_col=[200, 200], ival=fill(100.0, 2, 2),
                history=[[106 94; 94 106]], sub=[1 0 0 0; 1 0 0 0],
                b_sub=[1e160, 100], se_sub=[1e-100, 0], reports="gls")
    @test fit.x[1, 1] ≈ 100
    @test any(contains("most of all for subtotal 1:"), fit.reconcile.notes)
    tiny = fill(1e-106, 2, 2)
    @test_throws("no table meets the exact totals, exact subtotals and bounds",
                 igras(b_row=fill(2e-106, 2), b_col=fill(2e-106, 2),
                       ival=tiny, history=[tiny], sub=[1 0 0 0], b_sub=1e200,
                       se_sub=0))
    @test_throws("level must be a number between 0 and 1",
                 igras(; a..., level=(Int64(2)^54-1)//Int64(2)^54))
    # A zero row total fixes the other cell when one cell is at its bound.
    mask = [1 0 1 1 0 1 0 0 0 0]
    fit = igras(b_row=[0, 200, 200, 0, 0], b_col=[500, -100],
                ival=[100 -100; 100 100; 100 100; 100 -100; 100 -100],
                history=[[105 -95; 95 105; 105 95; 105 -95; 95 -105]],
                se_row=[4, 0, 4, 0, 0], sub=[mask; mask; 1 .- mask],
                b_sub=[412, 367, 65], se_sub=1e-12, reports="bounded")
    @test fit.x ≈ [83.5 -83.5; 100 100; 116.5 83.5;
                   100 -100; 100 -100] rtol=1e-10
    # A redundant exact subtotal must not cost the small block its digits.
    for p in (39, 40, 41, 48, 200)
        u = 2.0^-p
        blocks = kron([1 0; 0 u], ones(2, 2))
        L = zeros(3, 16)
        L[1:2, 1] .= 1
        L[[1, 3], 11] .= 1
        b = 1.125 .* [1 + u, 1, u]
        for ix in ([1, 2, 3], [3, 1, 2], [1, 2, 3, 3])
            fit = igras(b_row=sums(blocks)[1], b_col=sums(blocks)[2],
                        ival=blocks, history=[blocks], sub=L[ix, :],
                        b_sub=b[ix], se_sub=0, level=fill(.9, 1, 1))
            @test fit.x[1, 1] ≈ 1.125
            @test fit.x[3, 3]/u ≈ 1.125
        end
    end
    # With update the known cells of data stay as they are in ival.
    known = copy(x)
    known[2, 3] = NaN
    older = (; a..., ival=known, a_row=sums(x)[1], a_col=sums(x)[2])
    whole, kept = igras(; older...), igras(; older..., update=true)
    @test kept.x == whole.x == whole.data
    known[2, 3] = whole.x[2, 3]
    @test kept.data == known
    # The messages name the row or the column.
    without(i, j) = (y = copy(x); y[i, j] .= 0; y)
    old = without(3, :)
    @test_throws("row 3 has no free cell but a nonzero exact total",
                 igras(; a..., ival=old, history=[old], se_row=[1, 1, 0, 1]))
    old = without(:, 2)
    @test_throws("column 2 has no free cell but a nonzero exact total",
                 igras(; a..., ival=old, history=[old], se_col=[1, 0, 1, 1]))
    @test_throws("row 3 cannot reach the total",
                 igras(; a..., b_row=r .+ (r[3] + 1) .* [0, 0, -1, 1],
                       se_row=[1, 1, 0, 1]))
    @test_throws("column 2 cannot reach the total",
                 igras(; a..., b_col=c .+ (c[2] + 1) .* [0, -1, 1, 0],
                       se_row=0, se_col=[1, 0, 1, 1]))
    old = without(2:2, 4:4)
    for z in ([1, NaN], [NaN, -1])
        limits = fill(NaN, 16, 2)
        limits[8, :] = z
        @test_throws("bounds contradict the sign of a cell",
                     igras(; a..., ival=old, history=[old], bounds=limits))
    end
    @test_throws("need at least one earlier table",
                 igras(; a..., history=nothing, b_sub=[30.0], se_sub=1,
                       sub=[ones(1, 2) zeros(1, 14)]))
    # A total that is lost in the rounding of much larger ones is named.
    x = fill(1e-3, 3, 3)
    x[1, 1] = 1e13
    r, c = sums(x)
    @test_throws("is lost in the rounding of much larger totals",
                 igras(; b_row=r, b_col=c, ival=x, se_row=1e-4, se_col=1e-4))
end

@testset "rules of the manual that no saved call reaches" begin
    x = [10.0 15 12 9; 20 25 22 19; 30 35 32 29; 40 5 42 39]
    by = [0.9, 1, 1.1, 1]
    sums(z) = vec(sum(z; dims=2)), vec(sum(z; dims=1))
    r, c = 1.1 .* sums(x)[1], 1.1 .* sums(x)[2]
    a = (b_row=r, b_col=c, ival=x, se_row=1, se_col=1, history=[x .* by])
    # Bounds of single cells, which are numbered row by row
    function limits(cells...)
        b = fill(NaN, 16, 2)
        for (k, low, high) in cells
            b[k, :] = [low, high]
        end
        b
    end
    # A bound of zero on the wrong side of a cell leaves no room for it.
    y = copy(x)
    y[2, 4] = -19
    signs = (; a..., b_row=1.1 .* sums(y)[1], b_col=1.1 .* sums(y)[2], ival=y,
             history=[y .* by])
    right = limits((1, 0, NaN), (8, NaN, 0))
    @test igras(; signs..., bounds=right).x ≈ igras(; signs...).x rtol=1e-12
    for wrong in ((8, 0, NaN), (1, NaN, 0))
        @test_throws("bounds contradict the sign of a cell",
                     igras(; signs..., bounds=limits(wrong)))
    end
    # Without an earlier table the size of the update errors is unknown: a
    # subtotal or a bound that changes cells needs exact numbers.
    need = "need at least one earlier table"
    sure = (; a..., history=nothing, se_row=0, se_col=0, b_sub=[30.0],
            sub=[ones(1, 2) zeros(1, 14)])
    half = (; a..., history=nothing, se_row=0.5, se_col=0.5)
    @test_throws need igras(; sure..., se_sub=0.5)
    @test_throws need igras(; sure..., se_row=0.5, se_col=0.5)
    @test_throws need igras(; half..., bounds=limits((1, NaN, 9)))
    @test sum(igras(; sure...).x[1, 1:2]) ≈ 30
    @test igras(; half..., bounds=limits((1, NaN, 90))).reconcile.held == 0
    # A complete row or column must have its older total.
    known = copy(x)
    known[[1, 3], 1:2] .= NaN
    part = (; a..., ival=known, a_row=sums(x)[1], a_col=sums(x)[2])
    @test all(isfinite, igras(; part...).x)
    @test_throws("a_row and a_col disagree with the known cells of ival",
                 igras(; part..., a_row=sums(x)[1] .+ [0, 5, 0, 0],
                       a_col=sums(x)[2] .+ [0, 0, 5, 0]))
    # The units of a table do not matter, also if the totals are rescaled.
    for old in ([x .* by], nothing)
        large, small = (igras(; b_row=k .* r, b_col=1.02k .* c, ival=k .* x,
                              history=old === nothing ? nothing : k .* old,
                              conflict="rescale").x ./ k for k in (1, 1e-3))
        @test small ≈ large rtol=1e-12
    end
    large, small = (igras(; b_row=k .* r, b_col=1.02k .* c, ival=k .* known,
                          conflict="rescale").x ./ k for k in (1, 1e-3))
    @test small ≈ large rtol=1e-6
    # The balancing step ends at 1e-10, after at most 1000 sweeps, if nothing
    # else is said.
    turned = (; a..., b_row=sums(x)[2], b_col=sums(x)[1])
    f = igras(; turned...).x
    @test igras(; turned..., gras_tolerance=1e-10, gras_iterations=1000).x == f
    @test igras(; turned..., gras_tolerance=1e-6).x != f
    # Cells of one sign cannot add up to zero or to a total of the other sign.
    @test_throws("row 3 cannot reach the total 0",
                 igras(; a..., b_row=r .+ r[3] .* [0, 0, -1, 1],
                       se_row=[1, 1, 0, 1]))
    y = x .* [1, 1, -1, 1]
    gap = 0.5 - 1.1*sums(y)[1][3]
    @test_throws("row 3 cannot reach the total 0.5",
                 igras(; a..., b_row=1.1 .* sums(y)[1] .+ [0, 0, gap, 0],
                       b_col=1.1 .* sums(y)[2] .+ gap/4, ival=y,
                       history=[y .* by], se_row=[1, 1, 0, 1]))
    # The notes count the updates and the cells at a limit.
    notes(; change...) = join(igras(; a..., change...).reconcile.notes, " ")
    @test occursin("rest on 1 earlier update instead of 3", notes())
    @test occursin("rest on 2 earlier updates instead of 3",
                   notes(; history=[1.02 .* x .* by, x .* by]))
    # Three are enough, and a table of zeros has no errors to learn from.
    q = igras(; a..., history=[x, 1.02 .* x .* by, x .* by]).reconcile
    @test q.updates == 3 && !any(contains("instead of 3"), q.notes)
    q = igras(; b_row=[0, 0], b_col=[0, 0], ival=zeros(2, 2),
              history=[zeros(2, 2)]).reconcile
    @test q.phi == 0
    @test q.notes == ["no earlier update can be judged: no standard errors"]
    # The first column is called column 1.
    @test_throws("column 1 cannot reach the total -1",
                 igras(; b_row=[3, 3], b_col=[-1, 7], ival=[1.0 2; 3 4],
                       history=[[1.0 2; 3 4]]))
    # Grand totals of zero have no sign to compare.
    for (row, col, y) in (([1, -1], [2, -2], [3.0 -1; 1 2]),
                          ([2, 3], [3, 2], [3.0 -1; 1 -3]))
        @test_throws("the grand totals of the older table and of the new " *
                     "totals must have the same sign",
                     igras(; b_row=row, b_col=col, ival=y, se_row=0.1,
                           se_col=0.1, history=[y]))
    end
    # Totals that differ by less than the tolerance of GRAS are not rescaled.
    for gap in (5e-9, 2e-8)
        q = igras(; b_row=[4, 96], b_col=[4, 96 + gap], ival=[NaN 3; 3 93],
                  conflict="rescale").reconcile
        @test any(contains("(rescaled to their mean)"), q.notes) == (gap > 1e-8)
    end
    @test occursin("1 cell is at a limit", notes(; bounds=limits((1, NaN, 9))))
    @test occursin("2 cells are at a limit",
                   notes(; bounds=limits((1, NaN, 9), (11, NaN, 31))))
end

@testset "very precise information: rules that no saved case can hold" begin
    # A cell that exact totals determine can miss its limit only by rounding.
    # Then it is put there, and the total is missed by as much.
    cell(low) = igras(; b_row=[1], b_col=[1], ival=ones(1, 1), se_row=0,
                      bounds=[low NaN])
    @test cell(1 + 5e-10).x[1] ≈ 1 + 5e-10 rtol=1e-13
    @test_throws("no table meets the exact totals, exact subtotals and bounds",
                 cell(1 + 5e-7))
    # If no cell of the older table is known, the update before it tells the
    # size of the errors; without one it is unknown.
    two, before, last = [20, 20], [8.0 12; 12 8], fill(10.0, 2, 2)
    blind = (; b_row=two, b_col=two, ival=fill(NaN, 2, 2), a_row=two,
             a_col=two)
    @test igras(; blind..., history=[before, last]).reconcile.phi ≈ 0.4
    q = igras(; blind..., history=[before]).reconcile
    @test isnan(q.phi) && any(contains("phi is unknown"), q.notes)
    @test_throws("need a known older cell or one more earlier table",
                 igras(; blind..., history=[before], b_sub=[12], se_sub=0.1,
                       sub=[1 0 0 0]))
    q = igras(; blind..., history=[before, before]).reconcile
    @test any(contains("an earlier table predicts the next one without " *
                       "error: phi was set to its lower limit"), q.notes)
    # The interval of a level next to 1 is finite.
    f = igras(; b_row=two, b_col=two, ival=last, history=[before],
              level=1 - 2.0^-53)
    @test (f.upper .- f.x) ./ f.se ≈ fill(8.292361075814, 2, 2) rtol=1e-9
end
