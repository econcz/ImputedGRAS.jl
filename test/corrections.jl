# Corrections of version 2.0.2, and rules that cases.csv does not reach.
# cases2.csv is shared by all ports: inputs and results of 61 calls made with
# the R package, one value per line (k: earlier table, i: row, j: column).
# The function near is that of reconcile.jl.

function more_cases()
    table(z) = (m = fill(NaN, maximum(t -> t.i, z), maximum(t -> t.j, z));
                foreach(t -> m[t.i, t.j] = t.v, z); m)
    lines = map(Iterators.drop(eachline(joinpath(@__DIR__, "cases2.csv")),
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
    @test length(more) == 61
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
            # The same cells are zero, and very small cells are not lost.
            ok = name in ("x", "seed") ?
                 near(w, v, 1e-9) && all(abs.(w .- v) .<= 0.01 .* abs.(v)) :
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
