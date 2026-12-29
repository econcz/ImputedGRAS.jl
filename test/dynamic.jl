@testset "Value of a new measurement" begin
    f = igras_dynamic(ival=[60 40; 40 60], b_row=[100, 100], b_col=[100, 100],
                      tables=[60 40 40 60; 70 30 30 70], prob=[.6, .4],
                      query=[1 0 0 0; 0 1 0 1])
    @test f.expected_wape ≈ [8, 9.6]
    @test f.acquisition[:, 3] ≈ [8, 0]
end

@testset "A small prior weight and a large prior variance" begin
    a = [60 40; 40 60]
    data = (; ival=a, b_row=[100, 100], b_col=[100, 100],
             history=[60 40 40 60], tables=[60 40 40 60; 70 30 30 70])
    f = igras_dynamic(; data..., prob=[.6, .4], innovation=.25,
                      individual=0, pooled=0, robust=0, sub=[1 0 0 0],
                      b_sub=70, se_sub=.125, p_bad=0)
    @test f.weights[:, 4] ≈ [.6, .4] atol=1e-11
    @test f.expected_wape[1] ≈ 8 atol=1e-10
    g = igras_dynamic(; data..., innovation=1, individual=1e10, pooled=0)
    @test maximum(abs.(g.forecast_sd .- sqrt(2))) < 1e-11
end
