@testset "Posterior WAPE and common reduced models" begin
    a = [60 40; 40 60]
    s = [100, 100]
    f = igras_bayes(ival=a, b_row=s, b_col=s,
                    tables=[60 40 40 60; 70 30 30 70], prob=[.6, .4],
                        changed=[0, 1])
    @test f.x ≈ a
    @test f.expected_wape ≈ [8, 9.6]
    seed = [NaN 40; 40 60]
    @test igras_reduced(ival=seed, b_row=s, b_col=s, reduced=(3, 3)).x ≈ a
end
