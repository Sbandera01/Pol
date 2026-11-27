@testset "Solomon: parser y estructura" begin
    files = solomon_files()
    @test length(files) == 56

    inst = load_solomon("C101")

    @test inst.name == "C101"
    @test inst.n == 100
    @test inst.depot == 1
    @test inst.vehicles == 25
    @test inst.cap[1] == 200.0

    @test length(inst.xy) == 101
    @test length(inst.demand) == 101
    @test length(inst.tw) == 101
    @test length(inst.service) == 101

    @test inst.xy[1] == (40.0, 50.0)
    @test inst.demand[1] == 0.0
    @test inst.service[1] == 0.0
    @test inst.tw[2] == (912.0, 967.0)
    @test inst.service[2] == 90.0
    @test inst.demand[2] == 10.0

    @test size(inst.dist) == (101, 101)
    @test size(inst.time) == (101, 101)
    @test inst.dist[1, 1] == 0.0
    @test inst.dist[1, 2] ≈ hypot(45.0 - 40.0, 68.0 - 50.0)
    @test inst.dist == inst.dist'          # simétrica
    @test inst.time == inst.dist           # tiempo = distancia (convención Solomon)
    @test all(isfinite, inst.dist)

    @test inst.horizon[2] > inst.tw[2][2]

    for f in files
        i = parse_solomon(f)
        @test i.n == 100
        @test length(i.xy) == 101
        @test size(i.dist) == (101, 101)
        @test all(isfinite, i.dist)
        @test i.dist == i.dist'
        @test all(i.demand[2:end] .> 0)
    end
end
