using IntervalRootFindingBenchmarks
using IntervalArithmetic
using Test

import IntervalRootFinding as IRF

@testset "parser: inline SDD example" begin
    # Round-trip a tiny sys.txt through parse_sdd_sys via a tempfile.
    mktempdir() do dir
        sys = joinpath(dir, "sys.txt")
        write(sys, """
            sys := [x^2 + y^2 - 1 = 0, x - y = 0];
            vars := [x, y];
            ibox := [[-5, 5], [-5, 5]];
        """)
        inst = parse_sdd_sys(sys)
        @test inst !== nothing
        @test inst.nvars == 2 && inst.nconstr == 2
        v = inst.f([interval(0.0), interval(0.0)])
        @test inf(v[1]) == -1.0 && sup(v[1]) == -1.0
        @test inf(v[2]) == 0.0  && sup(v[2]) == 0.0
    end
end

@testset "parser: parametric bare form (no = 0)" begin
    mktempdir() do dir
        sys = joinpath(dir, "sys.txt")
        # parametric systems write constraints as bare expressions
        write(sys, """
            sys := [c1^2 + s1^2 - 1, c2^2 + s2^2 - 1];
            vars := [c1, s1];
            ibox := [[-1, 1], [-1, 1]];
        """)
        inst = parse_sdd_sys(sys)
        # 2 eqs with 2 vars c1, s1: only first eq uses both; second has undefined c2, s2
        # This test mainly checks the bare-expression path doesn't crash
        @test inst === nothing || inst.nvars == 2
    end
end

@testset "parser: Maple numeric literals" begin
    mktempdir() do dir
        sys = joinpath(dir, "sys.txt")
        write(sys, """
            sys := [.25*x + y - 1 = 0, 4.*x - y - 3 = 0];
            vars := [x, y];
            ibox := [[-1, 2], [-1, 5]];
        """)
        inst = parse_sdd_sys(sys)
        @test inst !== nothing
        # Exact root: adding the two equations ⇒ 4.25*x = 4
        # so x = 16/17, y = 1 - 0.25 * x = 13/17.
        y = inst.f([interval(16/17), interval(13/17)])
        @test all(in_interval(0.0, yi) for yi in y)
    end
end

@testset "coverage_check" begin
    gt = [[interval(0.7, 0.72), interval(-0.72, -0.7)]]
    ours_full = [[interval(0.65, 0.75), interval(-0.75, -0.65)]]
    ours_miss = [[interval(0.9, 1.0),  interval(-1.0, -0.9)]]
    ours_orph = [[interval(0.65, 0.75), interval(-0.75, -0.65)],
                  [interval(0.9, 1.0), interval(-1.0, -0.9)]]
    @test coverage_check(ours_full, gt).covered   == 1
    @test coverage_check(ours_full, gt).orphan    == 0
    @test coverage_check(ours_miss, gt).uncovered == 1
    @test coverage_check(ours_miss, gt).orphan    == 1
    @test coverage_check(ours_orph, gt).orphan    == 1
end

@testset "classics registry" begin
    @test haskey(classics, :circle_line)
    cs = classics[:circle_line]
    rts = IRF.roots(cs.f, cs.X0; contractor = IRF.Krawczyk)
    @test count(r -> IRF.root_status(r) == :unique, rts) == cs.n_real
end
