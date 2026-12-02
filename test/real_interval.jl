@testset "Real intervals" verbose=true begin
    domain = Dict()
    test_points = Dict()
    for T in (Float64, Double64)
        domain[T] = Segment{T}(-1, 1)
        z = T(10) .^ range(T(-15), T(0), 500);
        test_points[T] = [-reverse(z); 0; z]
    end

    @testset "Basic functions for $method" for method in (Barycentric, Thiele)
        T = Float64
        tol = 3000*eps(T)
        pts = test_points[T]
        approx(f; kw...) = approximate(f, domain[T], method(); kw...)
        @testset "Function $iter" for (iter, f) in enumerate((
            exp,
            cis,
            x -> 1im*x + exp(-1 / x^2),
            x -> 1 / (1.1 - x),
            x -> log(1.1 - x),
            x -> sin(1 / (21//20 - x)),
            x -> abs(x + 1//2 + 1im//60),
            x -> exp(-100x^2),
            x -> sin(40x) * exp(-8x^2),
            x -> 1im + exp(-10 / (6//5 - x)),
            x -> 10im*x + tanh(100*(x - 1//5)),
            x -> x + tanh(100x),
            ))
            r = approx(f)
            @test pass(f, r, pts, rtol=tol)
        end
        # alternate checking methods
        r = approx(cis)
        @test isapprox(r, cis; rtol=tol)
        _, err = check(r; quiet=true); @test maximum(abs, err) < tol
        @test sum(@. abs(r(pts))-1)/length(pts) < tol

    end

    @testset "Array evaluation for Thiele" begin
        T = Float64
        pts = test_points[T]
        f = x -> sin(40x) * exp(-8x^2)
        r = approximate(f, domain[T], Thiele())
        @test isapprox(f.(pts), r(pts), norm=u->maximum(abs, u), rtol=2e-11)
        f = x -> cis(16x)
        r = approximate(f, domain[T], Thiele())
        @test isapprox(f.(pts), r(pts), norm=u->maximum(abs, u), rtol=2e-11)
    end

    @testset "Double64 for $method" for method in (Barycentric, Thiele)
        T = Double64
        tol = 2000*eps(T)
        pts = test_points[T]
        approx(f; kw...) = approximate(f, domain[T], method(); kw...)
        @testset "Function $iter" for (iter, f) in enumerate((
            x -> cis(x),
            x -> exp(x),
            x -> abs(x + 1//4 + 1im//100),
            x -> exp(-1 / x^2),
            x -> exp(-60*(x + 1//6)^2),
            x -> 1im + sin(1 / (21//20 - x)),
            x -> exp(-10 / (6//5 - x)),
            x -> tanh(100*(x - 1//5))
            ))
            r = approx(f)
            @test pass(f, r, pts, rtol=tol)
        end
    end

    @testset "Thiele evaluation at clustered nodes" begin
        # Greedy Thiele nodes for |x| cluster exponentially at the origin. The division-free
        # pair recurrence used for evaluation then underflowed unless rescaled, and the
        # iteration stagnated near 1e-8 in both Float64 and Double64.
        r = approximate(abs, Segment{Double64}(-1, 1), Thiele(); max_degree=200, stagnation=20)
        @test status(r).error < 1e-13
        @test pass(abs, r, range(Double64(-1), Double64(1), 20001), atol=1e-13)
        # array, scalar, and classic (divide at every step) evaluation agree at the test points
        τ = Double64.(real.(RFA.test_points(r)))    # `test_points` is shadowed in this file
        u = [RFA._evaluate_classic(r.fun, z) for z in τ]
        @test maximum(abs, r(τ) - u) < 1e-28
        @test maximum(abs, r.(τ) - u) < 1e-28

        r = approximate(abs, Segment(-1.0, 1.0), Thiele(); max_degree=200, stagnation=20)
        @test isconverged(r)
    end

    @testset "Float type conversion for $method" for method in (Barycentric, Thiele)
        f = z -> abs(z - 1im)
        r = approximate(f, unit_interval, method())
        r32 = convert(Float32, r.fun)
        @test r32 isa method{Float32,Float32}

        f = z -> cis(z)
        r = approximate(f, unit_interval, method())
        r32 = convert(Float32, r.fun)
        @test r32 isa method{Float32,ComplexF32}
    end

    @testset "Tolerance" begin
        T = Float64
        method = Barycentric
        pts = test_points[T]
        approx(f; kw...) = approximate(f, domain[T], method(); kw...)
        f = x -> exp(3x);
        r = approx(f, tol=1e-5)
        @test !pass(f, r, pts, atol=1e-7)
        @test pass(f, r, pts, atol=5e-5)
        # `abs` converges root-exponentially and needs degree ~116 to reach these
        # tolerances, so it is given a budget larger than the default max_degree.
        f = x -> abs(x);  @test pass(f, approx(f, stagnation=30, max_degree=150), pts, atol=1e-10)
        f = x -> abs(x - 0.95);  @test pass(f, approx(f, stagnation=30, max_degree=150), pts, atol=1e-9)
    end

    @testset "Convergence status" begin
        T = Float64
        pts = test_points[T]

        # An easy function reaches the tolerance.
        for method in (Barycentric, Thiele)
            r = approximate(exp, domain[T], method())
            s = status(r)
            @test s isa ConvergenceStatus
            @test s.reason == :converged
            @test isconverged(r) && isconverged(s)
            @test s.iterations == length(get_history(r)[1])
            @test s.error == get_history(r)[2][s.best]
        end

        # `abs` cannot reach the tolerance within the default degree budget, so the
        # iteration is truncated rather than converged.
        f = x -> abs(x)
        r = approximate(f, domain[T], Barycentric(); stagnation=30, max_degree=40)
        @test status(r).reason == :max_degree
        @test !isconverged(r)
        @test status(r).iterations == 40
        # Raising the budget lets the same problem converge.
        @test isconverged(approximate(f, domain[T], Barycentric(); stagnation=30, max_degree=150))

        # A rewound approximation did not stop for the reason the iteration did.
        r = approximate(exp, domain[T], Barycentric())
        @test status(rewind(r, 3)).reason == :rewound
        @test status(rewind(r, 3)).best == 3
        @test !isconverged(rewind(r, 3))

        # Discrete domains report status too.
        r = approximate(exp, pts, Thiele())
        @test isconverged(r)

        # Prescribed poles are a direct solve, so there is no iteration to report.
        r = approximate(x -> 1 / (x^2 + 4), domain[T], [2im, -2im])
        @test isnothing(status(r))
        @test !isconverged(r)
    end

    @testset "Nodes, values, degree for Barycentric" begin
        r = approximate(exp, unit_interval, Barycentric())
        @test length(nodes(r)) == 6
        @test length(weights(r)) == 6
        @test minimum(nodes(r)) ≈ -1
        @test length(values(r)) == 6
        @test minimum(values(r)) ≈ exp(-1)
        @test degree(r) == length(nodes(r)) - 1
        @test degrees(r) == (degree(r), degree(r))
        @test isapprox(r, exp)
        deg, err, zp, allowed, best = get_history(r)
        @test deg[end] == degree(r)
        @test length(deg) == length(err) == length(allowed)
        r = approximate(exp, unit_interval, Barycentric(); allowed=true)
        deg, err, zp, allowed, best = get_history(r)
        @test deg[end] == degree(r)
        @test length(deg) == length(err) == length(allowed)
    end

    @testset "Nodes, values, degree for Thiele" begin
        r = approximate(exp, unit_interval, Thiele())
        @test length(nodes(r)) == 11
        @test length(weights(r)) == 11
        @test minimum(nodes(r)) ≈ -1
        @test length(values(r)) == 11
        @test minimum(values(r)) ≈ exp(-1)
        @test degree(r) == 5
        @test degrees(r) == (5, 5)
        @test isapprox(r, exp)
        deg, err, zp, allowed, best = get_history(r)
        @test deg[end] == degree(r)
        @test length(deg) == length(err) == length(allowed)
        r = approximate(exp, unit_interval, Barycentric(); allowed=true)
        deg, err, zp, allowed, best = get_history(r)
        @test deg[end] == degree(r)
        @test length(deg) == length(err) == length(allowed)
    end

    @testset "Poles, zeros, residues in $T for Barycentric" for T in (Float64, Double64)
        approx(f; kw...) = approximate(f, domain[T], Barycentric(); kw...)
        f = z -> (z+1) * (z+2) / ((z+3) * (z+4))
        r = approx(f)
        pol = poles(r)
        zer = roots(r)
        @test isapprox(sum(pol+zer), -10, rtol=5000*eps(T))

        f = x -> 2/(3 + x) + 5/(x - 2im);  r = approx(f)
        @test isapprox(prod(residues(r)[2]), 10, rtol=sqrt(eps(T)))

        f = x -> sinpi(10x);  r = approx(f);
        zer = roots(r)
        miss = minimum(abs, zer .- 9//10)
        @test miss < 1e3*eps(T)

        f = z -> (z - (3 + 3im))/(z + 2);  r = approx(f)
        pol,zer = poles(r), roots(r)
        @test isapprox(pol[1]*zer[1], -6-6im, rtol=5000eps(T))

        f = x -> exp(exp(x))/(x - 1im // 5); r = approx(f);
        @test minimum(abs.(poles(r) .- 1im // 5)) < 1000eps(T)
    end

    @testset "Poles, zeros, residues for Thiele" begin
        approx(f; kw...) = approximate(f, domain[Float64], Thiele(); kw...)
        f = z -> (z+1) * (z+2) / ((z+3) * (z+4))
        r = approx(f)
        pol = poles(r)
        zer = roots(r)
        @test isapprox(sum(pol + zer), -10, rtol=5000*eps())

        f = x -> 2im / (1.2 + x) + 3 / (x - 1.25im);  r = approx(f)
        @test isapprox(prod(residues(r)[2]), 6im, rtol=1e-13)

        f = x -> sinpi(10x) + x - 9//10;  r = approx(f);
        zer = roots(r)
        miss = minimum(abs, zer .- 9//10)
        @test miss < 1e-7

        f = z -> (z - (3 + 3im))/(z + 2);  r = approx(f)
        pol, zer = poles(r), roots(r)
        @test isapprox(pol[1]*zer[1], -6-6im, rtol=5000*eps())

    end

    @testset "Thiele direct construction" begin
        f = x -> sinpi(x) + x - 9//10;
        x = range(-1, 1, 20);
        r = Thiele(x, f.(x))
        @test maximum(abs(r(x) - f(x)) for x in range(-1,1,1000)) < 1e-10
    end

    @testset "Vertical scaling in $T" for T in (Float64, Double64)
        pts = test_points[T]
        approx(f; kw...) = approximate(f, domain[T], Barycentric(); kw...)
        f = x -> T(10)^50 * sin(x); @test pass(f, approx(f), pts, rtol=2000*eps(T))
        f = x -> T(10)^(-50) * cos(x); @test pass(f, approx(f), pts, rtol=2000*eps(T))
        # TODO: Horizontal scaling is broken, because pole computation uses 1
        #s = T(10)^50
        #f = x -> sin(s * x)
        #@test pass(f, approximate(f, domain[T] / s), pts / s, rtol=2000*eps(T))
    end

     @testset "Low degree" begin
        T = Float64
        tol = 2000*eps(T)
        pts = test_points[T]
        approx(f; kw...) = approximate(f, domain[T], Barycentric(); kw...)
        f = x -> 0; @test pass(f, approx(f, max_iter=1), pts, atol=tol)
        f = x -> x; @test pass(f, approx(f, max_iter=2), pts, atol=tol)
        f = x -> 1im*x; @test pass(f, approx(f, max_iter=2), pts, atol=tol)
        f = x -> x+x^2; @test pass(f, approx(f, max_iter=3), pts, atol=tol)
        f = x -> x+x^3; @test pass(f, approx(f, max_iter=4), pts, atol=tol)
        f = x -> 1/(1.1+x); @test pass(f, approx(f, max_iter=3), pts, atol=tol)
        f = x -> 1/(1+1im*x); @test pass(f, approx(f, max_iter=3), pts, atol=tol)
        f = x -> 1/(3+x+x^2); @test pass(f, approx(f, max_iter=3), pts, atol=tol)
        f = x -> 1/(1.01+x^3); @test pass(f, approx(f, max_iter=4), pts, atol=tol)
    end

    @testset "Interval [$a, $b]" for (a, b) in ((-2, 3), (0, 4), (-2e-4, 0), (-3e3, 5e6))
        pts = range(a, b, 1000)
        approx(f; kw...) = approximate(f, Segment(a, b), Barycentric(); kw...)
        toler(f) = 1000 * eps() * max(b - a, abs(f(a)), abs(f(b)))
        f = x -> 1 / sin(a + (b-a)*1.05im - x); @test pass(f, approx(f), pts, atol=toler(f))
        f = x -> exp(-10/(a + 1.1*(b-a) - x)); @test pass(f, approx(f), pts, atol=toler(f))
    end

    @testset "ClosedInterval from IntervalSets" begin
        pts = test_points[Float64]
        f = x -> exp(x)
        r = approximate(f, -1..1)
        @test RFA.domain(r) == Segment(-1.0, 1.0)
        @test pass(f, r, pts, rtol=3000*eps())

        r_bary = approximate(f, -1..1, Barycentric())
        @test RFA.domain(r_bary) == Segment(-1.0, 1.0)
        @test pass(f, r_bary, pts, rtol=3000*eps())

        g = x -> 1 / (x^2 + 4)
        r_pf = approximate(g, -1..1, [2im, -2im])
        @test RFA.domain(r_pf) == Segment(-1.0, 1.0)
        @test pass(g, r_pf, pts, rtol=3000*eps())

        r_ab = approximate(f, 0.5..2.5)
        @test RFA.domain(r_ab) == Segment(0.5, 2.5)
    end

    @testset "Single-argument call for -1..1" begin
        r = approximate(exp)
        @test RFA.domain(r) == Segment(-1.0, 1.0)
    end
end
