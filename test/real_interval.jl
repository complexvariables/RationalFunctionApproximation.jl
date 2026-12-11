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
        rh = Thiele(x, f.(x), Homogeneous)
        @test rh.coeffs isa Homogeneous
        @test maximum(abs(rh(x) - f(x)) for x in range(-1,1,1000)) < 1e-10
    end

    @testset "Thiele coefficient forms" begin
        f = x -> tanh(5(x - 0.3))
        pts = range(-1, 1, 101)
        @test Thiele().coeffs isa InverseDifferences
        @test Thiele(InverseDifferences).coeffs isa InverseDifferences
        @test Thiele(Homogeneous).coeffs isa Homogeneous
        rc = get_function(approximate(f, unit_interval))
        rh = get_function(approximate(f, unit_interval, Thiele(Homogeneous)))
        @test rc.coeffs isa InverseDifferences
        @test rh.coeffs isa Homogeneous
        @test get_function(approximate(f, collect(pts), Thiele(Homogeneous))).coeffs isa Homogeneous
        @test sprint(show, rc) == "Thiele{Float64, Float64} rational of type $(degrees(rc))"
        @test sprint(show, rh) == "Thiele{Float64, Float64, Homogeneous} rational of type $(degrees(rh))"
        # operations keep the form
        @test copy(rh).coeffs isa Homogeneous
        @test convert(Float32, rh).coeffs isa Homogeneous{Float32}
        @test all(op -> op.coeffs isa Homogeneous, (rh + 2, -rh, rh * 3, rh * 0))
        @test isreal(rh) && !isreal(rh * 1im)
        # the stored coefficients, for either form, rebuild the fraction exactly
        @test RFA.coefficients(rc) isa InverseDifferences
        @test RFA.coefficients(rc).w == weights(rc)
        @test RFA.coefficients(approximate(f, unit_interval, Thiele(Homogeneous))) isa Homogeneous
        for r in (rc, rh)
            r2 = Thiele(nodes(r), values(r), RFA.coefficients(r))
            @test typeof(r2) == typeof(r)
            @test r2.(pts) == r.(pts)
        end
        # The forms construct their coefficients differently, so they agree only to rounding.
        @test degrees(rh) == degrees(rc)
        @test nodes(rh)[1:8] == nodes(rc)[1:8]
        @test isapprox(weights(rh)[1:8], weights(rc)[1:8]; rtol=1e-12)
        @test pass(rh, rc, pts; rtol=1e-12)
        @test pass(rh * 3, rc * 3, pts; rtol=1e-12)
        # the pair normalization
        (; A, B) = RFA.coefficients(rh)
        @test all(@. 1 <= max(abs(A), abs(B)) < 2)
        @test weights(rh) == A ./ B
        # construction methods: projective by default for the homogeneous form only
        @test RFA.default_weight_method(rc.coeffs) == Classic()
        @test RFA.default_weight_method(rh.coeffs) == OneDiv()
        x = collect(range(-1, 1, 9))
        rd = Thiele(x, exp.(x), Homogeneous)
        @test rd.coeffs isa Homogeneous
        @test pass(rd, Thiele(x, exp.(x)), pts; rtol=1e-12)
        try
            set_weight_method(Classic())
            r2 = Base.invokelatest(Thiele, x, exp.(x), Homogeneous)
            @test pass(r2, rd, pts; rtol=1e-12)
            (; A, B) = RFA.coefficients(r2)
            @test all(@. 1 <= max(abs(A), abs(B)) < 2)
        finally
            set_weight_method()
        end
        @test Base.invokelatest(RFA.default_weight_method, rh.coeffs) == OneDiv()
    end

    # An infinite coefficient (B = 0) is a valid last coefficient of the homogeneous form, but
    # adding a node after it is a breakdown.
    @testset "Thiele infinite coefficient, $T" for T in (Float64, ComplexF64)
        x, y = T[0, 1, 2], T[1, 3, 5]    # y = 1 + 2x, so the third inverse difference is ∞
        @test isnan(Thiele(x, y)(T(0.5)))
        @testset "with $method" for method in (OneDiv(), Classic())
            r = Thiele(x[1:2], y[1:2], Homogeneous)
            RFA.add_node!(r, x[3], y[3], method)
            (; A, B) = RFA.coefficients(r)
            @test iszero(B[3]) && isone(A[3])
            @test isinf(weights(r)[3])
            @test r(T(0.5)) ≈ 2 && r(T(3)) ≈ 7
            @test evaluate(r, T[0.5, 3]) ≈ [2, 7]
            @test evaluate(r, T(0.5), Classic()) ≈ 2
            @test derivative(r)(T(0.7)) ≈ 2
            @test isinf(r(Inf))
            @test roots(r) ≈ [-0.5]
            @test isempty(poles(r))
            # Every continuation is degenerate, whether or not the new point is on the line.
            @testset "then adding $y4 with $m" for y4 in (10, 7), m in (OneDiv(), Classic())
                @test_throws RFA.NaNException RFA.add_node!(copy(r), T(3), T(y4), m)
            end
        end
        @test Thiele(x, y, Homogeneous)(T(0.5)) ≈ 2
        # the same breakdown in the classic form
        r = Thiele(x[1:2], y[1:2])
        RFA.add_node!(r, x[3], y[3], Classic())
        @test isinf(weights(r)[3])
        @test all(m -> (try RFA.add_node!(copy(r), T(3), T(10), m); false catch e; e isa RFA.NaNException end),
            (OneDiv(), Classic()))
        # the pair (0, 0) is a breakdown
        r = Thiele(x[1:1], y[1:1], Homogeneous)
        @test_throws RFA.NaNException RFA.add_node!(r, x[1], y[1])
    end

    # A zero coefficient makes the node before it unattainable, but construction continues.
    # (Not for the classic form in complex arithmetic: it reaches 0 through an intermediate
    # inverse difference 2/0, and complex division by zero gives NaN, not Inf.)
    @testset "Thiele zero coefficient, $T, $form" for (T, form) in
        ((Float64, InverseDifferences), (Float64, Homogeneous), (ComplexF64, Homogeneous))
        x, y = T[0, 1, 2, 3], T[1, 3, 1, 4]    # y₁ = y₃, so the third inverse difference is 0
        r = Thiele(x[1:3], y[1:3], form)
        @test iszero(weights(r)[3])
        @test r(T(0.5)) ≈ 1 && r(T(2.5)) ≈ 1    # the constant 1 misses the node at 1
        RFA.add_node!(r, x[4], y[4])
        @test r.(x) ≈ y
        @test r(T(0.5)) ≈ 13 / 7
    end

    # Rescaling the pair (Aₖ, Bₖ) of homogeneous coefficients is an equivalence transformation.
    @testset "Thiele equivalence transformations, $name" for (name, make, pts) in (
        ("real", () -> approximate(x -> tanh(5(x - 0.3)), unit_interval, Thiele(Homogeneous)), range(-1, 1, 101)),
        ("complex", () -> approximate(z -> sin(1 / (1.2 - z)), unit_circle, Thiele(Homogeneous)), 0.9cispi.(range(0, 2, 61))),
        ("Double64", () -> approximate(exp, Segment{Double64}(-1, 1), Thiele(Homogeneous)), range(Double64(-1), 1, 101)),
        )
        r = get_function(make())
        (; A, B) = RFA.coefficients(r)
        n = length(A)
        @test all(@. 1 <= max(abs(A), abs(B)) < 2)

        # Scaling by powers of 2 is exact, so nothing computed from the fraction may change.
        c = [2.0^(mod(7k, 41) - 20) for k in 1:n]
        rs = Thiele(nodes(r), values(r), A .* c, B .* c)
        @test weights(rs) == weights(r)
        @test rs.(pts) == r.(pts)
        @test evaluate(rs, collect(pts)) == evaluate(r, collect(pts))
        @test [evaluate(rs, z, Classic()) for z in pts] == [evaluate(r, z, Classic()) for z in pts]
        @test rs(Inf) == r(Inf)
        @test derivative(rs, [1, 2]).(pts) == derivative(r, [1, 2]).(pts)
        @test residues(rs) == residues(r)
        @test (rs + 2.5).(pts) == (r + 2.5).(pts)
        @test (-rs).(pts) == (-r).(pts)
        @test (rs * 3.7).(pts) == (r * 3.7).(pts)
        @testset "adding a node with $method" for method in (Classic(), OneDiv())
            r1, r2 = copy(r), copy(rs)
            RFA.add_node!(r1, pts[4], 0.5, method)
            RFA.add_node!(r2, pts[4], 0.5, method)
            @test weights(r2)[end] == weights(r1)[end]
            @test r2.(pts) == r1.(pts)
        end

        # Other scalings are equivalences too, up to rounding.
        c = [(-1.3 + 0.4im)^mod(k, 7) for k in 1:n]
        rs = Thiele(nodes(r), values(r), A .* c, B .* c)
        @test pass(r, rs, pts; rtol=1e-12)
        @test pass(z -> evaluate(r, z, Classic()), z -> evaluate(rs, z, Classic()), pts; rtol=1e-12)
        @test isapprox(evaluate(rs, collect(pts)), evaluate(r, collect(pts)); rtol=1e-12)
        @test isapprox(derivative(rs).(pts), derivative(r).(pts); rtol=1e-10)
        ζ, res = residues(r)
        ζs, ress = residues(rs)    # the complex pencil may order the poles differently
        idx = [argmin(abs.(ζs .- p)) for p in ζ]
        # The pencil is built from the pairs, so these scalings change it. Poles that cluster
        # at a singularity (here the essential one at 1.2) are ill-conditioned eigenvalues.
        @test isapprox(ζs[idx], ζ; rtol=1e-8)
        @test isapprox(ress[idx], res; rtol=1e-6)
        # (The new node makes a nearly singular fraction, so compare the new weight itself.)
        for method in (Classic(), OneDiv())
            r1, r2 = copy(r), copy(rs)
            RFA.add_node!(r1, pts[4], 0.5, method)
            RFA.add_node!(r2, pts[4], 0.5, method)
            @test weights(r2)[end] ≈ weights(r1)[end] rtol=1e-13
        end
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
