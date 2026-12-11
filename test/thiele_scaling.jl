@testset "Thiele equivalence scalings" verbose=true begin
    # The tail sensitivities hₖ of the stored pairs, computed from the tails in high precision.
    function h_ref(r, z)
        return setprecision(BigFloat, 2048) do
            (; A, B) = RFA.coefficients(r)
            A, B, ζ, zb = big.(A), big.(B), big.(nodes(r)), big(z)
            n = length(A)
            t = Vector{typeof(A[1] * zb)}(undef, n)
            t[n] = A[n]
            for k in n-1:-1:1
                t[k] = A[k] + B[k] * B[k+1] * (zb - ζ[k]) / t[k+1]
            end
            [1 - A[k] / t[k] for k in 1:n-1]
        end
    end
    # (Sample points avoid the nodes, where some tails vanish, and the zeros of r, where the
    # relative sensitivity is infinite.)
    problems = (
        ("real", () -> approximate(x -> tanh(50(x - 0.3)), unit_interval, Thiele(Homogeneous)),
            range(-0.995, 0.995, 400)),
        ("sqrt", () -> approximate(sqrt, Segment(0.0, 1.0), Thiele(Homogeneous)),
            10 .^ range(-15, 0, 600)),
        ("complex", () -> approximate(z -> sin(1 / (1.2 - z)), unit_circle, Thiele(Homogeneous)),
            0.98cispi.(range(0, 2, 400))),
        ("Double64", () -> approximate(exp, Segment{Double64}(-1, 1), Thiele(Homogeneous)),
            range(Double64(-1), 1, 201)),
    )

    @testset "rescaling, $name" for (name, make, X) in problems
        r = get_function(make())
        X = filter(x -> all(!=(x), nodes(r)), X)
        n = length(nodes(r))
        e = [mod(13k, 61) - 30 for k in 1:n]
        rs = RFA.rescale_pairs_pow2(r, e)
        @test RFA.coefficients(rs).A == RFA.coefficients(r).A .* 2.0 .^ e
        @test rs.(X) == r.(X)
        @test evaluate(rs, collect(X)) == evaluate(r, collect(X))
        @test weights(rs) == weights(r)
        # with the factors given
        @test RFA.coefficients(RFA.rescale_pairs(r, 2.0 .^ e)).B == RFA.coefficients(rs).B
        # the stored pair normalization is recovered exactly
        (; A, B) = RFA.coefficients(RFA.normalize_pairs(rs))
        @test A == RFA.coefficients(r).A && B == RFA.coefficients(r).B
        # the rescaled fraction is a copy
        RFA.add_node!(rs, X[3], r(X[3]))
        @test length(nodes(r)) == n
        # the classic form is converted
        rc = Thiele(nodes(r), values(r), weights(r))
        @test RFA.normalize_pairs(rc).coeffs isa Homogeneous
        @test pass(RFA.normalize_pairs(rc), r, X; rtol=1e-12)
    end

    @testset "units normalization, $name" for (name, make, X) in problems
        r = get_function(make())
        F, L = 3.0, 0.7
        ru = RFA.units_normalization(r; F, L)
        (; A, B) = RFA.coefficients(ru)
        F2, L2 = 2.0, 0.5    # rounded down to powers of 2
        @test B[1] == 1 / F2
        @test all(k -> B[k] * B[k+1] == 1 / L2, 1:length(B)-1)
        @test isapprox(A ./ B, weights(r); rtol=1e-14)
        @test pass(ru, r, X; rtol=1e-12)
        # the defaults
        ru = RFA.units_normalization(r)
        (; B) = RFA.coefficients(ru)
        @test all(k -> B[k] * B[k+1] == B[1] * B[2], 1:length(B)-1)
        @test pass(ru, r, X; rtol=1e-12)
    end

    @testset "invariants, $name" for (name, make, X) in problems
        r = get_function(make())
        X = filter(x -> all(!=(x), nodes(r)), X)
        n = length(nodes(r))
        w = weights(r)
        rs = RFA.rescale_pairs_pow2(r, [mod(13k, 61) - 30 for k in 1:n])
        # κₖ and |wₖwₖ₊₁|
        @test all(RFA.kappa(rs, x) == RFA.kappa(r, x) for x in X)
        @test isapprox(RFA.kappa(r, X[5]), [(X[5] - nodes(r)[k]) / (w[k] * w[k+1]) for k in 1:n-1]; rtol=1e-13)
        @test RFA.length_scales(rs) == RFA.length_scales(r)
        @test isapprox(RFA.length_scales(r), [abs(w[k] * w[k+1]) for k in 1:n-1]; rtol=1e-14)
        # The classic form gives the same values, up to the rounding of wₖ = Aₖ/Bₖ.
        rc = Thiele(nodes(r), values(r), w)
        @test isapprox(RFA.kappa(rc, X[5]), RFA.kappa(r, X[5]); rtol=1e-13)
        # Generic scalings add one rounding per coefficient.
        c = [(-1.3 + 0.4im)^mod(k, 7) for k in 1:n]
        @test isapprox(RFA.kappa(RFA.rescale_pairs(r, c), X[5]), RFA.kappa(r, X[5]); rtol=1e-13)
        # hₖ
        @test all(RFA.tail_sensitivities(rs, x) == RFA.tail_sensitivities(r, x) for x in X)
        # The product |h₁⋯hₖ| is the relative sensitivity of r to the tail below level k. Deep
        # tails can be computed with large relative errors, but only where r is insensitive
        # to them, so the products are accurate wherever they matter.
        worst = 0.0
        for x in X[1:10:end]
            P, Pref = cumprod(abs.(RFA.tail_sensitivities(r, x))), cumprod(abs.(h_ref(r, x)))
            keep = Pref .>= 1e-10
            any(keep) && (worst = max(worst, maximum(@. abs(P[keep] / Pref[keep] - 1))))
        end
        @test worst < 1e-6
    end

    @testset "spread and centering, $name" for (name, make, X) in problems
        r = get_function(make())
        X = filter(x -> all(!=(x), nodes(r)), X)
        n = length(nodes(r))
        rs = RFA.rescale_pairs_pow2(r, [mod(13k, 61) - 30 for k in 1:n])
        @test isapprox(RFA.spread(rs, X), RFA.spread(r, X); atol=1e-10)
        rc = RFA.center(r, X)
        lo, hi = RFA.level_ranges(rc, X)
        @test all(@. abs(lo + hi) / 2 <= 0.16)    # half a binade
        @test isapprox(hi .- lo, RFA.spread(r, X); atol=1e-10)
        @test rc.(X) == r.(X)
        @test evaluate(rc, collect(X)) == evaluate(r, collect(X))
        (; A, B) = RFA.coefficients(RFA.normalize_pairs(rc))
        @test A == RFA.coefficients(r).A && B == RFA.coefficients(r).B
    end

    @testset "spread prediction" begin
        # For a branch point, the spread is large and the residual formula predicts it well.
        r = get_function(approximate(sqrt, Segment(0.0, 1.0), Thiele(Homogeneous)))
        X = 10 .^ range(-15, 0, 600)
        sp = RFA._denominator_spread(r, X)
        @test sp > 300
        @test isapprox(RFA.predicted_spread(r, X), sp; rtol=0.02)
        @test maximum(RFA.spread(r, X)) ≈ sp rtol=0.01
    end
end
