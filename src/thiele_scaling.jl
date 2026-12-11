#####
##### Equivalence scalings of Thiele fractions
#####

# Scaling the homogeneous pair (Aₖ, Bₖ) by a nonzero sₖ is an equivalence transformation: it
# scales the tail that starts at level k by sₖ and leaves the value of the fraction unchanged.
# Scalings by powers of 2 are exact, and the recurrences for evaluation and construction
# commute with them exactly (barring underflow and overflow), so a fraction can be rescaled
# for one purpose without affecting accuracy.
#
# This file holds the operations on those scalings (rescaling, the pair normalization, the
# units normalization, and centering the range of the evaluation states over sample points)
# and quantities that every equivalent fraction shares (κₖ, hₖ, and the spread of each level
# state). Everything here is internal.
#
# Levels. The pair recurrence of `_evaluate_numden` incorporates the pairs from the last to
# the first. The level-k state is the pair (a, b) just after pair k is incorporated:
#   level n:        (Aₙ, Bₙ₋₁Bₙ(z - zₙ₋₁))   (or (A₁, B₁) when n = 1)
#   level k:        (Aₖa + b, Bₖ₋₁Bₖ(z - zₖ₋₁)a)  from the level-(k+1) state (a, b)
#   level 1:        (A₁a + b, B₁a), whose ratio is r(z).
# Scaling pair j by sⱼ multiplies the first component of the level-k state by sₖ⋯sₙ, and the
# second by that and sₖ₋₁ as well.

# The homogeneous coefficients of either form, as a new object.
_homogeneous(c::InverseDifferences) = _from_weights(Homogeneous, copy(c.w))
_homogeneous(c::Homogeneous) = copy(c)

# A fraction with the same nodes and values (copied, so that the two do not share storage)
# and the coefficients c.
_with_coeffs(r::Thiele, c::ThieleCoefficients) = Thiele(copy(nodes(r)), copy(values(r)), c)

"""
    rescale_pairs(c::Homogeneous, s)
    rescale_pairs(r::Thiele, s)

Scale the pair ``(A_k, B_k)`` by `s[k]`, an equivalence transformation that leaves the value of
the fraction unchanged. This is exact if every `s[k]` is a power of 2; otherwise it adds one
rounding to each stored number. A fraction in the [`InverseDifferences`](@ref) form is first
converted to the [`Homogeneous`](@ref) form. Internal.
"""
function rescale_pairs(c::Homogeneous{S}, s::AbstractVector) where {S}
    @assert length(s) == length(c)
    # Keep a real scaling in the real type of the coefficients, e.g. Float32.
    s = eltype(s) <: Real ? real(S).(s) : s
    return Homogeneous(c.A .* s, c.B .* s)
end
rescale_pairs(r::Thiele, s) = _with_coeffs(r, rescale_pairs(_homogeneous(r.coeffs), s))

"""
    rescale_pairs_pow2(c::Homogeneous, e)
    rescale_pairs_pow2(r::Thiele, e)

Scale the pair ``(A_k, B_k)`` by ``2^{e_k}``, exactly, for integers `e`. Unlike
[`rescale_pairs`](@ref), the factors themselves need not be representable. Internal.
"""
function rescale_pairs_pow2(c::Homogeneous, e::AbstractVector{<:Integer})
    @assert length(e) == length(c)
    return Homogeneous(_ldexp.(c.A, e), _ldexp.(c.B, e))
end
rescale_pairs_pow2(r::Thiele, e) = _with_coeffs(r, rescale_pairs_pow2(_homogeneous(r.coeffs), e))

_ldexp(x::Real, e::Integer) = ldexp(x, e)
_ldexp(x::Complex, e::Integer) = complex(ldexp(real(x), e), ldexp(imag(x), e))

"""
    normalize_pairs(c::Homogeneous)
    normalize_pairs(r::Thiele)

The pair normalization, in which the homogeneous form stores its coefficients: each pair is
scaled by a power of 2 so that ``\\max(|A_k|, |B_k|) \\in [1, 2)``. Internal.
"""
function normalize_pairs(c::Homogeneous)
    A, B = similar(c.A), similar(c.B)
    for k in eachindex(A)
        A[k], B[k] = _normalize_pair(c.A[k], c.B[k])
    end
    return Homogeneous(A, B)
end
normalize_pairs(r::Thiele) = _with_coeffs(r, normalize_pairs(_homogeneous(r.coeffs)))

# The power of 2 nearest to x > 0 from below; 1 for zero or a non-finite x.
_pow2(x::Real) = (iszero(x) || !isfinite(x)) ? one(x) : ldexp(one(x), exponent(x))

"""
    units_normalization(r::Thiele; F, L)

The equivalent fraction with denominators ``B_k = 1/F`` for odd ``k`` and ``B_k = F/L`` for
even ``k``, so that every partial numerator ``B_k B_{k+1} (z - z_k)`` is ``(z - z_k)/L`` and every
tail is dimensionless. This is the same as interpolating ``f/F`` in the variable ``z/L``. By
default `F` is the largest magnitude of the values and `L` the largest distance from a node to
their mean. Both are rounded down to powers of 2, so each new coefficient ``w_k B_k`` is exact
given ``w_k``. An infinite coefficient keeps the pair ``(1, 0)``. Internal.
"""
function units_normalization(r::Thiele;
    F::Real = maximum(abs, values(r)),
    L::Real = maximum(z -> abs(z - sum(nodes(r)) / length(nodes(r))), nodes(r)),
    )
    c = _homogeneous(r.coeffs)
    R = real(eltype(c))
    F, L = _pow2(R(F)), _pow2(R(L))
    A, B = similar(c.A), similar(c.B)
    for k in eachindex(A)
        if iszero(c.B[k])
            A[k], B[k] = c.A[k], c.B[k]
        else
            B[k] = isodd(k) ? inv(F) : F / L
            A[k] = (c.A[k] / c.B[k]) * B[k]
        end
    end
    return _with_coeffs(r, Homogeneous(A, B))
end

#####
##### Quantities shared by all equivalent fractions
#####

"""
    kappa(r::Thiele, z)

The invariants ``\\kappa_k(z) = (z - z_k) / (w_k w_{k+1})``, for ``k = 1, …, n-1``. Every
equivalent fraction gives the same values, which are dimensionless. In the unit-denominator
form, ``r = w_1 (1 + \\kappa_1/(1 + \\kappa_2/(1 + \\cdots)))``. Internal.
"""
function kappa(r::Thiele, z::Number)
    c, ζ = r.coeffs, nodes(r)
    # (_ratio gives Inf rather than the NaN of complex division for a zero coefficient.)
    return [_ratio((denom(c, k) * denom(c, k+1)) * (z - ζ[k]), numer(c, k) * numer(c, k+1))
            for k in 1:length(c)-1]
end

"""
    length_scales(r::Thiele)

The magnitudes ``|w_k w_{k+1}|``, for ``k = 1, …, n-1``: the intrinsic length scales of the
fraction, shared by all equivalent fractions. Internal.
"""
function length_scales(r::Thiele)
    c = r.coeffs
    return [abs(numer(c, k) * numer(c, k+1)) / abs(denom(c, k) * denom(c, k+1) * 1)
            for k in 1:length(c)-1]
end

"""
    tail_sensitivities(r::Thiele, z)

The invariants ``h_k(z) = 1 - w_k / t_k(z)``, for ``k = 1, …, n-1``, where ``t_k`` is the tail
of the fraction that starts at ``w_k``. A relative error in ``t_{k+1}`` is multiplied by
``-h_k`` in ``t_k``, so the relative sensitivity of ``r(z)`` to the tail at level ``k+1`` is
``|h_1 h_2 \\cdots h_k|``; that product weights both the rounding error committed at that level
and the effect of truncating the fraction there. Computed in one pass of the pair recurrence,
with exact rescaling, so it neither underflows nor overflows. Internal.
"""
function tail_sensitivities(r::Thiele, z::Number)
    c, ζ = r.coeffs, nodes(r)
    n = length(c)
    h = Vector{typeof(float(numer(c, 1) * z))}(undef, max(n - 1, 0))
    n == 1 && return h
    a = numer(c, n) * one(z)
    b = (denom(c, n-1) * denom(c, n)) * (z - ζ[n-1])
    bounds = _rescaling_bounds(a + b)
    # From the level-(k+1) state (a, b), hₖ = b / (Aₖa + b).
    for k in n-1:-1:1
        t = numer(c, k) * a + b
        h[k] = _ratio(b, t)
        k == 1 && break
        b = a * ((denom(c, k-1) * denom(c, k)) * (z - ζ[k-1]))
        a = t
        m = _mag(a) + _mag(b)
        if !_in_range(m, bounds)
            s = _rescaling(a, m)
            a *= s
            b *= s
        end
    end
    return h
end

# log₂ of the magnitude of each level state at z (entry k for level k), and of |denominator| at
# level 1. Every state is normalized by an exact power of 2, so nothing underflows; the
# exponents removed are accumulated.
function _state_logs!(L, c, ζ, z)
    n = length(c)
    _log2(x, acc) = iszero(x) ? -Inf : acc + log2(Float64(abs(x)))
    if n == 1
        a, b = numer(c, 1) * one(z), denom(c, 1) * one(z)
        L[1] = max(_log2(a, 0), _log2(b, 0))
        return _log2(b, 0)
    end
    a = numer(c, n) * one(z)
    b = (denom(c, n-1) * denom(c, n)) * (z - ζ[n-1])
    acc = 0
    for k in n:-1:1
        if k < n
            t = numer(c, k) * a + b
            b = k > 1 ? a * ((denom(c, k-1) * denom(c, k)) * (z - ζ[k-1])) : denom(c, 1) * a
            a = t
        end
        m = max(abs(a), abs(b))
        if iszero(m) || !isfinite(m)
            L[k] = iszero(m) ? -Inf : Inf
            continue
        end
        e = exponent(m)
        a, b = _ldexp(a, -e), _ldexp(b, -e)
        acc += e
        # The measured magnitude is max(|a|, |b/Bₖ₋₁|) below level 1, which every equivalence
        # scales by one factor (b alone carries an extra factor from pair k-1), and
        # max(|a|, |b|) at level 1, the numerator and denominator.
        ℓb = _logabs(b) - (k > 1 ? _logabs(denom(c, k-1)) : 0.0)
        L[k] = acc + max(_logabs(a), isnan(ℓb) ? -Inf : ℓb)
    end
    return _log2(b, acc)
end
_logabs(x::Number) = log2(Float64(abs(x)))
_logabs(::One) = 0.0

"""
    level_ranges(r::Thiele, X)

For each level ``k`` of the pair recurrence, the least and greatest ``\\log_{10}`` of the
magnitude of the level state over the points `X`, as vectors `(lo, hi)`. Entry ``k`` is the
state ``(a, b)`` just after the pair ``(A_k, B_k)`` is incorporated, measured as
``\\max(|a|, |b/B_{k-1}|)``; entry 1 is the final numerator–denominator pair, measured as
``\\max(|a|, |b|)``. Rescaling the pairs by constants multiplies each measured magnitude by one
factor, so it shifts these ranges but does not change their widths. Internal.
"""
function level_ranges(r::Thiele, X)
    c, ζ = r.coeffs, nodes(r)
    n = length(c)
    lo, hi, L = fill(Inf, n), fill(-Inf, n), Vector{Float64}(undef, n)
    for z in X
        _state_logs!(L, c, ζ, z)
        lo .= min.(lo, L)
        hi .= max.(hi, L)
    end
    return lo .* log10(2), hi .* log10(2)
end

"""
    spread(r::Thiele, X)

The spread over the points `X` of each level state: the width, in decades, of the range of
its magnitude. Every fraction equivalent to `r` by constant scalings has the same spread. If it
exceeds the exponent range of the floating-point type (about 616 decades for `Float64`), no
constant scaling can keep the states in range, and evaluation has to rescale as it goes, as
the evaluation kernels do. Internal.
"""
function spread(r::Thiele, X)
    lo, hi = level_ranges(r, X)
    return hi .- lo
end

# The spread of log₁₀|q| over X, where r = p/q from the pair recurrence.
function _denominator_spread(r::Thiele, X)
    c, ζ = r.coeffs, nodes(r)
    L = Vector{Float64}(undef, length(c))
    ℓ = [_state_logs!(L, c, ζ, z) for z in X]
    return (maximum(ℓ) - minimum(ℓ)) * log10(2)
end

"""
    predicted_spread(r::Thiele, X)

The estimate ``\\tfrac12 \\operatorname{spread}_X(\\omega_{n-1})`` of the spread of the
denominator over the points `X`, where ``\\omega_{n-1}(z) = \\prod_{j<n} (z - z_j)``. It is
derived from the residual formula, assuming that greedy node selection keeps the error roughly
level over `X`. Internal.
"""
function predicted_spread(r::Thiele, X)
    ζ = nodes(r)
    ℓ = [sum(j -> log10(abs(z - ζ[j])), 1:length(ζ)-1; init=0.0) for z in X]
    return (maximum(ℓ) - minimum(ℓ)) / 2
end

"""
    center(r::Thiele, X; passes=4)

The equivalent fraction, rescaled exactly by powers of 2, in which the range of every level
state over the points `X` is centered on ``10^0`` as nearly as possible. Rescaling pair ``k``
by ``s_k`` multiplies the measured states at level ``k`` and below by ``s_k``, so the scalings
follow directly from the midpoints of the ranges. A second pass changes nothing unless a state
is zero or not finite. Evaluation is unchanged, to the last bit. Internal.
"""
function center(r::Thiele, X; passes::Integer=2)
    c = _homogeneous(r.coeffs)
    ζ = nodes(r)
    n = length(c)
    for _ in 1:passes
        lo, hi = level_ranges(Thiele(ζ, values(r), c), X)
        mid = (lo .+ hi) ./ 2
        any(!isfinite, mid) && break
        # The state at level k is scaled by sₖ⋯sₙ = 2^Eₖ, which should be about 10^(-midₖ).
        # Rounding Eₖ rather than each sₖ keeps the rounding errors from accumulating.
        E = [round(Int, -mid[k] / log10(2)) for k in 1:n]
        e = [E[k] - (k < n ? E[k+1] : 0) for k in 1:n]
        all(iszero, e) && break
        c = rescale_pairs_pow2(c, e)
    end
    return _with_coeffs(r, c)
end
