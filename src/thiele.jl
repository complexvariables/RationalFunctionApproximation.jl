#####
##### Coefficient forms
#####

"""
    ThieleCoefficients{S}

Abstract supertype for the ways a [`Thiele`](@ref) fraction stores its continued-fraction
coefficients: [`InverseDifferences`](@ref) (the default) and [`Homogeneous`](@ref).
"""
abstract type ThieleCoefficients{S} end

"""
    InverseDifferences

The classic storage of [`Thiele`](@ref) coefficients, as the inverse differences ``w_k``:

```math
r(z) = w_1 + \\cfrac{z - z_1}{w_2 + \\cfrac{z - z_2}{w_3 + \\cdots}}.
```

This is the default. Select it explicitly with `Thiele(InverseDifferences)`.
"""
struct InverseDifferences{S} <: ThieleCoefficients{S}
    w::Vector{S}
end

"""
    Homogeneous

Storage of [`Thiele`](@ref) coefficients in homogeneous form, as pairs ``(A_k, B_k)`` with
ratios ``w_k = A_k / B_k``, so that

```math
B_1 r(z) = A_1 + \\cfrac{B_1 B_2 (z - z_1)}{A_2 + \\cfrac{B_2 B_3 (z - z_2)}{A_3 + \\cdots}}.
```

Rescaling a pair ``(A_k, B_k)`` is an equivalence transformation of the continued fraction.
It changes the scale of the tail that starts at level ``k``, but not the value of ``r``.
Select this form with `Thiele(Homogeneous)`, e.g. `approximate(f, domain, Thiele(Homogeneous))`.

New coefficients are computed as pairs without forming their ratio (see
[`OneDiv`](@ref); [`Classic`](@ref) construction remains available through
[`set_weight_method`](@ref)). Each pair is stored scaled by a power of 2 so that
``\\max(|A_k|, |B_k|) \\in [1, 2)``.

A pair with ``B_k = 0`` is an infinite coefficient, which truncates the tail at level ``k``;
i.e., the fraction equals the one before the last node was added. Adding a node after an
infinite coefficient is a breakdown, as is a new pair ``(0, 0)``. A pair with ``A_k = 0``
makes the node ``z_{k-1}`` unattainable, but the construction can continue past it.
"""
struct Homogeneous{S} <: ThieleCoefficients{S}
    A::Vector{S}
    B::Vector{S}
    function Homogeneous{S}(A::Vector{S}, B::Vector{S}) where {S}
        @assert length(A) == length(B)
        return new{S}(A, B)
    end
end
Homogeneous(A::Vector{S}, B::Vector{S}) where {S} = Homogeneous{S}(A, B)

# The kernels read coefficient k as the pair (numer, denom). For the classic form the
# denominator is `One()`, which the compiler removes, so those kernels cost nothing extra.
struct One end
Base.:*(::One, x::Number) = x
Base.:*(x::Number, ::One) = x
Base.:*(::One, ::One) = One()
Base.:/(x::Number, ::One) = x
Base.iszero(::One) = false
Base.broadcastable(o::One) = Ref(o)

numer(c::InverseDifferences, k) = @inbounds c.w[k]
denom(::InverseDifferences, k) = One()
numer(c::Homogeneous, k) = @inbounds c.A[k]
denom(c::Homogeneous, k) = @inbounds c.B[k]

Base.eltype(::ThieleCoefficients{S}) where {S} = S

Base.length(c::InverseDifferences) = length(c.w)
Base.copy(c::InverseDifferences) = InverseDifferences(copy(c.w))
Base.isreal(c::InverseDifferences) = isreal(c.w)
weights(c::InverseDifferences) = c.w

Base.length(c::Homogeneous) = length(c.A)
Base.copy(c::Homogeneous) = Homogeneous(copy(c.A), copy(c.B))
Base.isreal(c::Homogeneous) = isreal(c.A) && isreal(c.B)
weights(c::Homogeneous) = _ratio.(c.A, c.B)
# A/B, but Inf (rather than the NaN of complex division) for an infinite coefficient
_ratio(A, B) = iszero(B) && !iszero(A) ? oftype(A / one(B), Inf) : A / B

# The form as a selector type (`InverseDifferences` or `Homogeneous`).
_form(::InverseDifferences) = InverseDifferences
_form(::Homogeneous) = Homogeneous

# Apply `f` to every stored number, e.g. to change the element type.
_map(f, c::InverseDifferences) = InverseDifferences(map(f, c.w))
_map(f, c::Homogeneous) = Homogeneous(map(f, c.A), map(f, c.B))
_convert(::Type{S}, c::InverseDifferences) where {S} = InverseDifferences(convert(Vector{S}, c.w))
_convert(::Type{S}, c::Homogeneous) where {S} = Homogeneous(convert(Vector{S}, c.A), convert(Vector{S}, c.B))

# Scale the pair (P, Q) by a power of 2, so that max(|P|, |Q|) ∈ [1, 2). A pair that is
# zero or not finite is left alone.
function _normalize_pair(P, Q)
    m = max(abs(P), abs(Q))
    (iszero(m) || !isfinite(m)) && return P, Q
    s = ldexp(one(m), -exponent(m))
    return P * s, Q * s
end

# Coefficients of each form from inverse differences (infinity becomes the pair (1, 0))
_from_weights(::Type{InverseDifferences}, w::Vector) = InverseDifferences(w)
function _from_weights(::Type{Homogeneous}, w::Vector)
    A, B = similar(w), similar(w)
    for k in eachindex(w)
        A[k], B[k] = _normalize_pair(_as_pair(w[k])...)
    end
    return Homogeneous(A, B)
end
_as_pair(w) = isinf(w) ? (one(w), zero(w)) : (w, one(w))

# Whether adding the coefficient P/Q is a breakdown of the construction. An infinite
# coefficient (Q = 0 in the homogeneous form) means that the previous fraction already
# interpolates the new node; the fraction is valid, and equals the previous one. But the
# continuation past it is not: the next coefficient is forced to be 0 whatever the data, and
# the fraction is 0/0 at every point. So adding a node after an infinite coefficient is a
# breakdown, as is a new pair (0, 0) or a NaN. (The greedy choice of nodes never produces an
# infinite coefficient: it picks a point of largest error, and the error at such a node is 0.)
_isbreakdown(c::InverseDifferences, P, Q) = isnan(P / Q) || _ends_infinite(c)
_isbreakdown(c::Homogeneous, P, Q) =
    isnan(P) || isnan(Q) || (iszero(P) && iszero(Q)) || (isinf(P) && isinf(Q)) || _ends_infinite(c)
_ends_infinite(c::InverseDifferences) = !isempty(c.w) && isinf(last(c.w))
_ends_infinite(c::Homogeneous) = !isempty(c.B) && iszero(last(c.B))

# Append the coefficient with inverse difference P/Q.
_push!(c::InverseDifferences, P, Q) = (push!(c.w, P / Q); c)
function _push!(c::Homogeneous{S}, P, Q) where {S}
    P, Q = convert(S, P), convert(S, Q)
    if isinf(P)    # from the classic construction: an infinite coefficient
        P, Q = one(S), zero(S)
    end
    P, Q = _normalize_pair(P, Q)
    push!(c.A, P)
    push!(c.B, Q)
    return c
end

# The value at infinity, for an odd number of nodes, is the sum of the odd-indexed weights.
_sum_odd(c::InverseDifferences) = sum(c.w[1:2:end])
_sum_odd(c::Homogeneous) = sum(_ratio.(c.A[1:2:end], c.B[1:2:end]))

# Scalar operations on the coefficients:
# r + s adds s to the first weight
_add(c::InverseDifferences, s) = InverseDifferences([c.w[1] + s; c.w[2:end]])
_add(c::Homogeneous, s) = Homogeneous([c.A[1] + s * c.B[1]; c.A[2:end]], copy(c.B))
# -r negates all weights
_negate(c::InverseDifferences) = InverseDifferences(-c.w)
_negate(c::Homogeneous) = Homogeneous(-c.A, copy(c.B))
# r * s scales the odd weights by s and the even ones by 1/s
function _scale(c::InverseDifferences, s, ::Type{S}) where {S}
    w = Vector{S}(undef, length(c))
    w[1:2:end] .= c.w[1:2:end] * s
    w[2:2:end] .= c.w[2:2:end] / s
    return InverseDifferences(w)
end
function _scale(c::Homogeneous, s, ::Type{S}) where {S}
    A = Vector{S}(undef, length(c))
    A[1:2:end] .= c.A[1:2:end] * s
    A[2:2:end] .= c.A[2:2:end] / s
    return Homogeneous(A, convert(Vector{S}, copy(c.B)))
end

#####
##### Thiele type
#####

"""
    Thiele (type)

Thiele continued-fraction representation of a rational function. Aliased as `TCF`.

The coefficients are stored in one of the forms [`InverseDifferences`](@ref) (the default)
or [`Homogeneous`](@ref). To choose the form for an approximation, pass `Thiele(form)` as
the method, e.g. `approximate(f, domain, Thiele(Homogeneous))`.

# Fields
- `nodes`: interpolation nodes of the rational function
- `values`: values at the nodes
- `coeffs`: continued-fraction coefficients; [`weights`](@ref) gives them as inverse differences
"""
struct Thiele{T,S,C<:ThieleCoefficients{S}} <: AbstractRationalInterpolant{T,S}
    nodes::Vector{S}
    values::Vector{S}
    coeffs::C
    function Thiele{T}(
        node::AbstractVector{S},
        value::AbstractVector{S},
        coeffs::C
        ) where {T <: AbstractFloat, S <: RealComplex{T}, C <: ThieleCoefficients{S}}
        @assert length(node) == length(value) == length(coeffs)
        new{T,S,C}(node, value, coeffs)
    end
    function Thiele{T,S}(
        node::AbstractVector{S},
        value::AbstractVector{S},
        coeffs::C
        ) where {T <: AbstractFloat, S <: RealComplex{T}, C <: ThieleCoefficients{S}}
        @assert length(node) == length(value) == length(coeffs)
        new{T,S,C}(node, value, coeffs)
    end
end

# Convert the numeric type:
function Base.convert(::Type{F}, r::Thiele{T,S}) where {F<:AbstractFloat,T,S<:Real}
    return Thiele{F,F}( F.(nodes(r)), F.(values(r)), _map(F, r.coeffs))
end

function Base.convert(::Type{F}, r::Thiele{T,S}) where {F<:AbstractFloat,T,S<:Complex}
    CF = complex(F)
    return Thiele{F,CF}( CF.(nodes(r)), CF.(values(r)), _map(CF, r.coeffs))
end

# convenience accessors amd overloads
nodes(r::Thiele) = r.nodes
Base.values(r::Thiele) = r.values
weights(r::Thiele) = weights(r.coeffs)

# The stored coefficients, as an `InverseDifferences` (field `w`) or `Homogeneous` (fields `A`,
# `B`) object; `Thiele(nodes(r), values(r), coefficients(r))` rebuilds `r`. Unlike `weights`,
# this keeps the scaling of each homogeneous pair and represents an infinite coefficient exactly.
# Internal for now.
coefficients(r::Thiele) = r.coeffs

function degrees(r::Thiele)
    n = length(r.nodes) - 1
    q, s = divrem(n, 2)
    return q + s, q
end
degree(r::Thiele) = div(length(r.nodes) - 1, 2)

Base.isreal(r::Thiele) = isreal(r.nodes) && isreal(r.coeffs)

function Base.copy(r::Thiele)
    return Thiele(copy(r.nodes), copy(r.values), copy(r.coeffs))
end

# Print the classic form as `Thiele{T, S}`, as before the form became a type parameter.
_showtype(::Thiele{T,S,<:InverseDifferences}) where {T,S} = "Thiele{$T, $S}"
_showtype(::Thiele{T,S,<:Homogeneous}) where {T,S} = "Thiele{$T, $S, Homogeneous}"

const TCF = Thiele    # alias

"""
    ThieleMethod

Abstract supertype for the recurrence strategies a [`Thiele`](@ref) can use, namely
[`OneDiv`](@ref) and [`Classic`](@ref). Pass an instance to `evaluate(r, z, method)` or
`add_node!(r, z, y, method)` for a one-off choice, or set the global default with
[`set_eval_method`](@ref) / [`set_weight_method`](@ref).

These let external or test code A/B the two algorithms. The default selectors return
singletons, so they constant-fold and the production paths stay static, allocation-free calls.
"""
abstract type ThieleMethod end

"""
    OneDiv() <: ThieleMethod

Evaluate a [`Thiele`](@ref) via the numerator/denominator pair recurrence, deferring the
single division to the end. Faster and the default for point evaluation; falls back to
[`Classic`](@ref) if the denominator underflows to zero. For new-weight computation in
`add_node!` it is the projective recurrence, which returns the new coefficient as a pair; it is
the default there for the [`Homogeneous`](@ref) form.
"""
struct OneDiv  <: ThieleMethod end

"""
    Classic() <: ThieleMethod

Evaluate a [`Thiele`](@ref) by the textbook backward continued-fraction recurrence (one
division per node). Slower than [`OneDiv`](@ref) but the default for new-weight computation in
`add_node!` for the [`InverseDifferences`](@ref) form.
"""
struct Classic <: ThieleMethod end

default_eval_method()   = OneDiv()    # point evaluation
# New-weight computation in `add_node!`, by coefficient form; `set_weight_method` overrides it.
default_weight_method(::InverseDifferences) = Classic()
default_weight_method(::Homogeneous) = OneDiv()

"""
    set_eval_method(m::ThieleMethod)

Globally select the recurrence used for Thiele point evaluation (`OneDiv()` or `Classic()`).
Intended for testing; each call recompiles the affected path. See also
[`set_weight_method`](@ref).
"""
set_eval_method(m::ThieleMethod)   = (@eval default_eval_method()   = $m; m)

"""
    set_weight_method(m::ThieleMethod)
    set_weight_method()

Globally select the recurrence used for Thiele new-weight computation in `add_node!`
(`OneDiv()` or `Classic()`), for both coefficient forms. With no argument, restore the
defaults: `Classic()` for [`InverseDifferences`](@ref) and `OneDiv()` (projective
construction) for [`Homogeneous`](@ref). Intended for testing; each call recompiles the
affected path. See also [`set_eval_method`](@ref).
"""
function set_weight_method(m::ThieleMethod)
    @eval default_weight_method(::InverseDifferences) = $m
    @eval default_weight_method(::Homogeneous) = $m
    return m
end
function set_weight_method()
    @eval default_weight_method(::InverseDifferences) = Classic()
    @eval default_weight_method(::Homogeneous) = OneDiv()
    return nothing
end

# Empty instances, used only as method selectors in `approximate`; e.g. `Thiele(Homogeneous)`.
Thiele() = Thiele(InverseDifferences)
Thiele(::Type{C}) where {C<:ThieleCoefficients} = Thiele(Float64[], Float64[], _from_weights(C, Float64[]))

# Evaluation at a point
function evaluate(r::Thiele, z::Number, method::ThieleMethod=default_eval_method())
    return if isinf(z)
        if isodd(length(r.nodes))
            _sum_odd(r.coeffs)
        else
            Inf
        end
    elseif isnan(z)
        NaN
    else
        _evaluate(r, z, method)
    end
end

# faster for array-valued evaluation
function evaluate(r::Thiele, z::AbstractArray{<:Number})
    t = similar(z, eltype(r.values))
    return evaluate!(t, r, z)
end

function evaluate!(t::AbstractArray, r::Thiele, z::AbstractArray{<:Number})
    return evaluate!(t, r, z, similar(t), similar(t))
end

# In-place evaluation with caller-supplied scratch `a`, `b` (same shape as `t`),
# so a hot loop can reuse them instead of allocating on every call.
function evaluate!(t::AbstractArray, r::Thiele, z::AbstractArray{<:Number},
    a::AbstractArray, b::AbstractArray)
    # use 3-term pair recurrence to avoid division until the end
    c = r.coeffs
    n = length(c)
    if n == 1
        t .= numer(c, 1) / denom(c, 1)
    else
        a .= numer(c, n)
        β = denom(c, n-1) * denom(c, n)
        b .= β .* (z .- r.nodes[n-1])
        bounds = _rescaling_bounds(real(float(eltype(t))))
        @inbounds for k in n-1:-1:2
            Aₖ, β, ζ = numer(c, k), denom(c, k-1) * denom(c, k), r.nodes[k-1]
            ok = true
            @simd for i in eachindex(t, z, a, b)
                aᵢ, bᵢ = Aₖ * a[i] + b[i], a[i] * (β * (z[i] - ζ))
                a[i], b[i] = aᵢ, bᵢ
                ok &= _in_range(_mag(aᵢ) + _mag(bᵢ), bounds)
            end
            ok || _rescale!(a, b, bounds)
        end
        t .= (numer(c, 1) .+ b ./ a) ./ denom(c, 1)
        # retroactively correct at infinite inputs
        t[isinf.(z)] .= r(Inf)
    end
    return t
end

# The pair recurrences here (`evaluate!`, `_evaluate_numden`, and relatives) carry the
# numerator and denominator of a continued-fraction tail separately, dividing only at the
# end. Their magnitudes drift geometrically, by roughly a factor |z - zₖ| per step, so when
# nodes cluster (e.g., at a singularity) the state underflows to subnormals or zero long before
# the ratio itself is in any danger. Extended precision such as Double64 does not help, since
# it shares the exponent range of Float64. Only ratios of the state matter, so we rescale all
# of it by a common power of 2, which is exact, whenever it leaves the central half of the
# exponent range.
#
# The check runs at every step of the hot loops, so the common case is kept cheap: the scale
# of the state is measured in Float64 (only its exponent matters, and conversion is nearly free
# for the hardware types and for double-double types such as Double64), as a sum of magnitudes
# rather than a NaN-aware `max`, and compared against bounds computed once per call. The
# rescaling itself is kept out of line.
_mag(x::Real) = abs(Float64(x))
_mag(x::Complex) = _mag(real(x)) + _mag(imag(x))

# The central half of the exponent range of `R`, as Float64 bounds on the scale of the state.
# For BigFloat these are 0 and Inf, which effectively turns rescaling off.
function _rescaling_bounds(::Type{R}) where {R<:AbstractFloat}
    return ldexp(1.0, exponent(floatmin(R)) ÷ 2), ldexp(1.0, exponent(floatmax(R)) ÷ 2)
end
_rescaling_bounds(x::Number) = _rescaling_bounds(real(float(typeof(x))))

_in_range(m, (lo, hi)) = (lo <= m) & (m <= hi)

# Power-of-2 factor, of real type `R`, that brings the out-of-range scale `m` back to O(1). A
# state that is zero, Inf, or NaN is left alone; scaling cannot repair it.
@noinline function _rescaling(::Type{R}, m::Float64) where {R<:Real}
    (iszero(m) || !isfinite(m)) && return one(R)
    return ldexp(one(R), -exponent(m))
end
_rescaling(x::Number, m::Float64) = _rescaling(real(typeof(x)), m)

@noinline function _rescale!(a, b, bounds)
    @inbounds for i in eachindex(a, b)
        m = _mag(a[i]) + _mag(b[i])
        if !_in_range(m, bounds)
            s = _rescaling(a[i], m)
            a[i] *= s
            b[i] *= s
        end
    end
    return nothing
end

function _evaluate_classic(r::Thiele, z::Number)
    c = r.coeffs
    n = length(r.nodes)
    u = numer(c, n)
    @inbounds for k in n-1:-1:1
        u = numer(c, k) + (denom(c, k) * denom(c, k+1)) * (z - r.nodes[k]) / u
    end
    return u / denom(c, 1)
end

function _evaluate_onediv(r::Thiele, z::Number)
    numer, denom = _evaluate_numden(r, z)
    return if iszero(denom)
        @debug "Evaluation produced a division by zero at " z
        _evaluate_classic(r, z)  # fallback to slow evaluation
    else
        numer / denom
    end
end

_evaluate(r::Thiele, z, ::OneDiv)  = _evaluate_onediv(r, z)
_evaluate(r::Thiele, z, ::Classic) = _evaluate_classic(r, z)

function _evaluate_numden(r::Thiele, z::Number)
    # use 3-term pair recurrence to avoid division until the end
    @assert isfinite(z)
    c = r.coeffs
    n = length(c)
    return if n == 1
        numer(c, 1), denom(c, 1) * 1
    else
        a = numer(c, n)
        b = (denom(c, n-1) * denom(c, n)) * (z - r.nodes[n-1])
        bounds = _rescaling_bounds(a + b)
        @inbounds for k in n-1:-1:2
            t = numer(c, k) * a + b
            b = a * ((denom(c, k-1) * denom(c, k)) * (z - r.nodes[k-1]))
            a = t
            m = _mag(a) + _mag(b)
            if !_in_range(m, bounds)
                s = _rescaling(a, m)
                a *= s
                b *= s
            end
        end
        numer(c, 1) * a + b, denom(c, 1) * a
    end
end

# Derivatives of orders 0 through `order` at ζ, for the fraction with homogeneous coefficients
# c and nodes z. The scratch vectors a and b hold the derivatives of the pair state.
function _derivative!(ζ, c, z, order, a, b, vals)
    n = length(c)
    if n == 1
        vals[1] = numer(c, 1) / denom(c, 1)
        vals[2:order+1] .= 0
        return vals
    end
    a[1] = numer(c, n)
    a[2:order+1] .= 0
    β = denom(c, n-1) * denom(c, n)
    b[1] = β * (ζ - z[n-1])
    b[2] = β * 1
    b[3:order+1] .= 0
    bounds = _rescaling_bounds(first(a))
    @inbounds for k in n-1:-1:2
        β = denom(c, k-1) * denom(c, k)
        d = β * (ζ - z[k-1])
        for m in order:-1:0
            t = numer(c, k) * a[m+1] + b[m+1]
            b[m+1] = d * a[m+1] + (m > 0 ? (m * β) * a[m] : 0)
            a[m+1] = t
        end
        M = sum(_mag, a) + sum(_mag, b)
        if !_in_range(M, bounds)
            s = _rescaling(first(a), M)
            a .*= s
            b .*= s
        end
    end
    # numerator derivatives are numer(c, 1) * a + b; denominator derivatives are denom(c, 1) * a
    vals[1] = (numer(c, 1) + b[1] / a[1]) / denom(c, 1)
    for m in 1:order
        s = sum( binomial(m, j) * vals[j+1] * a[m-j+1] for j in 0:m-1 )
        vals[m+1] = (numer(c, 1) * a[m+1] + b[m+1] - denom(c, 1) * s) / (denom(c, 1) * a[1])
    end
    return vals
end

function derivative(r::Thiele{T,S}, order::Integer=1) where {T,S}
    f = derivative(r, [order])
    return ζ -> only(f(ζ))
end

function derivative(r::Thiele{T,S}, orders::AbstractVector{<:Integer}) where {T,S}
    c, z = r.coeffs, nodes(r)
    order = maximum(orders)
    a = similar(complex(z), order+1)
    b = similar(a)
    vals = similar(a)
    index = 1 .+ orders
    return function(ζ)
        d = _derivative!(ζ, c, z, order, a, b, vals)
        # Decide on the type of ζ, not its value: a complex ζ with zero imaginary part must
        # still give a complex result, or callers sampling a curve get mixed element types.
        if ζ isa Real && isreal(r)
            d = real(d)
        end
        return d[index]
    end
end


function _evaluate_numden_derivs(r::Thiele, z::Number)
    c = r.coeffs
    n = length(c)
    return if n == 1
        numer(c, 1), denom(c, 1) * 1, 0, 0
    else
        a = numer(c, n)
        β = denom(c, n-1) * denom(c, n)
        b = β * (z - r.nodes[n-1])
        aʹ = 0
        bʹ = β * 1
        bounds = _rescaling_bounds(a + b)
        @inbounds for k in n-1:-1:2
            β = denom(c, k-1) * denom(c, k)
            d = β * (z - r.nodes[k-1])
            t = numer(c, k) * aʹ + bʹ
            bʹ = β * a + d * aʹ
            aʹ = t
            t = numer(c, k) * a + b
            b = a * d
            a = t
            m = _mag(a) + _mag(b) + _mag(aʹ) + _mag(bʹ)
            if !_in_range(m, bounds)
                s = _rescaling(a, m)
                a, b, aʹ, bʹ = a * s, b * s, aʹ * s, bʹ * s
            end
        end
        numer(c, 1) * a + b, denom(c, 1) * a, numer(c, 1) * aʹ + bʹ, denom(c, 1) * aʹ
    end
end

# Rows of the pencils for poles and roots. Row k of the classic pencil holds wₖ, -1, -1 and
# a node; the homogeneous form multiplies it by Bₖ, which leaves the eigenvalues alone but
# admits Bₖ = 0. Each row is rescaled by the pair normalization, so that a power-of-2 equivalence
# transformation leaves the pencil, and hence the eigenvalues, bitwise unchanged.
_pencil_rows(c::InverseDifferences, idx, ::Type{T}) where {T} = view(c.w, idx), ones(T, length(idx))
function _pencil_rows(c::Homogeneous, idx, ::Type)
    A, B = c.A[idx], c.B[idx]
    for (i, k) in enumerate(idx)
        A[i], B[i] = _normalize_pair(c.A[k], c.B[k])
    end
    return A, B
end

function poles(r::Thiele{T,S}) where {T,S}
    n = length(r.nodes)
    (n < 3) && return S[]
    A, B = _pencil_rows(r.coeffs, 2:n, T)
    C = diagm(1 => -B[1:n-2])
    xi = view(r.nodes, 2:n-1)
    D = diagm(0 => A, -1 => -B[2:n-1], 1 => -B[1:n-2] .* xi)
    z = try
        filter(isfinite, eigvals(D, C))
    catch
        _, _, _, _, ⍺, β = schur(complex(D), complex(C))
        filter(isfinite, ⍺ ./ β)
    end
    return z
end

function roots(r::Thiele{S,T}) where {S,T}
    n = length(r.nodes)
    A, B = _pencil_rows(r.coeffs, 1:n, T)
    C = diagm(1 => -B[1:n-1])
    xi = view(r.nodes, 1:n-1)
    D = diagm(0 => A, -1 => -B[2:n], 1 => -B[1:n-1] .* xi)
    return filter(isfinite, eigvals(D, C))
end

function residues(r::Thiele)
    ζ = poles(r)
    res = similar(complex(ζ))
    T = real_type(eltype(ζ))
    for i in eachindex(ζ)
        # is it a simple pole?
        p, q, pʹ, qʹ = _evaluate_numden_derivs(r, ζ[i])
        if !iszero(qʹ)
            # simple pole
            res[i] = p / qʹ
        else
            @debug "Fallback for residue at pole " ζ[i]
            # not a simple pole; use fallback contour integral
            res[i] = Res(r, ζ[i]; avoid=ζ)
        end
    end
    return ζ, res
end

function Thiele(nodes::AbstractVector, values::AbstractVector, weights::AbstractVector)
    if isempty(nodes) && eltype(nodes) == Any
        nodes = values = weights = Float64[]
    end
    nodes, values, weights = promote(nodes, values, weights)
    return Thiele(nodes, values, InverseDifferences(convert(Vector, weights)))
end

function Thiele(nodes::AbstractVector, values::AbstractVector, A::AbstractVector, B::AbstractVector)
    nodes, values, A, B = promote(nodes, values, A, B)
    return Thiele(nodes, values, Homogeneous(convert(Vector, A), convert(Vector, B)))
end

function Thiele(nodes::AbstractVector, values::AbstractVector, coeffs::ThieleCoefficients)
    S = promote_type(eltype(nodes), eltype(values), eltype(coeffs))
    return Thiele{real_type(S)}(convert(Vector{S}, nodes), convert(Vector{S}, values), _convert(S, coeffs))
end

# Interpolate the values y at the nodes x, storing the coefficients in the given form. The
# homogeneous form is built node by node, with its default (projective) construction.
function Thiele(x::AbstractVector, y::AbstractVector, ::Type{Homogeneous})
    S = float(promote_type(eltype(x), eltype(y)))
    x, y = convert(Vector{S}, x), convert(Vector{S}, y)
    r = Thiele(x[1:1], y[1:1], _from_weights(Homogeneous, y[1:1]))
    for i in 2:length(x)
        add_node!(r, x[i], y[i])
    end
    return r
end

function Thiele(x::AbstractVector, y::AbstractVector, ::Type{InverseDifferences}=InverseDifferences)
    idx = axes(x, 1)
    d = copy(y)
    for (len, i) in enumerate(idx)
        for k in first(idx, len-1)
            d[i] = (x[i] - x[k]) / (d[i] - d[k])
        end
    end
    return Thiele(collect(x), y, InverseDifferences(collect(d)))
end

# update in-place the nodes and weights
function add_node!(r::Thiele, z_new, y_new, method::ThieleMethod=default_weight_method(r.coeffs))
    P, Q = _new_weight(method, r.nodes, r.coeffs, z_new, y_new)
    if _isbreakdown(r.coeffs, P, Q)
        throw(NaNException("Adding node at $z_new caused NaN weight"))
        @debug("Adding node at $z_new caused NaN weight")
    end
    _push!(r.coeffs, P, Q)
    push!(r.nodes, z_new)
    push!(r.values, y_new)
    return r
end

# The new coefficient is the inverse difference at z_new, returned as a pair (P, Q) with
# ratio P/Q. In the projective recursion, with the running inverse difference u = b/a, the
# step u ← (z_new - zₖ) / (u - Aₖ/Bₖ) becomes (b, a) ← ((z_new - zₖ)Bₖa, Bₖb - Aₖa).
function _new_weight_onediv(z, c, z_new, y_new)
    a = 1
    b = y_new
    bounds = _rescaling_bounds(y_new + z_new)
    @inbounds for k in eachindex(z)
        t = denom(c, k) * b - numer(c, k) * a
        b = a * (denom(c, k) * (z_new - z[k]))
        a = t
        m = _mag(a) + _mag(b)
        if !_in_range(m, bounds)
            s = _rescaling(a, m)
            a *= s
            b *= s
        end
    end
    return b, a
end

function _new_weight_classic(z, c, z_new, y_new)
    u = y_new
    @inbounds for k in eachindex(z)
        N = z_new - z[k]
        if iszero(denom(c, k))    # an infinite coefficient: u ← N / (u - ∞) = 0
            u = zero(u)
            continue
        end
        D = u - numer(c, k) / denom(c, k)
        u =
        if iszero(D)
            if iszero(N)
                convert(typeof(D), NaN)
            else
                convert(typeof(D), Inf)
            end
        else
            N / D
        end
    end
    return u, 1
end

_new_weight(::OneDiv,  z, c, z_new, y_new) = _new_weight_onediv(z, c, z_new, y_new)
_new_weight(::Classic, z, c, z_new, y_new) = _new_weight_classic(z, c, z_new, y_new)

# Per-iteration kernels for the continuum `approximate` loop below, gathered under one name.
# They are kept as separate functions so each specializes on the concrete element types of its
# array arguments: even though `DiscretizedPath.points` is parameterized, ComplexRegions' curve
# evaluation (`point(d, ·)` / `path(t)`) infers as `Any`, so `σ`, `fσ`, and everything derived
# from them (`fτ`, `rbuf`, `zbuf`) have non-inferable element types inside `approximate`. Inline
# per-element loops over them would dispatch dynamically on every element; routing through these
# barriers replaces that with one dispatch per call plus a type-stable loop.

# Evaluate r at the active test points (reusing the scratch buffers) and return the maximum
# error and the index (into `active`) of the worst point; mirrors `findmax` (NaN wins).
function _sweep!(rbuf, zbuf, abuf, bbuf, r::Thiele, τ, fτ, active)
    m = length(active)
    resize!(rbuf, m); resize!(zbuf, m); resize!(abuf, m); resize!(bbuf, m)
    @inbounds for i in 1:m
        zbuf[i] = τ[active[i]]
    end
    evaluate!(rbuf, r, zbuf, abuf, bbuf)
    @inbounds for i in 1:m       # e.g., a zero denominator; the scalar path falls back
        isnan(rbuf[i]) && (rbuf[i] = r(zbuf[i]))
    end
    err_max = abs(fτ[active[1]] - rbuf[1])
    kmax = 1
    @inbounds for k in 2:m
        e = abs(fτ[active[k]] - rbuf[k])
        if isnan(e) || e > err_max
            err_max, kmax = e, k
            isnan(e) && break
        end
    end
    return err_max, kmax
end

# Sample f at the points indexed by `idx`, storing into `fτ`; return max |f| over them.
function _sweep!(fτ, f::Function, τ, idx)
    fmax = abs(zero(eltype(fτ)))
    @inbounds for i in idx
        v = f(τ[i])
        fτ[i] = v
        a = abs(v)
        (a > fmax) && (fmax = a)
    end
    return fmax
end

function approximate(
    f::Function, d::Union{ComplexPath,ComplexCurve}, method::Thiele;
    float_type::Type = promote_type(real_type(d), typeof(float(1))),
    tol::Real = 1000*eps(float_type),
    allowed = true,
    max_degree = 100,
    max_iter::Int = 2max_degree,
    refinement::Int = 3,
    stagnation::Int = 5
    )

    if allowed == :strict
        # only allow poles off the curve
        allowed = z -> dist(z, d) > tol
    end

    num_ref = 15    # initial number of test points between nodes; decreases to `refinement`
    path = DiscretizedPath(d, [0, 1]; refinement=num_ref, maxpoints=max_iter * refinement)
    σ = [point(d, 0)]
    fσ = f.(σ)         # f at nodes

    # Test points have one matrix row per node (except the last). `active` holds *linear*
    # indices of the currently live test points; it need not be rectangular. We grow it
    # incrementally (each accepted node appends one row's worth of test points) and only
    # rebuild it wholesale when the path is re-discretized in the initial phase. Linear
    # integer indexing is much cheaper here than CartesianIndex indexing, which dominated
    # the per-point loops below via `to_indices`.
    # `path.points` is concretely typed at runtime, but inference here can't prove it (its
    # element type flows from `point(d, ·)`, which infers as `Any`), so the per-point work
    # goes through the kernel barriers above rather than relying on the type in this scope.
    τ = path.points
    R = size(τ, 1)        # rows; linear index of (i, j) is (j-1)*R + i
    active = Int[]
    sizehint!(active, max_iter * refinement)
    for j in 2:num_ref+1
        push!(active, (j - 1) * R + 1)       # row 1, columns 2:num_ref+1
    end
    fτ = Matrix{eltype(fσ)}(undef, size(τ))        # f at test points
    fmax = _sweep!(fτ, f, τ, active)        # sample f; fmax is the scale of f

    # Reusable scratch, aligned with `active`: the gathered test points `zbuf`, r there
    # (`rbuf`), and the two work arrays the recurrence in `evaluate!` would otherwise
    # allocate on every call. Gathering into a dense `zbuf` lets `evaluate!` run on
    # contiguous vectors. Use the natural recurrence type (values promoted with the
    # nodes/points) so real problems stay real-valued instead of paying for complex
    # arithmetic, while complex domains (e.g. an imaginary interval) still get a wide
    # enough buffer.
    S = promote_type(eltype(fσ), eltype(σ))
    zbuf = Vector{eltype(σ)}()
    rbuf = S[]
    abuf = S[]
    bbuf = S[]

    # Initialize rational approximation
    r = Thiele(σ, fσ, _form(method.coeffs))
    history = [IterationRecord(r, NaN, missing)]

    # Main iteration
    n = 1       # iteration counter
    stop = nothing
    while true
        err_max, idx_max = _sweep!(rbuf, zbuf, abuf, bbuf, r, τ, fτ, active)
        history[n].error = err_max

        reason, best = quitting_check(history, stagnation, tol, fmax, max_iter, allowed)
        if reason !== :iterating
            if reason !== :converged
                @info("Stopping with estimated error $(round(history[best].error, sigdigits=4)) after $n iterations")
                r = history[best].interpolant
            end
            stop = ConvergenceStatus(reason, best, history)
            break
        end

        # Add node to approximant
        idx_new = active[idx_max]      # location of worst test point
        try
            add_node!(r, τ[idx_new], fτ[idx_new])
            push!(history, IterationRecord(r, NaN, missing))
        catch(e)
            # look for the best acceptable case
            best = best_acceptable(history, allowed)
            r = history[best].interpolant
            stop = ConvergenceStatus(:nan_weight, best, history)
            @info("NaN weight encountered; stopping with estimated error $(round(history[best].error, sigdigits=4))")
            @debug("Error $e")
            break
        end

        # Add node to path (needs the (row, column) form of the worst point)
        local idx_new_test
        try
            idx_new_test = add_node!(path, CartesianIndices(τ)[idx_new])
        catch
            # look for the best acceptable case
            best = best_acceptable(history, allowed)
            r = history[best].interpolant
            stop = ConvergenceStatus(:refinement, best, history)
            @info("Maximum path refinement exceeded; stopping with estimated error $(round(history[best].error, sigdigits=4))")
            break
        end

        n += 1
        # In the initial phase, we throw out the old test points.
        if num_ref > refinement    # initial phase
            num_ref = max(refinement, num_ref - 1)    # gradually decrease refinement level
            s = first(collect(path))
            reset!(path, s; refinement=num_ref)
            empty!(active)
            for j in 2:num_ref+1, i in 1:n
                push!(active, (j - 1) * R + i)
            end
            fmax = _sweep!(fτ, f, τ, active)
        else
            # Evaluate f at the new test points only, and extend `active` by the new row.
            _sweep!(fτ, f, τ, idx_new_test)
            new_row = idx_new_test[end][1]
            for j in 2:num_ref+1
                push!(active, (j - 1) * R + new_row)
            end
        end
    end
    return ContinuumApproximation(f, d, r, allowed, path, history, stop)
end

function approximate(
    y::AbstractVector{T}, z::AbstractVector{S}, method::Thiele;
    float_type::Type = promote_type(real_type(eltype(z)), typeof(float(1))),
    tol::AbstractFloat = 1000*eps(float_type),
    allowed::Union{Function,Bool} = true,
    max_iter::Int = min(length(y), 200),
    stagnation::Int = 5,
    ) where {T<:Number,S<:Number}

    m = length(z)
    idx_test = trues(m)
    fmax = maximum(abs, y)     # scale of f
    _, idx_min = findmin(abs, y)
    r = Thiele([z[idx_min]], [y[idx_min]], _form(method.coeffs))
    y_test = copy(collect(y))
    z_test = copy(collect(z))
    deleteat!(y_test, idx_min)
    deleteat!(z_test, idx_min)
    r_test = similar(y_test, promote_type(S, T))

    history = [IterationRecord(r, NaN, missing)]
    n = 1    # iteration counter
    stop = nothing
    while true
        # Every sample is a node, so there is nothing left to test against.
        if isempty(z_test)
            stop = exhausted_status!(history)
            break
        end
        evaluate!(r_test, r, z_test)
        @inbounds for i in eachindex(r_test)   # array evaluation skips the underflow check
            isnan(r_test[i]) && (r_test[i] = r(z_test[i]))
        end
        r_test .-= y_test
        err_max, idx_max = findmax(abs(e) for e in r_test)
        history[n].error = err_max

        reason, best = quitting_check(history, stagnation, tol, fmax, max_iter, allowed)
        if reason !== :iterating
            if reason !== :converged
                @info("Stopping with estimated error $(round(history[best].error, sigdigits=4)) after $n iterations")
                r = history[best].interpolant
            end
            stop = ConvergenceStatus(reason, best, history)
            break
        end

        # Add new node:
        try
            add_node!(r, z_test[idx_max], y_test[idx_max])
            push!(history, IterationRecord(r, NaN, missing))
            deleteat!(y_test, idx_max)
            deleteat!(z_test, idx_max)
            deleteat!(r_test, idx_max)
        catch(e)
            # look for the best acceptable case
            best = best_acceptable(history, allowed)
            r = history[best].interpolant
            stop = ConvergenceStatus(:node_failure, best, history)
            @info("Adding node failed; stopping with estimated error $(round(history[best].error, sigdigits=4))")
            @debug("Error $e")
            break
        end
        n += 1
    end
    return DiscreteApproximation(y, z, r, idx_test, allowed, history, stop)
end

# Operations with scalars that can be done quickly.

function Base.:+(r::Thiele, s::Number)
    return Thiele(r.nodes, r.values .+ s, _add(r.coeffs, s))
end

function Base.:-(r::Thiele)
    return Thiele(r.nodes, -r.values, _negate(r.coeffs))
end

function Base.:*(r::Thiele, s::Number)
    return if iszero(s)
        zer = zero(eltype(r.values))
        Thiele(r.nodes[1:1], [zer], _from_weights(_form(r.coeffs), [zer]))
    else
        y = s * r.values
        Thiele(r.nodes, y, _scale(r.coeffs, s, eltype(y)))
    end
end
