
"""
    Barycentric (type)

Barycentric representation of a rational function.

# Fields
- `nodes`: interpolation nodes of the rational function
- `values`: values at the nodes
- `weights`: barycentric weights
- `w_times_f`: `values .* weights`, precomputed for efficiency
"""
struct Barycentric{T,S} <: AbstractRationalInterpolant{T,S}
    nodes::Vector{S}
    values::Vector{S}
    weights::Vector{S}
    w_times_f::Vector{S}
    function Barycentric{T}(
        node::AbstractVector{S},
        value::AbstractVector{S},
        weight::AbstractVector{S},
        wf::AbstractVector{S} = value.*weight
        )  where {T <: AbstractFloat, S <: RealComplex{T}}
        @assert length(node) == length(value) == length(weight) == length(wf)
        new{T,S}(node, value, weight, wf)
    end
    function Barycentric{T,S}(
        node::AbstractVector{S},
        value::AbstractVector{S},
        weight::AbstractVector{S},
        wf::AbstractVector{S} = value.*weight
        )  where {T <: AbstractFloat, S <: RealComplex{T}}
        @assert length(node) == length(value) == length(weight) == length(wf)
        new{T,S}(node, value, weight, wf)
    end
end

"""
    Barycentric(node, value, weight, wf=value .* weight)

Construct a `Barycentric` rational function.

# Arguments
- `node::Vector`: interpolation nodes
- `value::Vector`: values at the interpolation nodes
- `weight::Vector`: barycentric weights

# Keywords
- `wf::Vector = value .* weight`: weights times values

# Returns
- `::Barycentric`: a barycentric rational interpolating function

# Examples
```jldoctest
julia> r = Barycentric([1, 2, 3], [1, 2, 3], [1/2, -1, 1/2])
Barycentric function with 3 nodes and values:
    1.0=>1.0,  2.0=>2.0,  3.0=>3.0

julia> r(1.5)
1.5
```
"""
function Barycentric(node, value, weight, wf=value.*weight)
    Barycentric( promote(float(node), float(value), float(weight))..., float(wf))
end

function Barycentric(
    node::Vector{S}, value::Vector{S}, weight::Vector{S}, wf=value.*weight
    ) where {T<:AbstractFloat, S<:RealComplex{T}}
    return Barycentric{T}(node, value, weight, wf)
end

# construct from Loewner matrix
function Barycentric(node::AbstractVector, value::AbstractVector, L::AbstractMatrix)
    m, n = size(L)
    if m < n
        # Fewer conditions than weights. A thin SVD would omit the null space, and its last
        # right singular vector would then maximize the residual, so pad to a square matrix
        # (which, unlike `svd(L; full=true)`, works for generic number types). If the null
        # space has dimension above one, the rows ∑ⱼ wⱼ zⱼᵏ = 0 for k < n-1-m lower the
        # denominator degree to m, which leaves the unique interpolant of type (n-1, m).
        # With no conditions at all, that is the polynomial interpolant.
        d = n - 1 - m
        T = promote_type(eltype(L), float(eltype(node)))
        c = sum(node) / n
        ρ = maximum(z -> abs(z - c), node)
        s = iszero(ρ) ? zeros(T, n) : T.((node .- c) ./ ρ)    # shifted and scaled nodes
        P = [s[j]^k for k in 0:d-1, j in 1:n]
        L = [L; P; zeros(T, 1, n)]
    end
    _, _, V = svd(L)
    return Barycentric(node, value, V[:, end])
end

# construct from interpolation nodes/values, using the rest of the points as sample points
"""
    Barycentric(points, values, node_index)

Construct a `Barycentric` rational approximation from interpolation nodes and values (i.e., support points), using the rest of the points as sample points.

# Arguments
- `points::Vector`: all data points
- `values::Vector`: values at all data points
- `node_index::Vector{Bool}` or `::Vector{<:Integer}`: index indicating interpolation nodes

# Returns
- `::Barycentric`: a barycentric rational approximation function

# Notes
For good approximations, use `approximate`, which applies the AAA algorithm, instead of this constructor.
"""
function Barycentric(points::AbstractVector, values::AbstractVector, nodeidx::AbstractVector{Bool})
    sampleidx = .!nodeidx
    nodes, vals = points[nodeidx], values[nodeidx]
    L = loewner(nodes, vals, points[sampleidx], values[sampleidx])
    return Barycentric(nodes, vals, L)
end

function Barycentric(points::AbstractVector, values::AbstractVector, nodeidx::AbstractVector{<:Integer})
    idx = falses(length(points))
    idx[nodeidx] .= true
    return Barycentric(points, values, idx)
end

# Empty instance, used only as a method selector in `approximate`.
Barycentric() = Barycentric(Float64[], Float64[], Float64[])

Base.copy(r::Barycentric) =
    Barycentric(copy(r.nodes), copy(r.values), copy(r.weights), copy(r.w_times_f))

# Convert the numeric type:
function Base.convert(::Type{F}, r::Barycentric{T,S}) where {F<:AbstractFloat,T,S<:Real}
    return Barycentric{F,F}( F.(nodes(r)), F.(values(r)), F.(weights(r)), F.(r.w_times_f) )
end

function Base.convert(::Type{F}, r::Barycentric{T,S}) where {F<:AbstractFloat,T,S<:Complex}
    CF = complex(F)
    return Barycentric{F,CF}( CF.(nodes(r)), CF.(values(r)), CF.(weights(r)), CF.(r.w_times_f) )
end

# convenience accessors and overloads
nodes(r::Barycentric) = r.nodes
Base.values(r::Barycentric) = r.values
weights(r::Barycentric) = r.weights
degrees(r::Barycentric) = (length(r.nodes) - 1, length(r.nodes) - 1)
degree(r::Barycentric) = length(r.nodes) - 1
Base.isreal(r::Barycentric) = isreal(r.values) && isreal(r.nodes) && isreal(r.weights)

const AAA = Barycentric    # alias for nostalgia

"""
    r(z)
    evaluate(r, z)

Evaluate the rational function at `z`.
"""
(r::Barycentric)(z) = evaluate(r, z)

function evaluate(r::Barycentric, z::Number)
    if isinf(z)
        return sum(r.w_times_f) / sum(r.weights)
    end
    k = findfirst(z .== r.nodes)
    if isnothing(k)         # not at a node
        num, den = _evaluate_numden(r, z)
        if iszero(den)
            @debug "Evaluation produced a division by zero at " z
        end
        return num / den
    else                    # interpolation at node
        return r.values[k]
    end
end

# faster version for evaluation on an array
function evaluate(r::Barycentric, z::AbstractArray{<:Number})
    u = similar(z, eltype(r.values))
    return evaluate!(u, r, z)
end

function evaluate!(u::AbstractArray, r::Barycentric, z::AbstractArray{<:Number})
    num = @. r.w_times_f[1] / (z - r.nodes[1])
    den = @. r.weights[1] / (z - r.nodes[1])
    safe = trues(size(z))
    # Infinite arguments take the same limit as the scalar method.
    idx = isinf.(z)
    safe[idx] .= false
    u[idx] .= sum(r.w_times_f) / sum(r.weights)
    # A point at a node interpolates exactly. Find it by comparison rather than by
    # inspecting the quotient: 1/(0+0im) is NaN+NaN*im rather than Inf, and a node whose
    # value is zero makes the numerator 0/0.
    idx = z .== r.nodes[1]
    safe[idx] .= false
    u[idx] .= r.values[1]
    @inbounds for k in 2:length(r.nodes)
        c = @. 1 / (z - r.nodes[k])
        idx = z .== r.nodes[k]
        safe[idx] .= false
        u[idx] .= r.values[k]
        axpy!(r.w_times_f[k], c, num)
        axpy!(r.weights[k], c, den)
    end
    @views u[safe] .= num[safe] ./ den[safe]
    return u
end

function _evaluate_numden(r::Barycentric, z::Number)
    C = @. 1 / (z - r.nodes)
    return sum(C .* r.w_times_f), sum(C .* r.weights)
end

# Evaluate when given Cauchy matrix
function evaluate!(u::AbstractArray, r::Barycentric, C::AbstractMatrix)
    n = length(r.nodes)
    for (i, idx) in enumerate(eachindex(u))
        u[idx] = sum(C[i, j] * r.w_times_f[j] for j in 1:n) / sum(C[i, j] * r.weights[j] for j in 1:n)
    end
    return nothing
end

function _derivative_setup(::Type{Barycentric}, z::AbstractVector, ζ::Number, order::Integer)
    T = promote_type(eltype(z), typeof(ζ))
    δ = Vector{T}(undef, length(z))
    space = Tuple(Vector{T}(undef, order + 1) for _ in 1:5)
    return δ, space
end

function _derivative!(ζ, w, y, z, order, δ, Nk, Dk, Ñ, D̃, rval)
    n = length(z)
    if isinf(ζ)
        return zero(complex(ζ))   # true for order > 1?
    else
        # hold out the closest node for stability
        @. Nk = 0
        @. Dk = 0
        @. δ = ζ - z
        _, k = findmin(abs, δ)
        for i in 1:n
            if i != k
                d = w[i] / δ[i]
                Nk[1] += y[i] * d
                Dk[1] += d
                for m in 1:order
                    d *= -m / δ[i]
                    Nk[m+1] += y[i] * d
                    Dk[m+1] += d
                end
            end
        end
        Ñ[1] = w[k] * y[k] + δ[k] * Nk[1]
        D̃[1] = w[k] + δ[k] * Dk[1]
        rval[1] = Ñ[1] / D̃[1]
        for m in 1:order
            Ñ[m+1] = m * Nk[m] + δ[k] * Nk[m+1]
            D̃[m+1] = m * Dk[m] + δ[k] * Dk[m+1]
            s = sum( binomial(m, j) * rval[j+1] * D̃[m - j + 1] for j in 0:m-1 )
            rval[m+1] = (Ñ[m+1] - s) / D̃[1]
        end
        return rval
    end
end

function derivative(r::Barycentric{T,S}, order::Integer=1) where {T,S}
    f = derivative(r, [order])
    return ζ -> only(f(ζ))
end

function derivative(r::Barycentric{T,S}, orders::AbstractVector{<:Integer}) where {T,S}
    w, y, z = weights(r), values(r), nodes(r)
    # screen out zero weights
    nonzero = @. !iszero(w)
    w, y, z = w[nonzero], y[nonzero], z[nonzero]
    order = maximum(orders)
    index = orders .+ 1
    δ, space = _derivative_setup(Barycentric, z, zero(complex(eltype(z))), order)
    return function(ζ)
        d = _derivative!(ζ, w, y, z, order, δ, space...)
        # Decide on the type of ζ, not its value: a complex ζ with zero imaginary part must
        # still give a complex result, or callers sampling a curve get mixed element types.
        if ζ isa Real && isreal(r)
            d = real(d)
        end
        return d[index]
    end
end

"""
    poles(r)

Return the poles of the rational function `r`.
"""
function poles(r::Barycentric{T,S}) where {T,S}
    w = weights(r)
    nonzero = @. !iszero(w)
    z, w = nodes(r)[nonzero], w[nonzero]
    m = length(w)
    B = diagm( [zero(T); ones(T, m)] )
    E = [zero(T) transpose(w); ones(T, m) diagm(z) ];
    pol = []  # put it into scope
    try
        pol = filter( isfinite, eigvals(E, B) )
    catch
        # generalized eigen not available in extended precision, so:
        (; α, β) = schur(complex(E), complex(B))
        pol = filter( isfinite, α ./ β )
    end
    return pol
end

function residues(r::Barycentric)
    ζ = poles(r)
    res = similar( complex(ζ) )
    z, y, w = nodes(r), values(r), weights(r)
    for (i, t) in pairs(ζ)
        numer = sum( w*y / (t-z) for (z, y, w) in zip(z, y, w))
        denomdiff = -sum( w / (t-z)^2 for (z, w) in zip(z, w))
        res[i] = numer / denomdiff
    end
    return ζ, res
end

"""
    roots(r)

Return the roots (zeros) of the rational function `r`.
"""
function roots(r::Barycentric)
    wf = r.w_times_f
    m = length(wf)
    ty = eltype(nodes(r))
    B = diagm( [ty(0); ones(m)] )
    # Thanks to Daan Huybrechs:
    E = [0 transpose(wf); ones(m) diagm(nodes(r))]
    if ty in (Float64,)
        return filter(isfinite, eigvals(E, B))
    else
        # use generic linear algebra
        _, _, _, _, ⍺, β = schur(complex(E), complex(B))
        filter(isfinite, ⍺ ./ β)
    end
end

function loewner(nodes, node_values, samples, sample_values)
    m, n = length(samples), length(nodes)
    L = Array{promote_type(eltype(nodes), eltype(samples))}(undef, m, n)
    @inbounds @fastmath for i in 1:m, j in 1:n
        Δ = samples[i] - nodes[j]
        c = iszero(Δ) ? 1 / eps() : 1 / Δ
        L[i, j] = (sample_values[i] - node_values[j]) * c
    end
    return L
end

# add new nodes to an existing Barycentric function
function add_node!(r::Barycentric, C, L, new_σ, new_fσ, τ, fτ, idx_test, idx_new_test)
    σ =  [r.nodes;   new_σ]
    fσ = [r.values; new_fσ]
    n = length(σ)

    # update matrices for all the test points for the new node
    @inbounds @fastmath for i in idx_test
        Δ = τ[i] - σ[n]
        C[i, n] = iszero(Δ) ? 1 / eps() : 1 / Δ
        L[i, n] = (fτ[i] - fσ[n]) * C[i, n]
    end

    # update matrices for new test points for all nodes
    @inbounds @fastmath for i in idx_new_test, j in eachindex(σ)
        Δ = τ[i] - σ[j]
        C[i, j] = iszero(Δ) ? 1 / eps() : 1 / Δ
        L[i, j] = (fτ[i] - fσ[j]) * C[i, j]
    end

    # collect the columns of the Loewner matrix
    if isa(idx_test, CartesianIndices)
        A = reshape(view(L, idx_test, 1:n), :, n)
    else
        # slower route when test point indices are not contiguous
        I = [CartesianIndex((idx, k)) for idx in idx_test, k in 1:n]
        A = reshape(view(L, I), :, n)
    end

    return Barycentric(σ, fσ, A)
end

function _allocate(num_ref, max_iter, σ, fσ, path)
    τ = path.points
    fτ = Matrix{eltype(fσ)}(undef, size(τ))        # f at test points
    rτ = complex(similar(fτ))    # rational function at test points
    value_type = promote_type(eltype(σ), eltype(fτ))
    C = Array{value_type}(undef, max_iter + 1, num_ref + 1, max_iter + 1)
    L = Array{value_type}(undef, max_iter + 1, num_ref + 1, max_iter + 1)
    return τ, fτ, rτ, C, L
end

function _initialize!(τ, fτ, C, L, f, σ, fσ, idx_test)
    @. fτ[idx_test] = f(τ[idx_test])
    @inbounds @fastmath for i in idx_test, j in eachindex(σ)
        Δ = τ[i] - σ[j]
        C[i, j] = iszero(Δ) ? 1 / eps() : 1 / Δ
        L[i, j] = (fτ[i] - fσ[j]) * C[i, j]
    end
    return nothing
end

function approximate(
    f::Function, d::ComplexCurveOrPath, ::Barycentric;
    float_type::Type = promote_type(real_type(d), typeof(float(1))),
    tol::Real = 1000*eps(float_type),
    allowed = true,
    max_degree::Int = 100,
    max_iter = max_degree,
    refinement::Int = 3,
    stagnation::Int = 5
    )

    if allowed == :strict
        # only allow poles off the curve
        allowed = z -> dist(z, d) > tol
    end

    num_ref = 15    # initial number of test points between nodes; decreases to `refinement`
    path = DiscretizedPath(d, [0, 1]; refinement=num_ref, maxpoints=max_iter * refinement)
    σ = isclosed(d) ? points(d, [0]) : points(d, [0, 1])    # initial nodes
    fσ = f.(σ)              # f at nodes
    numnodes = length(σ)

    # Arrays of test points have one row per node (except the last)
    idx_test = CartesianIndices((1:1, 2:num_ref+1))
    τ, fτ, rτ, C, L = _allocate(num_ref, max_iter, σ, fσ, path)
    _initialize!(τ, fτ, C, L, f, σ, fσ, idx_test)
    fmax = maximum(abs, view(fτ, idx_test))        # scale of f

    # Initialize rational approximation
    r = Barycentric(σ, fσ, reshape(view(L, idx_test, 1:numnodes), :, numnodes))
    history = [IterationRecord(r, NaN, missing)]

    # Main iteration
    idx_new_test = nothing
    n = 1       # iteration counter
    stop = nothing
    while true
        Cmatrix = reshape(view(C, idx_test, 1:numnodes), :, numnodes)
        evaluate!(view(rτ, idx_test), r, Cmatrix)    # r at test points
        err = @. abs(fτ[idx_test] - rτ[idx_test])
        err_max, idx_max = findmax(err)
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

        ### Refinement
        idx_new = idx_test[idx_max]      # location of worst test point
        new_σ, new_fσ = τ[idx_new], fτ[idx_new]
        try
            idx_new_test = add_node!(path, idx_new)
        catch
            # look for the best acceptable case
            best = best_acceptable(history, allowed)
            r = history[best].interpolant
            stop = ConvergenceStatus(:node_failure, best, history)
            @info("Unable to add new node; stopping with estimated error $(round(history[best].error, sigdigits=4))")
            break
        end

        if num_ref > refinement    # initial phase
            # In the initial phase, we throw out the old test points.
            num_ref = max(refinement, num_ref - 1)    # gradually decrease refinement level
            s, _ = collect(path, :nodes)
            reset!(path, s; refinement=num_ref)
            idx_new_test = idx_test = CartesianIndices((1:n+1, 2:num_ref+1))
            _initialize!(τ, fτ, C, L, f, σ, fσ, idx_test)
            fmax = maximum(abs, view(fτ, idx_test))        # scale of f
        else
            idx_test = CartesianIndices((1:n+1, 2:num_ref+1))
            @. fτ[idx_new_test] = f(τ[idx_new_test])
        end
        r = add_node!(r, C, L, new_σ, new_fσ, τ, fτ, idx_test, idx_new_test)
        push!(history, IterationRecord(r, NaN, missing))
        n += 1
        numnodes += 1
    end
    return ContinuumApproximation(f, d, r, allowed, path, history, stop)
end

function approximate(
    y::AbstractVector{T}, z::AbstractVector{S}, ::Barycentric;
    float_type::Type = promote_type(real_type(eltype(z)), typeof(float(1))),
    tol::AbstractFloat = 1000*eps(float_type),
    allowed::Union{Function,Bool} = true,
    max_degree::Int = min(length(y), 100),
    max_iter = max_degree,
    stagnation::Int = 5,
    ) where {T<:Number,S<:Number}

    m = length(z)
    fmax = maximum(abs, y)     # scale of f
    values = complex(similar(y))

    _, i₀ = findmin(abs, y)
    idx_test = trues(m)
    idx_test[i₀] = false

    number_type = promote_type(eltype(z), eltype(y))
    C = Array{number_type}(undef, m, max_iter+1)
    L = Array{number_type}(undef, m, max_iter+1)
    @inbounds for i in 1:m
        C[i, 1] = 1 / (z[i] - z[i₀])
        L[i, 1] = (y[i] - y[i₀]) * C[i, 1]
    end
    r = Barycentric([z[i₀]], [y[i₀]], view(L, idx_test, 1:1))
    history = [IterationRecord(r, NaN, missing)]
    n = 1    # iteration counter
    stop = nothing
    while true
        # With fewer test points than nodes, the weights (a null vector of the Loewner matrix)
        # make r interpolate every test point, so they can no longer measure the error.
        if count(idx_test) < length(r.nodes)
            stop = exhausted_status!(history)
            break
        end
        evaluate!(view(values, idx_test), r, view(C, idx_test, 1:n))    # r at test points
        idx_max, err_max = 0, -Inf
        for i in eachindex(y)
            if idx_test[i]
                err = abs(y[i] - values[i])
                if err > err_max
                    err_max = err
                    idx_max = i
                end
            end
        end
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
        idx_test[idx_max] = false
        r = add_node!(r, C, L, z[idx_max], y[idx_max], z, y, findall(idx_test), [])
        push!(history, IterationRecord(r, NaN, missing))
        n += 1
    end
    return DiscreteApproximation(y, z, r, idx_test, allowed, history, stop)
end

# Operations with scalars that can be done quickly.

function Base.:+(r::Barycentric, s::Number)
    return Barycentric(r.nodes, r.values .+ s, r.weights)
end

function Base.:-(r::Barycentric)
    return Barycentric(r.nodes, -r.values, r.weights, -r.w_times_f)
end

function Base.:*(r::Barycentric, s::Number)
    return Barycentric(r.nodes, r.values .* s, r.weights, r.w_times_f .* s)
end
