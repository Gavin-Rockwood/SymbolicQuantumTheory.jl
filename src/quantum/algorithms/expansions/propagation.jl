propagation_prepare(step, diagnostics::Bool) = step
propagation_finish(step, matrix) = matrix

function propagation_sample(step, left, right, args::Tuple, diagnostics::Bool)
    gate = step(left, right, args...)
    gate isa AbstractMatrix || throw(ArgumentError("a propagation step must return a square matrix"))
    # Callbacks may use the same output buffer for several samples.
    return (; gate=copy(gate), exponentials=missing, scalar_solves=missing, solver_steps=missing)
end

propagation_identity(gate::AbstractMatrix) = one(gate)
propagation_zero_sample(step, a, b, args, diagnostics) = propagation_sample(step, a, b, args, diagnostics)

function propagation_real(value, name)
    value = scalar_raw(value)
    value isa Real && !(value isa Bool) && is_concrete_scalar(value) && isfinite(value) ||
        throw(ArgumentError("$name must be a finite concrete real number"))
    return value
end

function propagation_count(value, name)
    value isa Integer && !(value isa Bool) && 0 < value <= typemax(Int) ||
        throw(ArgumentError("$name must be a positive machine-sized integer"))
    return Int(value)
end

function propagation_width(a, b)
    lo, hi = minmax(a, b)
    width = if lo isa Integer && hi isa Integer
        big(hi) - big(lo)
    else
        hi - lo
    end
    isfinite(width) && (a == b || width > 0) ||
        throw(ArgumentError("the width of propagation interval ($a, $b) cannot be represented"))
    return width
end

# Keep the sorted endpoints even when the uniform range promotes their
# types again. Reverse traversal reads the same samples in opposite order.
struct UniformPropagationGrid{R,A,B}
    uniform::R
    start::A
    stop::B
    reversed::Bool
end

Base.length(grid::UniformPropagationGrid) = length(grid.uniform)
Base.first(grid::UniformPropagationGrid) = grid.start

@inline function Base.getindex(grid::UniformPropagationGrid, index::Int)
    index == 1 && return grid.start
    n = length(grid)
    index == n && return grid.stop
    return grid.uniform[grid.reversed ? n - index + 1 : index]
end

function validate_propagation_grid(uniform, lo, hi, steps, a, b)
    previous = lo
    for i in 2:steps
        next = uniform[i]
        previous < next < hi ||
            throw(ArgumentError("the uniform grid cannot resolve $steps steps on ($a, $b)"))
        previous = next
    end
    return nothing
end

function propagation_grid(a, b, steps, boundaries, max_steps)
    steps <= max_steps ||
        throw(ArgumentError("the fixed grid exceeds max_steps=$max_steps"))
    steps < typemax(Int) ||
        throw(ArgumentError("the fixed grid requires a representable endpoint count"))
    lo, hi = minmax(a, b)
    uniform = range(lo, hi; length=steps + 1)
    validate_propagation_grid(uniform, lo, hi, steps, a, b)
    reversed = a > b
    grid = reversed ? UniformPropagationGrid(uniform, hi, lo, true) :
                      UniformPropagationGrid(uniform, lo, hi, false)
    isempty(boundaries) && return grid
    interior = filter(time -> lo < time < hi, map(scalar_raw, boundaries))
    isempty(interior) && return grid
    return propagation_grid_with_boundaries(uniform, lo, hi, interior, reversed, max_steps)
end

function propagation_grid_with_boundaries(uniform, lo, hi, interior, reversed, max_steps)
    T = eltype(uniform)
    # Do not convert the caller's endpoints or inserted boundaries merely
    # to gain a concrete vector type.
    homogeneous = lo isa T && hi isa T && all(time -> time isa T, interior)
    points = Vector{homogeneous ? T : Real}(undef, length(uniform) + length(interior))
    points[1] = lo
    for i in 2:length(uniform)-1
        points[i] = uniform[i]
    end
    points[length(uniform)] = hi
    for (offset, time) in enumerate(interior)
        points[length(uniform) + offset] = time
    end
    sort!(points)
    # Equal times such as signed zeros describe the same boundary.
    count = 1
    for i in 2:length(points)
        time = points[i]
        if time != points[count]
            count += 1
            points[count] = time
        end
    end
    count - 1 <= max_steps ||
        throw(ArgumentError("the fixed grid with supplied boundaries exceeds max_steps=$max_steps"))
    resize!(points, count)
    return reversed ? reverse!(points) : points
end

mutable struct PropagationWork
    accepted::Int
    rejected::Int
    evaluations::Int
    max_discrepancy::Real
    exponentials::Union{Int,Missing}
    scalar_solves::Union{Int,Missing}
    solver_steps::Union{Int,Missing}
    dimension::Int
end

PropagationWork() = PropagationWork(0, 0, 0, 0.0, 0, 0, 0, 0)

function propagation_stats(work)
    (; accepted, rejected, evaluations, max_discrepancy, exponentials, scalar_solves, solver_steps) = work
    return (; accepted, rejected, evaluations, max_discrepancy, exponentials, scalar_solves, solver_steps)
end

function validate_propagation_gate(gate, interval)
    gate isa AbstractMatrix && size(gate, 1) == size(gate, 2) && size(gate, 1) > 0 ||
        throw(ArgumentError("propagation requires a nonempty square matrix on interval $interval"))
    all(value -> value isa Number && is_concrete_scalar(value) && isfinite(value), gate) ||
        throw(ArgumentError("propagation returned a nonfinite or nonnumeric matrix on interval $interval"))
    return gate
end

function propagation_step!(work, step, a, b, args, max_steps, diagnostics, ::Val{Zero}=Val(false)) where {Zero}
    work.evaluations < max_steps ||
        throw(ArgumentError("propagation exhausted max_steps=$max_steps while sampling interval ($a, $b)"))
    work.evaluations += 1
    sample = Zero ? propagation_zero_sample(step, a, b, args, diagnostics) :
             propagation_sample(step, a, b, args, diagnostics)
    matrix = validate_propagation_gate(sample.gate, (a, b))
    dimension = size(matrix, 1)
    if iszero(work.dimension)
        work.dimension = dimension
    elseif dimension != work.dimension
        throw(DimensionMismatch("propagation step changed matrix dimension on interval ($a, $b)"))
    end
    if diagnostics
        work.exponentials += sample.exponentials
        work.scalar_solves += sample.scalar_solves
        work.solver_steps += sample.solver_steps
    end
    return matrix
end

function propagation_product(later, earlier, interval)
    return validate_propagation_gate(later * earlier, interval)
end

function propagation_midpoint(left, right)
    lo, hi = minmax(left, right)
    mid = range(lo, hi; length=3)[2]
    lo < mid < hi ||
        throw(ArgumentError("propagation cannot bisect ($left, $right) at the available time precision"))
    return mid
end

propagation_endpoint_type(grid::AbstractVector{T}) where {T} = T
propagation_endpoint_type(grid::UniformPropagationGrid{R,T,T}) where {R,T} =
    eltype(grid.uniform) === T ? T : Real
propagation_endpoint_type(grid) = Real

function adaptive_pending(grid, sample)
    T = propagation_endpoint_type(grid)
    # Use inline storage for static matrix trials when both bisection and
    # callback evaluation preserve concrete types.
    if isconcretetype(T) && Base.promote_op(propagation_midpoint, T, T) === T
        M = Base.promote_op(sample, T, T)
        isconcretetype(M) && M <: AbstractMatrix && return Tuple{T,T,M}[]
    end
    return Tuple{Real,Real,AbstractMatrix}[]
end

adaptive_propagation(grid, sample, work, tolerance, min_width, total_width) =
    adaptive_propagation(grid, sample, work, tolerance, min_width, total_width,
                         adaptive_pending(grid, sample))

function adaptive_propagation(grid, sample, work, tolerance, min_width, total_width, pending)
    result = nothing
    for i in 2:length(grid)
        a, b = grid[i-1], grid[i]
        push!(pending, (a, b, sample(a, b)))
        while !isempty(pending)
            left, right, full = pop!(pending)
            middle = propagation_midpoint(left, right)
            first_half = sample(left, middle)
            second_half = sample(middle, right)
            refined = propagation_product(second_half, first_half, (left, right))
            distance = LinearAlgebra.norm(refined - full) / sqrt(work.dimension)
            isfinite(distance) ||
                throw(ArgumentError("propagation produced a nonfinite discrepancy on interval ($left, $right)"))
            work.max_discrepancy = max(work.max_discrepancy, distance)
            allowance = tolerance * (propagation_width(left, right) / total_width)
            if distance <= allowance
                work.accepted += 1
                result = result === nothing ? refined : propagation_product(refined, result, (first(grid), right))
            else
                work.rejected += 1
                min(propagation_width(left, middle), propagation_width(middle, right)) >= min_width ||
                    throw(ArgumentError("propagation cannot meet its tolerance on ($left, $right) without crossing min_width=$min_width"))
                # Last in, first out. Reuse the sampled halves on rejection
                # and visit them in the original traversal order.
                push!(pending, (middle, right, second_half), (left, middle, first_half))
            end
        end
    end
    return result
end

function fixed_propagation(grid, sample, work)
    origin = first(grid)
    left = grid[2]
    result = sample(origin, left)
    work.accepted += 1
    for i in 3:length(grid)
        right = grid[i]
        gate = sample(left, right)
        result = propagation_product(gate, result, (origin, right))
        left = right
        work.accepted += 1
    end
    return result
end

"""
    propagate(step, (a, b), args...; steps=1, boundaries=(), tol=nothing,
              min_width=0, max_steps=100_000, diagnostics=false)

Compose gates from `step(left, right, args...)` in traversal order, with
later subintervals acting on the left. For a matrix compilation plan,
select the two endpoints as its first positional parameters.
Use `steps` uniform intervals and
also split at each supplied interior boundary in physical time. A signed
interval traverses the same grid in reverse. A zero-width interval
samples once to obtain the matrix size and returns the identity.

With positive `tol`, compare each full step with the product of its two
half steps using the Frobenius distance divided by the square root of
the matrix dimension. Allocate the tolerance in proportion to interval
width. Accept the half-step product when the comparison passes, or
subdivide and reuse the half steps. A failed comparison cannot subdivide
below `min_width`. The comparison is an error estimate. It can miss
dynamics that the samples fail to resolve.

`max_steps` counts every step evaluation, including trials. With
`diagnostics=true`, return `(; gate, stats)` with the accepted and rejected
interval counts, evaluations, largest discrepancy, exponentials, scalar
solves, and solver steps. Work counts unavailable from the step are
`missing`.
"""
function propagate(step, limits::Tuple{Any,Any}, args...; steps=1, boundaries=(), tol=nothing,
                   min_width=0, max_steps=100_000, diagnostics::Bool=false)
    a, b = limits
    a = propagation_real(a, "propagation start")
    b = propagation_real(b, "propagation finish")
    steps = propagation_count(steps, "steps")
    max_steps = propagation_count(max_steps, "max_steps")
    min_width = propagation_real(min_width, "min_width")
    min_width >= 0 ||
        throw(ArgumentError("min_width must be nonnegative"))
    if tol !== nothing
        tol = propagation_real(tol, "tol")
        tol > 0 || throw(ArgumentError("tol must be positive"))
    end
    boundaries isa Union{Tuple,AbstractVector} ||
        throw(ArgumentError("boundaries must be a tuple or vector of real times"))
    foreach(time -> propagation_real(time, "propagation boundary"), boundaries)

    work = PropagationWork()
    prepared = propagation_prepare(step, diagnostics)
    sample(left, right) = propagation_step!(work, prepared, left, right, args, max_steps, diagnostics)
    matrix = if a == b
        propagation_identity(propagation_step!(work, prepared, a, b, args, max_steps, diagnostics, Val(true)))
    else
        total_width = propagation_width(a, b)
        grid = propagation_grid(a, b, steps, boundaries, max_steps)
        if tol === nothing
            fixed_propagation(grid, sample, work)
        else
            adaptive_propagation(grid, sample, work, tol, min_width, total_width)
        end
    end
    gate = propagation_finish(prepared, matrix)
    return diagnostics ? (; gate, stats=propagation_stats(work)) : gate
end
