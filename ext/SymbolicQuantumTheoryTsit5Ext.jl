module SymbolicQuantumTheoryTsit5Ext

using SymbolicQuantumTheory: scalar_integral_rhs!
using SciMLBase: ODEProblem, solve, successful_retcode
using OrdinaryDiffEqTsit5: Tsit5

function scalar_segment_rhs(group, samples, left, right, start_sample, end_sample, interval)
    function rhs!(du, u, p, t)
        sample_time = t == left ? start_sample : t == right ? end_sample : t
        return scalar_integral_rhs!(du, u, group, samples, sample_time, p, interval)
    end
    return rhs!
end

function solve_scalar_integral!(state, group, a, b, values, options)
    samples = zeros(Float64, length(group.kernels))
    breakpoints = Float64[t for t in options.breakpoints if min(a, b) < t < max(a, b)]
    a > b && reverse!(breakpoints)
    # A breakpoint can be a jump. Sample from the interior of each segment
    # at each declared boundary.
    ends = push!(breakpoints, b)
    left = a
    split_start = a in options.breakpoints
    split_end = b in options.breakpoints
    remaining = options.maxsteps
    for right in ends
        remaining > 0 || throw(ArgumentError(
            "scalar integral exhausted maxsteps=$(options.maxsteps) on ($a, $b)",
        ))
        direction = right > left ? 1 : -1
        start_sample = left != a || split_start ? nextfloat(left, direction) : left
        end_sample = right != b || split_end ? nextfloat(right, -direction) : right
        rhs! = scalar_segment_rhs(group, samples, left, right, start_sample, end_sample, (a, b))
        problem = ODEProblem(rhs!, state, (left, right), values)
        solution = solve(problem, Tsit5();
            abstol=options.abstol, reltol=options.reltol, maxiters=remaining,
            save_everystep=false, save_start=false, save_end=true, dense=false,
        )
        successful_retcode(solution) || throw(ArgumentError(
            "scalar integral solver returned $(solution.retcode) on ($a, $b) " *
            "while advancing from $left to $right (maxsteps=$(options.maxsteps))",
        ))
        !isempty(solution.t) && last(solution.t) == right || throw(ArgumentError(
            "scalar integral solver stopped before reaching $right on ($a, $b)",
        ))
        terminal = last(solution.u)
        all(isfinite, terminal) || throw(ArgumentError(
            "scalar integral returned a nonfinite terminal state on ($a, $b)",
        ))
        copyto!(state, terminal)
        remaining -= solution.stats.naccept + solution.stats.nreject
        left = right
    end
    return (; solves=length(ends), steps=options.maxsteps - remaining)
end

end
