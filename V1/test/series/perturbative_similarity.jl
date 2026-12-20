module PrescribedSimilarityExample
# Hand-derived coefficients and a concrete 2×2 reference independent of notebook execution.
using SymbolicQuantumTheory
using Symbolics: @variables
import Symbolics
import LinearAlgebra

# A prescribed generator: solving for its coefficients is a separate SW step.
# Convention: H̃ = exp(S) * H * exp(-S), with real expansion parameter y.
@variables y
space = HilbertSpace(:prescribed_similarity)
H0, V, S1, S2 = (operator(name, space) for name in (:H0, :V, :S1, :S2))
H = H0 + y*V
S = y*S1 + y^2*S2
transformed = exp(S)*H*exp(-S)
polynomial = power_series(transformed; parameter=y, order=3)

# Hand-derived from H + [S,H] + [S,[S,H]]/2 + [S,[S,[S,H]]]/6.
C0 = H0
C1 = V + commutator(S1,H0)
C2 = commutator(S2,H0) + commutator(S1,V) + nested_commutator(S1,H0,2)/2
C3 = commutator(S2,V) + (commutator(S1,commutator(S2,H0)) +
     commutator(S2,commutator(S1,H0)) + nested_commutator(S1,V,2))/2 +
     nested_commutator(S1,H0,3)/6
coefficients = (C0,C1,C2,C3)
expected = sum(y^k*coefficients[k+1] for k in 0:3)
@assert expand(polynomial-expected).op === :zero

# A concrete unitary example with noncommuting anti-Hermitian S1 and S2.
spin = HilbertSpace(:similarity_spin; algebra=pauli_algebra())
σ = operators(spin)
spin_H0 = (3//2)*σ.sz
spin_V = (2//5)*σ.sx + (1//7)*σ.sz
spin_S1 = (im*(1//3))*σ.sy
spin_S2 = (im*(1//5))*σ.sx
spin_H = spin_H0 + y*spin_V
spin_S = y*spin_S1 + y^2*spin_S2
spin_polynomial = power_series(exp(spin_S)*spin_H*exp(-spin_S); parameter=y, order=3)
@assert expand(spin_polynomial-adjoint(spin_polynomial)).op === :zero

# Independent finite matrices: direct matrix exponential, no symbolic BCH rules.
mx = ComplexF64[0 1; 1 0]
my = ComplexF64[0 -im; im 0]
mz = ComplexF64[1 0; 0 -1]
matrices = Dict(σ.sx=>mx, σ.sy=>my, σ.sz=>mz)
function matrix_value(x, value)
    if !(x isa QExpr)
        return ComplexF64(Symbolics.value(Symbolics.substitute(x,Dict(y=>value);fold=Val(true))))
    end
    haskey(matrices,x) && return matrices[x]
    x.op === :zero && return zeros(ComplexF64,2,2)
    x.op === :identity && return ComplexF64[1 0;0 1]
    x.op === :scale && return matrix_value(x.args[1],value)*matrix_value(x.args[2],value)
    x.op === :add && return sum(matrix_value(a,value) for a in x.args)
    x.op === :mul && return matrix_value(x.args[1],value)*matrix_value(x.args[2],value)
    x.op === :power && return matrix_value(x.args[1],value)^x.args[2]
    error("unsupported matrix oracle node: $(x.op)")
end
function exact_matrix(value)
    generator = value*(im/3)*my + value^2*(im/5)*mx
    U = exp(generator)
    U*((3/2)*mz + value*((2/5)*mx + (1/7)*mz))*U'
end
offsets = (0.08,0.04,0.02)
errors = [LinearAlgebra.norm(exact_matrix(t)-matrix_value(spin_polynomial,t)) for t in offsets]
error_ratios = errors[1:end-1]./errors[2:end]
# A cubic Taylor polynomial has a fourth-order residual: halving y gives ~16×.
@assert all(r -> 14 < r < 18, error_ratios)
@assert errors[end] < 1e-7
end

@testset "prescribed perturbative similarity transform" begin
    E = PrescribedSimilarityExample
    # Each truncation verifies a separate coefficient of the hand-derived formula.
    for order in 0:3
        p = power_series(E.transformed;parameter=E.y,order)
        expected = sum(E.y^k*E.coefficients[k+1] for k in 0:order)
        @test expand(p-expected).op === :zero
    end
    slow = SQT._power_series(E.transformed;parameter=E.y,order=3,optimize=false)
    @test expand(E.polynomial-slow).op === :zero
    inverse = power_series(exp(-E.S)*E.polynomial*exp(E.S);parameter=E.y,order=3)
    @test expand(inverse-E.H).op === :zero
    @test expand(E.spin_S+adjoint(E.spin_S)).op === :zero
    @test expand(E.spin_polynomial-adjoint(E.spin_polynomial)).op === :zero
    @test signature(E.spin_polynomial) == signature(E.spin_H)
    for ratio in E.error_ratios
        @test 14 < ratio < 18
    end
    for t in (-0.02,0.02)
        @test isapprox(E.exact_matrix(t),E.matrix_value(E.spin_polynomial,t);atol=1e-7,rtol=0)
    end
end
