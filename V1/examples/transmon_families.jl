# Run with julia --project=. examples/transmon_families.jl
module TransmonFamilies
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra transmon operators=o begin
    @generators charge shift_plus shift_minus
    @adjoints begin
        charge => charge
        shift_plus => shift_minus
    end
    @invertible shift_plus shift_minus
    @commutation_rules begin
        [o.charge, o.shift_plus] => o.shift_plus
        [o.charge, o.shift_minus] => -o.shift_minus
    end
    @product_rules begin
        o.shift_plus * o.shift_minus => 1
        o.shift_minus * o.shift_plus => 1
    end
    @eigenfamily charge(n::Int) begin
        orthogonal = true
        o.charge * charge(n) => n * charge(n)
        o.shift_plus * charge(n) => charge(n + 1)
        o.shift_minus * charge(n) => charge(n - 1)
    end
    @derived begin
        jump = (o.shift_plus + o.shift_minus) / 2
    end
end

q1 = HilbertSpace(:q1; algebra=transmon)
o = operators(q1)
charge_ket = eigenfamilies(q1).charge
@assert o.shift_plus' == o.shift_minus
@assert o.jump' == o.jump
@assert simplify(o.shift_plus * o.shift_minus) == identityoperator(q1)
@assert commutator(o.charge, o.shift_plus) == o.shift_plus
@assert commutator(o.charge, o.shift_minus) == -o.shift_minus
@assert commutator(o.charge, commutator(o.charge, o.jump)) == expand(o.jump)
@assert simplify(o.charge * charge_ket(-2)) == -2 * charge_ket(-2)
@assert simplify(o.shift_plus * charge_ket(0)) == charge_ket(1)
@assert simplify(o.shift_minus * charge_ket(0)) == charge_ket(-1)
@assert simplify(expand(o.jump * charge_ket(0))) == (charge_ket(1) + charge_ket(-1)) / 2

# Declare a spectral relation for the full Hamiltonian.
@variables EC EJ ng E(..)
H = 4 * EC * (o.charge - ng)^2 - EJ * o.jump
energy = EigenFamily(H; name=:energy, eigenvalue=E, orthogonal=true)
ground, excited = energy(0), energy(1)
@assert simplify(H * excited) == E(1) * excited
end
