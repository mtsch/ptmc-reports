# Prototype 2: division-free ELJ-even + branch-free per-atom sum (vectorisable).
@eval PT.EnergyEvaluation begin
    @inline function dimer_energy(pot::ELJPotentialEven{N}, r2::Real) where {N}
        r2inv = inv(r2)
        r6inv = r2inv * r2inv * r2inv
        sum1 = 0.0
        @inbounds for i in 1:N
            sum1 += pot.coeff[i] * r6inv
            r6inv *= r2inv
        end
        return sum1
    end
    function dimer_energy_atom(potential::AbstractDimerPotential, index, cutoff, dist2)
        energy = 0.0
        @inbounds @simd for j in eachindex(dist2)
            r2 = dist2[j]
            e = dimer_energy(potential, r2)
            energy += ifelse((j ≠ index) & (r2 ≤ cutoff), e, 0.0)
        end
        return energy
    end
end
