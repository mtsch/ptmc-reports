# Prototype 3: EAM — no row copy (use symmetric column view), one log + two exp per pair
# instead of sqrt + two float pows.
@eval PT.EnergyEvaluation begin
    @inline function invrexp(r2::Real, n::Real, m::Real)
        if r2 != 0.0
            l = -0.5 * log(r2)
            return exp(n * l), exp(m * l)
        else
            return 0.0, 0.0
        end
    end
    function energy_update!(ev::AbstractEnsembleVariables, config, pv, dist2_mat,
            new_dist2_vec, en_tot, pot::EmbeddedAtomPotential)
        pv.new_component_vector .= pv.component_vector
        calc_components(pv.new_component_vector, ev.index,
            view(dist2_mat, :, ev.index), new_dist2_vec, pot.n, pot.m)
        return calc_energies_from_components(pv.new_component_vector, pot.ean, pot.eCam)
    end
end
