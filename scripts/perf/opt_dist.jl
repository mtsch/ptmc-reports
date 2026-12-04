# Prototype 1: inline periodic distance2 and replace 3 divisions by one reciprocal.
@eval PT.Configurations begin
    @inline function distance2(a::PositionVector, b::PositionVector, bc::CubicBC)
        L = bc.box_length
        d = SVector{3}(a[1] - b[1], a[2] - b[2], a[3] - b[3])
        d = d - L * round.(d * inv(L))
        return d ⋅ d
    end
    @inline function distance2(a::PositionVector, b::PositionVector, bc::RectangularBC)
        Ls = SVector(bc.box_length, bc.box_length, bc.box_height)
        d = SVector{3}(a[1] - b[1], a[2] - b[2], a[3] - b[3])
        d = d - Ls .* round.(d .* inv.(Ls))
        return d ⋅ d
    end
end
