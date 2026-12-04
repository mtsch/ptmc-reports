include("eqtools.jl")
# synthetic DEO with all swaps accepted
n=6; m=40
walker=collect(Int16,1:n); W=Matrix{Int16}(undef,n,m)
for c in 1:m
    p=c%2
    for k in (1+p):2:(n-1); walker[k],walker[k+1]=walker[k+1],walker[k]; end
    W[:,c]=walker
end
display(W[:,1:12]); println()
println(round_trips(W))
