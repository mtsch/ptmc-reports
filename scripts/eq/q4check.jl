include("setup.jl"); include("driver.jl")
pot = ne_potential(); N = 38
ms = MoveStrategy(NVT(N))
for (name, conf) in (("fcc", ne38_config(:fcc)), ("ico", ne38_config(:ico)))
    st = MCState(2.5, conf, NVT(N), pot; max_displ=[0.3, 0.1, 0.1, 0.1])
    for _ in 1:(20_000 * N); mc_move!(st, ms); end
    p = st.config.positions
    d = sort([norm(p[i] - p[j]) for i in 1:N for j in (i+1):N]) ./ AtoBohr
    println(name, ": E=", round(st.en_tot / 3.16681196e-6), " K; nn distances (Å) 5%/50%: ", round(d[10], digits=2), " ", round(d[60], digits=2))
    for rc in (1.39 * NE_RNN, 1.24 * 3.10 * AtoBohr, 3.9 * AtoBohr)
        println("   rc=$(round(rc / AtoBohr, digits=2)) Å  Q4=", round(Q_l(p, rc), digits=3), "  Q6=", round(Q_l(p, rc; l=6), digits=3))
    end
end
