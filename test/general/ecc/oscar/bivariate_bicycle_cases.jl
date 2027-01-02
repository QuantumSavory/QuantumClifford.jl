# Table 3 of bravyi2024high
function bravyi_90()
    l, m = 15, 3
    R, (x, y) = polynomial_ring(Native.GF(2), [:x, :y])
    S, _ = quo(R, ideal(R, [x^l-1, y^m-1]))
    return l, m, S(x^9 + y + y^2), S(1 + x^2 + x^7)
end

# Table 1 of wang2024coprime
function wang_98()
    l, m = 7, 7
    R, (x, y) = polynomial_ring(Native.GF(2), [:x, :y])
    S, _ = quo(R, ideal(R, [x^l-1, y^m-1]))
    return l, m, S(x^3 + y^5 + y^6), S(y^2 + x^3 + x^5)
end
