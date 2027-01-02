# General checks the structure of these codes. Slow computes their distances.
# Liang et al., Table V of https://arxiv.org/abs/2503.03827
slow_bicycle_cases(y) = (
    (66, 4 , 1 + y^2  + y^7 , 1 + y + y^11, 33),
    (70, 6 , 1 + y^3  + y^9 , 1 + y + y^5 , 35),
    (72, 4 , 1 + y^2  + y^7 , 1 + y + y^11, 36),
    (78, 4 , 1 + y^5  + y^7 , 1 + y + y^8 , 39),
    (84, 10, 1 + y^11 + y^13, 1 + y + y^5 , 42),
    (90, 8 , 1 + y^2  + y^9 , 1 + y + y^12, 45),
)

# Liang et al., Table I
slow_toric_cases(x, y) = (
    (70, 6, 1 + x + x*y     , 1 + y + x*y^-1  , (0,  7), (5, 1)),
    (72, 8, 1 + x + x^-1*y^3, 1 + y + x^3*y^-1, (0, 12), (3, 3)),
)

# Jacob et al., Tables I and V of https://arxiv.org/abs/2508.08191v1
tricycle_72(x, y, z) = (72, 6, nothing, 4, 3, 2, 1 + y + x*y^2, 1 + y*z + x^2*y^2, 1 + x*y^2*z + x^2*y)
