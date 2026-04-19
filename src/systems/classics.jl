# Classic hand-coded nonlinear systems used across the interval
# root-finding literature.  Useful for quick regression tests that
# don't require the full SDD download.
#
# Named by source:
#   MGH  = Moré, Garbow, Hillstrom (ACM TOMS 1981)
#   MC   = Moré, Cosnard (ACM TOMS 1979)
#   MM   = Meintjes, Morgan (Appl. Math. Comput. 1987)
#   ALIAS = J.-P. Merlet's INRIA benchmark (2007)
#   PHC  = PHCpack demo database
#
# Each entry: (name, f, X0, n_real_roots).  `n_real_roots = -1`
# means the count is not known a priori.

module Classics

using IntervalArithmetic

export CLASSIC_SYSTEMS

# --- Toy 2-D ---

circle_line(x) = [x[1]^2 + x[2]^2 - 1, x[1] - x[2]]
circle_hyperbola(x) = [x[1]^2 + x[2]^2 - 4, x[1]*x[2] - 1]
himmelblau(x) = [(x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2]  # gradient form gives 9 roots

# --- MGH family (scalable) ---

"Broyden tridiagonal (MGH #30)."
function broyden_tridiagonal(x)
    n = length(x); r = similar(x)
    for i in 1:n
        xp = i == 1 ? zero(x[1]) : x[i-1]
        xn = i == n ? zero(x[1]) : x[i+1]
        r[i] = (3 - 2x[i]) * x[i] - xp - 2xn + 1
    end
    r
end

"Broyden banded (MGH #31)."
function broyden_banded(x)
    n = length(x); ml = 5; mu = 1
    r = similar(x)
    for i in 1:n
        lo = max(1, i - ml); hi = min(n, i + mu)
        s = zero(x[1])
        for j in lo:hi
            j == i && continue
            s += x[j] * (1 + x[j])
        end
        r[i] = x[i] * (2 + 5x[i]^2) + 1 - s
    end
    r
end

"Powell singular (MGH #13).  n=4, 1 root at origin, rank-deficient Jacobian."
powell_singular(x) = [x[1] + 10x[2],
                      sqrt(5.0) * (x[3] - x[4]),
                      (x[2] - 2x[3])^2,
                      sqrt(10.0) * (x[1] - x[4])^2]

"Brown almost-linear (MGH #27)."
function brown_almost_linear(x)
    n = length(x); r = similar(x); s = sum(x)
    for i in 1:n-1
        r[i] = x[i] + s - (n + 1)
    end
    r[n] = prod(x) - 1
    r
end

"Trigonometric (MGH #26).  1 real root near zero."
function mgh_trigonometric(x)
    n = length(x); r = similar(x); c = sum(cos, x)
    for i in 1:n
        r[i] = n - c + i * (1 - cos(x[i])) - sin(x[i])
    end
    r
end

# --- Meintjes-Morgan ---

"Neurophysiology (MM 1987).  n=6."
neurophysiology(x) = [x[1]^2 + x[3]^2 - 1,
                      x[2]^2 + x[4]^2 - 1,
                      x[5]*x[3]^3 + x[6]*x[4]^3 - 1.2,
                      x[5]*x[1]^3 + x[6]*x[2]^3 - 1.0,
                      x[5]*x[1]*x[3]^2 + x[6]*x[4]^2*x[2] - 0.9,
                      x[5]*x[1]^2*x[3] + x[6]*x[2]^2*x[4] - 0.7]

"Combustion at 3000K (MM 1987).  n=5."
combustion(x) = [x[1]*x[2] + x[1] - 3x[5],
                 2x[1]*x[2] + x[1] + 3*x[3]^2*x[2] + x[2]*x[4]^2 +
                   x[2] - 10x[5] + 2e-5,
                 2x[2]*x[3]^2 + 2*x[3]^2 - 8x[5] - 1e-3,
                 x[2]*x[4]^2 + 2x[4]^2 - 4x[5] - 1e-5,
                 x[1]*x[2] + x[1] + x[2]*x[3]^2 + x[2]*x[4]^2 + x[2] - 1 + x[3]^2 + x[4]^2]

# --- ALIAS (Merlet) ---

"Merlet kin1 (ALIAS).  n=6, 2 real solutions."
function kin1(x)
    c = [-0.249150680, 0.125016350, -0.635550077, 1.48947730,
          1.40749049, -1.59693600, -1.75489450, 0.502375417,
         -0.251337565, -1.19722067, -0.737412282, -1.15424815]
    [x[1]^2 + x[2]^2 - 1,
     x[3]^2 + x[4]^2 - 1,
     x[5]^2 + x[6]^2 - 1,
     c[1]*x[1]*x[3] + c[2]*x[1]*x[4] + c[3]*x[2]*x[3] + c[4]*x[2]*x[4] +
       c[5]*x[3] + c[6]*x[4] + c[7]*x[1] + c[8]*x[2] + c[9],
     c[10]*x[1]*x[5] + c[11]*x[2]*x[5] + c[12]*x[1]*x[6]     + 0.408360936*x[2]*x[6] +
        0.178280851*x[5] - 0.368430064*x[6] + 0.108678134*x[1] + 0.260008501*x[2] -
        0.340870500,
     0.252994514*x[3]*x[5] + 0.00371383070*x[4]*x[5] - 1.05066036*x[3]*x[6] +
        0.401418022*x[4]*x[6] - 0.171133576*x[5] - 0.115550046*x[6] +
        0.425885813*x[3] - 0.234373043*x[4] + 1.02801101]
end

# --- PHCpack classic (one exemplar) ---

"Caprasse (PHCpack).  n=4, 18 real roots in a large box."
caprasse(x) = [-x[1]^3*x[3] + 4x[1]*x[2]^2*x[3] + 4x[1]^2*x[2]*x[4] + 2x[2]^3*x[4] +
                 4x[1]^2 - 10x[2]^2 + 4x[1]*x[3] - 10x[2]*x[4] + 2,
               -x[1]*x[3]^3 + 4x[2]*x[3]^2*x[4] + 4x[1]*x[3]*x[4]^2 + 2x[2]*x[4]^3 +
                 4x[1]*x[3] + 4x[3]^2 - 10x[2]*x[4] - 10x[4]^2 + 2,
                x[2]^2*x[3] + 2x[1]*x[2]*x[4] - 2x[1] - x[3],
                2x[2]*x[3]*x[4] + x[1]*x[4]^2 - x[1] - 2x[3]]

# Registry of classic systems.  Each entry: Symbol => (f, X0, expected_real_roots).
const CLASSIC_SYSTEMS = Dict{Symbol, NamedTuple}(
    :circle_line         => (f = circle_line,         X0 = [interval(-5.0, 5.0), interval(-5.0, 5.0)], n_real = 2),
    :circle_hyperbola    => (f = circle_hyperbola,    X0 = [interval(-5.0, 5.0), interval(-5.0, 5.0)], n_real = 4),
    :broyden_tridiag_5   => (f = broyden_tridiagonal, X0 = [interval(-1.0, 1.0) for _ in 1:5],  n_real = 1),
    :broyden_tridiag_10  => (f = broyden_tridiagonal, X0 = [interval(-1.0, 1.0) for _ in 1:10], n_real = 1),
    :broyden_banded_10   => (f = broyden_banded,      X0 = [interval(-1.0, 1.0) for _ in 1:10], n_real = 1),
    :powell_singular_4   => (f = powell_singular,     X0 = [interval(-1.0, 1.0) for _ in 1:4],  n_real = 1),
    :brown_almost_linear => (f = brown_almost_linear, X0 = [interval(-2.0, 2.0) for _ in 1:5],  n_real = -1),
    :mgh_trigonometric_5 => (f = mgh_trigonometric,   X0 = [interval(-1.0, 1.0) for _ in 1:5],  n_real = -1),
    :neurophysiology     => (f = neurophysiology,     X0 = [interval(-2.0, 2.0) for _ in 1:6],  n_real = -1),
    :combustion          => (f = combustion,          X0 = [interval(-100.0, 100.0) for _ in 1:5], n_real = -1),
    :merlet_kin1         => (f = kin1,                X0 = [interval(-1.0, 1.0) for _ in 1:6],  n_real = 2),
    :caprasse            => (f = caprasse,            X0 = [interval(-10.0, 10.0) for _ in 1:4], n_real = 18),
)

end # module

# Re-export so `using IntervalRootFindingBenchmarks` gets `classics`.
const classics = Classics.CLASSIC_SYSTEMS
