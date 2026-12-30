# Test operands for one merge of the parallelized backward pass, with the shape of the real
# ones (pint_scan.jl): cost of an interval = (a-b)'N(a-b)/2 + a'Da/2 plus linear terms.
using LinearAlgebra, Random
struct Elem{M,V}; Maa::M; Mab::M; Mbb::M; ma::V; mb::V; end
function test_elem(n, seed)
    r = Xoshiro(seed); G = randn(r, n, n) ./ sqrt(n); H = randn(r, n, n) ./ sqrt(n)
    N = G'G + I; D = 0.1 .* (H'H) + 0.1I
    Elem(N + D, -N, N, randn(r, n), randn(r, n))
end
