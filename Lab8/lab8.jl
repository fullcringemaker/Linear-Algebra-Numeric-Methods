import Pkg
Pkg.add("Plots")

using LinearAlgebra
using Plots

ksi = 9.0
R121 = 1.0
R122 = 1.0
R123 = 1.0
R124 = 1.0
R231 = 1000000.0
R232 = 1.0

a31 = 1/R121 + 1/R122 + 1/R123 + 1/R124
a32 = -1/R121 - 1/R122 - 1/R123 - 1/R124 - 1/R231 - 1 /R232
a33 = 1/R231 + 1/R232

A = [0 0 1; 1 0 -1; a31 a32 a33]
b = [0, ksi, 0]

phi = A \ b
phi1 = phi[1]
phi2 = phi[2]
phi3 = phi[3]
println("phi1 = ", phi1)
println("phi2 = ", phi2)
println("phi3 = ", phi3)

I121 = (phi1 - phi2) / R121
I122 = (phi1 - phi2) / R122
I123 = (phi1 - phi2) / R123
I124 = (phi1 - phi2) / R124
I231 = (phi2 - phi3) / R231
I232 = (phi2 - phi3) / R232

println("I121 = ", I121)
println("I122 = ", I122)
println("I123 = ", I123)
println("I124 = ", I124)
println("I231 = ", I231)
println("I232 = ", I232)

ksis = [9, 90, 900, 9000]
phis = [A \ [0, value, 0] for value in ksis]
phi1s = [p[1] for p in phis]
phi2s = [p[2] for p in phis]
phi3s = [p[3] for p in phis]

plot(
    ksis,
    [phi1s phi2s phi3s],
    label = ["phi1" "phi2" "phi3"],
    xlabel = "ksi",
    ylabel = "phi",
    marker = :circle,
    xscale = :log10,
    xticks = (ksis, string.(ksis))
)
