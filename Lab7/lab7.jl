n = 1024
n_min = 8

if n <= 16
    error("Размер n должен быть больше 16.")
end

A = Matrix{Float64}(undef, n, n)
B = Matrix{Float64}(undef, n, n)

for i in 1:n
    for j in 1:n
        A[i, j] = 10 * rand() - 5
        B[i, j] = 10 * rand() - 5
    end
end

function strass(A, B, n_min)
    n = size(A, 1)
    if n <= n_min
        return A * B
    end
    m = div(n, 2)
    u = 1:m
    v = (m + 1):n
    P1 = strass(A[u, u] + A[v, v], B[u, u] + B[v, v], n_min)
    P2 = strass(A[v, u] + A[v, v], B[u, u], n_min)
    P3 = strass(A[u, u], B[u, v] - B[v, v], n_min)
    P4 = strass(A[v, v], B[v, u] - B[u, u], n_min)
    P5 = strass(A[u, u] + A[u, v], B[v, v], n_min)
    P6 = strass(A[v, u] - A[u, u], B[u, u] + B[u, v], n_min)
    P7 = strass(A[u, v] - A[v, v], B[v, u] + B[v, v], n_min)
    C = similar(A)
    C[u, u] = P1 + P4 - P5 + P7
    C[u, v] = P3 + P5
    C[v, u] = P2 + P4
    C[v, v] = P1 + P3 - P2 + P6
    return C
end
C = strass(A, B, n_min)
display(C)

using Printf

function usual_multiply(A, B)
    n = size(A, 1)
    C = similar(A)
    for i in 1:n
        for j in 1:n
            total = A[i, 1] * B[1, j]
            for k in 2:n
                total += A[i, k] * B[k, j]
            end
            C[i, j] = total
        end
    end
    return C
end

q = Int(log2(n))
d_min = Int(log2(n_min))
C_ref = usual_multiply(A, B)

cutoffs = Int[]
call_counts = Int[]
mul_counts = Int[]
add_counts = Int[]

println("n = ", n)

@printf("%8s %5s %12s %14s %14s %12s %12s\n","n_min", "q-d", "вызовов", "умножений", "сложений", "время(мс)", "погрешн.")

for d in d_min:q
    cutoff = 2^d
    depth = q - d
    leaves = 7^depth
    calls = div(7 * leaves - 1, 6)
    muls = leaves * cutoff^3
    adds = leaves * cutoff^2 * (cutoff + 5) - 6 * n^2
    seconds = @elapsed product = strass(A, B, cutoff)
    max_error = maximum(abs.(product - C_ref))
    @printf("%8d %5d %12d %14d %14d %12.2f %12.2e\n",
            cutoff, depth, calls, muls, adds, 1000 * seconds, max_error)
    push!(cutoffs, cutoff)
    push!(call_counts, calls)
    push!(mul_counts, muls)
    push!(add_counts, adds)
end

using Plots

plot(
    cutoffs,
    call_counts,
    marker=:circle,
    xscale=:log2,
    yscale=:log10,
    xticks=(cutoffs, string.(cutoffs)),
    legend=false,
    xlabel="Порог n_min",
    ylabel="Число вызовов",
    title="Число вызовов (n = $n)"
)

operations = plot(
    cutoffs,
    mul_counts ./ 1e6,
    marker=:circle,
    xscale=:log2,
    xticks=(cutoffs, string.(cutoffs)),
    label="Умножения",
    color=:red,
    xlabel="Порог n_min",
    ylabel="Млн. операций",
    title="Арифметические операции (n = $n)"
)

plot!(
    operations,
    cutoffs,
    add_counts ./ 1e6,
    marker=:square,
    label="Сложения и вычитания",
    color=:blue
)

sizes = 2 .^ (5:q)
usual_times = Float64[]
strass_times = Float64[]

for size_n in sizes
    A_part = A[1:size_n, 1:size_n]
    B_part = B[1:size_n, 1:size_n]
    usual_multiply(A_part, B_part)
    strass(A_part, B_part, n_min)
    usual_seconds = @elapsed usual_multiply(A_part, B_part)
    strass_seconds = @elapsed strass(A_part, B_part, n_min)

    push!(usual_times, 1000 * usual_seconds)
    push!(strass_times, 1000 * strass_seconds)
end

timing = plot(
    sizes,
    usual_times,
    marker=:circle,
    xticks=sizes,
    label="Обычное умножение",
    color=:blue,
    xlabel="Размер матриц",
    ylabel="Время, мс",
    title="Время умножения (n_min = $n_min)"
)

plot!(
    timing,
    sizes,
    strass_times,
    marker=:square,
    label="Метод Штрассена",
    color=:red
)
