export arnoldi, gmres, newton_krylov

function arnoldi(mvp, b, m)
    n = length(b)
    Q = zeros(eltype(b), n, m + 1)
    H = zeros(eltype(b), m + 1, m)

    if norm(b) < eps()
        return Q, H
    end

    Q[:,1] .= b ./ norm(b)

    for k in 1:m
        v = mvp(Q[:,k])

        for j in 1:k
            H[j,k] = dot(Q[:,j], v)
            v .-= H[j,k] .* Q[:,j]
        end

        H[k+1,k] = norm(v)

        if H[k+1,k] < eps()
            return Q[:,1:k+1], H[1:k+1,1:k]
        end

        Q[:,k+1] .= v ./ H[k+1,k]
    end

    return Q, H
end

function gmres(mvp, b, m)
    Q, H = arnoldi(mvp, b, m)
    e1 = zeros(eltype(b), size(H,1))
    e1[1] = norm(b)
    y = H \ e1

    return Q[:,1:size(H,2)] * y
end

function newton_krylov(
        F,
        b;
        n_tol = 1e-8,
        m = 30,
        max_iter = 20,
        purt = 1e-8)

    x = copy(b)

    for i = 1:max_iter
        Fx = F(x)
        resnorm = norm(Fx)
        println("Newton iter = $i, ||F|| = $resnorm")

        if resnorm < n_tol
            return x
        end

        function Jv(v)
            return (F(x .+ purt .* v) .- Fx) ./ purt
        end

        x .+= gmres(Jv, -Fx, m)
    end

    error("Newton did not converge")
end

