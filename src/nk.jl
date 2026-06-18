export arnoldi, gmres, nk, pnk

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

function gmres(mvp, b, m; gmres_iters=Ref(0))
    Q, H = arnoldi(mvp, b, m)

    β = norm(b)

    for k = 1:size(H,2)
        gmres_iters[] += 1

        e1 = zeros(eltype(b), k+1)
        e1[1] = β

        Hk = H[1:k+1,1:k]
        y = Hk \ e1

        resid = norm(e1 - Hk * y)
        println("    GMRES iter = $k, ||r|| = $resid")
    end

    e1 = zeros(eltype(b), size(H,1))
    e1[1] = β
    y = H \ e1

    return Q[:,1:size(H,2)] * y
end

# function gmres(mvp, b, m)
#     Q, H = arnoldi(mvp, b, m)
#     e1 = zeros(eltype(b), size(H,1))
#     e1[1] = norm(b)
#     y = H \ e1

#     return Q[:,1:size(H,2)] * y
# end

function nk(
        F,
        b;
        n_tol = 1e-8,
        m = 30,
        max_iter = 20,
        purt = 1e-8)

    x = copy(b)

    newton_iters = Ref(0)
    gmres_iters  = Ref(0)
    residual_evals = Ref(0)

    function eval_F(x)
        residual_evals[] += 1
        return F(x)
    end

    for i = 1:max_iter
        newton_iters[] += 1

        Fx = eval_F(x)
        resnorm = norm(Fx)

        println("Newton iter = $i, ||F|| = $resnorm")

        if resnorm < n_tol
            println("\nSummary:")
            println("  Newton iterations   = ", newton_iters[])
            println("  GMRES iterations    = ", gmres_iters[])
            println("  Residual evaluations = ", residual_evals[])
            return x
        end

        function Jv(v)
            return (eval_F(x .+ purt .* v) .- Fx) ./ purt
        end

        x .+= gmres(Jv, -Fx, m; gmres_iters=gmres_iters)
    end

    println("\nSummary:")
    println("  Newton iterations   = ", newton_iters[])
    println("  GMRES iterations    = ", gmres_iters[])
    println("  Residual evaluations = ", residual_evals[])

    error("Newton did not converge")
end

function pnk(
        F,
        t0,
        fmo,
        nocc,
        nvir;
        n_tol = 1e-8,
        m_nk = 5,
        m_p = 25,
        max_iter = 20,
        purt = 1e-8)

    t = copy(t0)

    for iter in 1:max_iter
        Fx = F(t)
        PFx = apply_Pinv(
            Fx,
            fmo,
            nocc,
            nvir,
            m_p
        )

        resnorm = norm(Fx)

        println(
            "Newton iter = $iter, ||F|| = $resnorm"
        )

        if resnorm < n_tol
            return t
        end

        function Jv(v)
            return (F(t .+ purt .* v) .- Fx) ./ purt
        end

        function PJv(v)
            return apply_Pinv(
                Jv(v),
                fmo,
                nocc,
                nvir,
                m_p
            )
        end

        t .+= gmres(PJv, -PFx, m_nk)

    end

    error("Newton did not converge")
end

