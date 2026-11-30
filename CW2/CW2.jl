# CW2

"""
"""
function vegetation!(du, u, p, t)
    a, m, v, dx = p # Set Params
    N = div(length(u), 2)
    w, n = u[1:N], u[N+1:end] # Set Arrays of ics
    # Create arrays for components of DEs
    dwdt = similar(w)
    dndt = similar(n)

    # Loop through space
    for i in 1:N
        w_p = w[mod1(i+1, N)] # w (i + 1)
        w_norm = w[i]           # w(i)
        n_p = n[mod1(i+1, N)] # n (i + 1)
        n_norm = n[i]           # n(i)
        n_n = n[mod1(i-1, N)] # n(i - 1)
        dwdx = (w_p - w_norm)/dx # Calculate dwdx
        d2ndx2 = (n_p - 2n_norm + n_n)/dx^2 # Calculate d2n/dx2
        dwdt[i] = a - w[i] - w[i]*n[i]^2 + v*dwdx # Fill in ith component of dwdt
        dndt[i] = w[i]*n[i]^2 - m*n[i] + d2ndx2 # Fill in ith component of dndt
    end
    du[1:N] .= dwdt
    du[N+1:end] .=dndt

    return nothing
end