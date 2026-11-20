# CW2

"""
"""
function vegetation(u, p, t)
    a, v, m = p
    w, w_p, n, n_p, n_n = u
    dt = t
    dwdx = (w_p - w)/dt
    d2ndx2 = (n_p - 2n + n_n)/dt^2
    dwdt = a - w - w*n^2 + v*dwdx
    dndt = w*n^2 - m*n + d2ndx2
    return SVector(dwdt, dndt)
end